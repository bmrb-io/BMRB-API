""" The molecule tools: entity sequences, links to the PDB, and entries for the same molecule. """

import logging
from collections import defaultdict

from bmrbapi.exceptions import RequestException, ServerException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.quality import describe_lists
from bmrbapi.mcp.semantics import shift_list_conditions_sql
from bmrbapi.mcp.tools.common import ENTRY_IDS, PH_NOTE
from bmrbapi.views.sql.db_links import PDB_LINKS

logger = logging.getLogger(__name__)

# One-letter sequences are deposited wrapped over several lines
SEQUENCE = "regexp_replace(upper({c}), '\\s', '', 'g')"
# For comparing sequences: the canonical one-letter code (non-standard residues as their standard
#  parents), or the deposited one when an entity has no canonical code, as many don't
COMPARABLE_SEQUENCE = SEQUENCE.format(c='coalesce(e."Polymer_seq_one_letter_code_can", e."Polymer_seq_one_letter_code")')
ENTRY_ORDER = 'length({c}), {c}'
NUMBER_ORDER = 'web.convert_to_numeric({c})'

POLYMER_TYPES = {'protein': 'polypeptide(L)', 'dna': 'polydeoxyribonucleotide', 'rna': 'polyribonucleotide'}

ENTITY_KEY = {
    'type': 'object',
    'properties': {'entry_id': {'type': 'string', 'pattern': '^[0-9]{1,6}$'},
                   'entity_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,3}$', 'minimum': 1}},
    'required': ['entry_id'],
    'additionalProperties': False,
}


def _as_int(value):
    return int(value) if isinstance(value, str) and value.isdigit() else value


def _entry_titles(cur, entries: list) -> dict:
    cur.execute("""SELECT "ID" AS entry_id, regexp_replace("Title", '\\s+', ' ', 'g') AS title
FROM macromolecules."Entry" WHERE "ID" = ANY(%(entries)s)""", {'entries': list(entries)})
    return {row['entry_id']: row['title'] for row in cur.fetchall()}


# --------------------------------------------------------------------------------------------------------------
# get_entity_sequences
# --------------------------------------------------------------------------------------------------------------

@tool(
    name='get_entity_sequences',
    title='Molecules and sequences of entries',
    description=(
        'Returns the molecules (entities) in BMRB entries: name, type, polymer type, one-letter sequence, '
        'length, mutation and fragment notes, the entity assembly IDs that are copies of it, and UniProt '
        'accessions. Chemical shift records refer to residues by entity_assembly_id and comp_index_id; '
        'comp_index_id counts from 1 along the sequence given here. Set include_residues for the residue '
        'list itself, which also covers non-standard residues the one-letter code can\'t show.'),
    input_schema={
        'type': 'object',
        'properties': {
            'entry_ids': dict(ENTRY_IDS, maxItems=200),
            'include_residues': {'type': 'boolean', 'default': False,
                                 'description': 'Also list every residue (comp_index_id and residue code).'},
        },
        'required': ['entry_ids'],
        'additionalProperties': False,
    })
def get_entity_sequences(arguments: dict) -> dict:
    entries = arguments['entry_ids']
    with read_only_cursor() as cur:
        cur.execute("""
SELECT e."Entry_ID" AS entry_id, e."ID" AS entity_id, e."Name" AS name, e."Type" AS type,
       e."Polymer_type" AS polymer_type, {seq} AS sequence, {seq_can} AS sequence_canonical,
       web.convert_to_numeric(e."Number_of_monomers") AS length, e."Nonpolymer_comp_ID" AS nonpolymer_comp_id,
       e."Mutation" AS mutation, e."Fragment" AS fragment, e."EC_number" AS ec_number,
       web.convert_to_numeric(e."Formula_weight") AS formula_weight,
       (SELECT array_agg(web.convert_to_numeric(a."ID") ORDER BY web.convert_to_numeric(a."ID"))
          FROM macromolecules."Entity_assembly" AS a
         WHERE a."Entry_ID" = e."Entry_ID" AND a."Entity_ID" = e."ID") AS entity_assembly_ids,
       (SELECT jsonb_agg(jsonb_build_object('accession', u.uniprot_id, 'link_type', u.link_type)
                         ORDER BY u.uniprot_id)
          FROM (SELECT DISTINCT uniprot_id, link_type FROM web.uniprot_mappings
                 WHERE bmrb_id = e."Entry_ID" AND entity_id::text = e."ID") AS u) AS uniprot
FROM macromolecules."Entity" AS e
WHERE e."Entry_ID" = ANY(%(entries)s)
ORDER BY {entry_order}, {id_order}""".format(
            seq=SEQUENCE.format(c='e."Polymer_seq_one_letter_code"'),
            seq_can=SEQUENCE.format(c='e."Polymer_seq_one_letter_code_can"'),
            entry_order=ENTRY_ORDER.format(c='e."Entry_ID"'), id_order=NUMBER_ORDER.format(c='e."ID"')),
            {'entries': entries})
        entities = cur.fetchall()

        residues = defaultdict(list)
        if arguments['include_residues']:
            cur.execute("""
SELECT "Entry_ID" AS entry_id, "Entity_ID" AS entity_id,
       web.convert_to_numeric("Comp_index_ID") AS comp_index_id, "Mon_ID" AS comp_id
FROM macromolecules."Entity_poly_seq"
WHERE "Entry_ID" = ANY(%(entries)s)
ORDER BY 1, 2, 3""", {'entries': entries})
            for row in cur.fetchall():
                residues[(row['entry_id'], row['entity_id'])].append([row['comp_index_id'], row['comp_id']])

        titles = _entry_titles(cur, entries)
        result = {'entries': [], 'entries_not_found': [e for e in entries if e not in titles]}
        by_entry = defaultdict(list)
        for entity in entities:
            key = (entity['entry_id'], entity['entity_id'])
            if entity['sequence_canonical'] in (None, entity['sequence']):
                entity.pop('sequence_canonical')
            entity['entity_id'] = _as_int(entity['entity_id'])
            entity['uniprot'] = entity['uniprot'] or []
            if arguments['include_residues']:
                entity['residues'] = residues.get(key, [])
            by_entry[key[0]].append(entity)
        for entry in entries:
            if entry in titles:
                # Empty fields are left out, to keep the result short
                result['entries'].append({'entry_id': entry, 'title': titles[entry],
                                          'entities': [{k: v for k, v in entity.items()
                                                        if k != 'entry_id' and v not in (None, '')}
                                                       for entity in by_entry.get(entry, [])]})

        result['provenance'] = provenance(
            cur, 'get_entity_sequences', arguments,
            ['Entry', 'Entity', 'Entity_assembly'] + (['Entity_poly_seq'] if arguments['include_residues'] else [])
            + ['web.uniprot_mappings'],
            counting_unit='one record per entity (distinct molecule) in each entry',
            notes=['sequence is the deposited one-letter code; sequence_canonical, when shown, maps non-standard '
                   'residues to their standard parents.',
                   'UniProt link_type: author (given by the depositor), pdb (through the PDB entry), blast (found '
                   'by a sequence search).',
                   'residues are [comp_index_id, residue code] pairs.'])
    return result


# --------------------------------------------------------------------------------------------------------------
# get_pdb_links
# --------------------------------------------------------------------------------------------------------------

@tool(
    name='get_pdb_links',
    title='PDB structures for BMRB entries',
    description=(
        'Links BMRB entries to PDB structures, in either direction: give entry_ids or pdb_ids. Each link says '
        'how it is known: "exact" (the structure was deposited together with the BMRB entry), "author" (the '
        'depositor named it), or "blast" (a sequence search found a PDB entry with a matching chain, with '
        'its sequence identity and coverage). Exact and author links come first, then sequence matches by '
        'identity.'),
    input_schema={
        'type': 'object',
        'properties': {
            'entry_ids': dict(ENTRY_IDS, maxItems=500),
            'pdb_ids': {'type': 'array', 'minItems': 1, 'maxItems': 500,
                        'items': {'type': 'string', 'pattern': '^([0-9][A-Za-z0-9]{3}|pdb_[0-9A-Za-z]{8})$'},
                        'description': 'PDB IDs, such as "1D3Z".'},
            'match_types': {'type': 'array', 'minItems': 1, 'default': ['exact', 'author', 'blast'],
                            'items': {'type': 'string', 'enum': ['exact', 'author', 'blast']}},
            'min_sequence_identity': {'type': 'number', 'minimum': 0, 'maximum': 100, 'default': 0,
                                      'description': 'For blast links: the lowest sequence identity (%) to keep.'},
            'limit': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 500},
        },
        'additionalProperties': False,
    })
def get_pdb_links(arguments: dict) -> dict:
    if ('entry_ids' in arguments) == ('pdb_ids' in arguments):
        raise RequestException('Give either entry_ids or pdb_ids.')

    params = {'match_types': arguments['match_types'], 'identity': arguments['min_sequence_identity'],
              'limit': arguments['limit']}
    if 'entry_ids' in arguments:
        params['ids'] = arguments['entry_ids']
        where = 'entry_id = ANY(%(ids)s)'
    else:
        params['ids'] = [pdb_id.upper() for pdb_id in arguments['pdb_ids']]
        where = 'pdb_id = ANY(%(ids)s)'

    with read_only_cursor() as cur:
        cur.execute("""
WITH links AS ({links})
SELECT entry_id, pdb_id,
       array_agg(DISTINCT match_type ORDER BY match_type) AS match_types,
       array_agg(DISTINCT web.convert_to_numeric(entity_id) ORDER BY web.convert_to_numeric(entity_id))
           FILTER (WHERE entity_id IS NOT NULL) AS entity_ids,
       array_agg(DISTINCT chain ORDER BY chain) FILTER (WHERE chain IS NOT NULL) AS pdb_chains,
       max(sequence_identity) AS sequence_identity, max(coverage) AS coverage,
       (array_agg(details ORDER BY match_type) FILTER (WHERE details IS NOT NULL AND details <> ''))[1] AS details,
       count(*) OVER () AS total
FROM links
WHERE {where} AND match_type = ANY(%(match_types)s)
  AND (match_type <> 'blast' OR coalesce(sequence_identity, 0) >= %(identity)s)
GROUP BY entry_id, pdb_id
ORDER BY bool_or(match_type = 'exact') DESC, bool_or(match_type = 'author') DESC,
         max(sequence_identity) DESC NULLS LAST, {entry_order}, pdb_id
LIMIT %(limit)s""".format(links=PDB_LINKS, where=where, entry_order=ENTRY_ORDER.format(c='entry_id')), params)
        rows = cur.fetchall()

        total = rows[0]['total'] if rows else 0
        id_column = 'entry_id' if 'entry_ids' in arguments else 'pdb_id'
        found = {row[id_column] for row in rows}
        if total > len(rows):
            # The links past the limit count too: an ID is not linked only if it has no link at all
            cur.execute("""
WITH links AS ({links})
SELECT DISTINCT {column} AS id FROM links
WHERE {where} AND match_type = ANY(%(match_types)s)
  AND (match_type <> 'blast' OR coalesce(sequence_identity, 0) >= %(identity)s)""".format(
                links=PDB_LINKS, column=id_column, where=where), params)
            found = {row['id'] for row in cur.fetchall()}
        result = {
            'links': [{k: v for k, v in row.items() if k != 'total' and v is not None} for row in rows],
            'total_links': total,
            'truncated': total > len(rows),
            'not_linked': [i for i in params['ids'] if i not in found],
        }
        result['provenance'] = provenance(
            cur, 'get_pdb_links', arguments, ['Related_entries', 'Entity_db_link', 'Assembly_db_link', 'web.pdb_link'],
            counting_unit='one link per BMRB entry and PDB entry pair, combining every way it is known',
            notes=['exact links come from the BMRB tracking system (web.pdb_link), not from the entries.',
                   'For blast links, sequence_identity and coverage are percentages from the sequence search, and '
                   'pdb_chains are the matching PDB chains.',
                   'Sequence search results without an Author_supplied flag are counted as blast links when they '
                   'have a sequence identity, and as author links otherwise.'])
    return result


# --------------------------------------------------------------------------------------------------------------
# find_related_entries
# --------------------------------------------------------------------------------------------------------------

MATCH_ORDER = {'identical_sequence': 0, 'same_uniprot': 1, 'similar_sequence': 2}


def _query_entities(cur, arguments: dict) -> list:
    """ The entities to find relatives of: (entry_id, entity_id, name, polymer_type, sequence). """

    columns = """e."Entry_ID" AS entry_id, e."ID" AS entity_id, e."Name" AS name, e."Polymer_type" AS polymer_type,
       {seq} AS sequence""".format(seq=COMPARABLE_SEQUENCE)
    if 'entry_id' in arguments:
        params = {'entry': arguments['entry_id']}
        where = 'e."Entry_ID" = %(entry)s AND e."Type" = \'polymer\''
        if 'entity_id' in arguments:
            params['entity'] = str(arguments['entity_id'])
            where += ' AND e."ID" = %(entity)s'
        cur.execute('SELECT %s FROM macromolecules."Entity" AS e WHERE %s ORDER BY %s' %
                    (columns, where, NUMBER_ORDER.format(c='e."ID"')), params)
        entities = cur.fetchall()
        if not entities:
            raise RequestException('Entry %s has no polymer entity%s.' % (
                arguments['entry_id'], ' %s' % arguments['entity_id'] if 'entity_id' in arguments else ''))
        if len(entities) > 6:
            raise RequestException('Entry %s has %d polymer entities; choose one with entity_id.' %
                                   (arguments['entry_id'], len(entities)))
        return entities
    if 'uniprot_id' in arguments:
        cur.execute('SELECT %s FROM macromolecules."Entity" AS e JOIN (SELECT DISTINCT bmrb_id, entity_id '
                    'FROM web.uniprot_mappings WHERE uniprot_id = %%(uniprot)s) AS u '
                    'ON u.bmrb_id = e."Entry_ID" AND u.entity_id::text = e."ID"' % columns,
                    {'uniprot': arguments['uniprot_id'].upper()})
        entities = cur.fetchall()
        if not entities:
            raise RequestException('No BMRB entity is mapped to UniProt %s.' % arguments['uniprot_id'])
        return entities
    return [{'entry_id': None, 'entity_id': None, 'name': 'query sequence',
             'polymer_type': POLYMER_TYPES[arguments['polymer_type']],
             'sequence': ''.join(arguments['sequence'].split()).upper()}]


@tool(
    name='find_related_entries',
    title='Entries for the same molecule',
    description=(
        'Finds other BMRB entries for the same molecule, for example the same protein studied under '
        'different conditions, bound to a ligand, or as a mutant. Start from an entry (optionally one '
        'entity in it), a UniProt accession, or a sequence. Matches by identical sequence, shared UniProt '
        'accession, and sequence similarity (FASTA, above min_percent_identity over at least '
        'min_query_coverage of the query). By default each related entry comes with its shift lists and '
        'their pH, temperature and field strengths, ready for comparing conditions.'),
    input_schema={
        'type': 'object',
        'properties': {
            'entry_id': {'type': 'string', 'pattern': '^[0-9]{1,6}$'},
            'entity_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,3}$', 'minimum': 1,
                          'description': 'With entry_id: only this entity.'},
            'uniprot_id': {'type': 'string', 'pattern': '^[A-Za-z0-9]{6,10}$'},
            'sequence': {'type': 'string', 'pattern': '^[A-Za-z\\s]{5,5000}$',
                         'description': 'A one-letter sequence.'},
            'polymer_type': {'type': 'string', 'enum': list(POLYMER_TYPES), 'default': 'protein',
                             'description': 'With sequence: what kind of polymer it is.'},
            'methods': {'type': 'array', 'minItems': 1, 'items': {'type': 'string', 'enum': list(MATCH_ORDER)},
                        'default': list(MATCH_ORDER)},
            'min_percent_identity': {'type': 'number', 'minimum': 30, 'maximum': 100, 'default': 90},
            'min_query_coverage': {'type': 'number', 'minimum': 0.1, 'maximum': 1, 'default': 0.8,
                                   'description': 'Fraction of the query sequence the alignment must cover.'},
            'include_conditions': {'type': 'boolean', 'default': True},
            'limit': {'type': 'integer', 'minimum': 1, 'maximum': 500, 'default': 50,
                      'description': 'Maximum related entries to return, best matches first.'},
        },
        'additionalProperties': False,
    })
def find_related_entries(arguments: dict) -> dict:
    starts = [name for name in ('entry_id', 'uniprot_id', 'sequence') if name in arguments]
    if len(starts) != 1:
        raise RequestException('Give exactly one of entry_id, uniprot_id or sequence.')
    if 'entity_id' in arguments and 'entry_id' not in arguments:
        raise RequestException('entity_id only goes with entry_id.')
    methods = set(arguments['methods'])

    # (entry_id, entity_id) -> what is known about it as a relative
    related = {}
    notes = []

    def add(entry_id, entity_id, match, **details):
        key = (entry_id, str(entity_id))
        record = related.setdefault(key, {'entry_id': entry_id, 'entity_id': _as_int(str(entity_id)),
                                          'matches': [], 'query_entity_id': None})
        if match not in record['matches']:
            record['matches'].append(match)
        for name, value in details.items():
            if value is not None and record.get(name) is None:
                record[name] = value

    with read_only_cursor() as cur:
        queries = _query_entities(cur, arguments)
        # Starting from an entry, that entry is the query and isn't reported as related to itself. Starting
        #  from a UniProt accession, the entities mapped to it are the answer, not something to leave out.
        query_entries = {q['entry_id'] for q in queries} if 'entry_id' in arguments else set()

        def is_query(entry_id, entity_id):
            return entry_id in query_entries

        sequences = sorted({q['sequence'] for q in queries if q['sequence']})
        if 'identical_sequence' in methods and sequences:
            cur.execute("""
SELECT e."Entry_ID" AS entry_id, e."ID" AS entity_id, {seq} AS sequence
FROM macromolecules."Entity" AS e
WHERE {seq} = ANY(%(sequences)s)""".format(seq=COMPARABLE_SEQUENCE),
                        {'sequences': sequences})
            for row in cur.fetchall():
                if not is_query(row['entry_id'], row['entity_id']):
                    query = next(q for q in queries if q['sequence'] == row['sequence'])
                    add(row['entry_id'], row['entity_id'], 'identical_sequence', percent_identity=100,
                        query_entity_id=_as_int(query['entity_id']))

        if 'same_uniprot' in methods:
            if 'uniprot_id' in arguments:
                accessions = [arguments['uniprot_id'].upper()]
            else:
                cur.execute("""SELECT DISTINCT uniprot_id FROM web.uniprot_mappings u
JOIN unnest(%(entries)s::text[], %(entities)s::text[]) AS q(entry_id, entity_id)
  ON u.bmrb_id = q.entry_id AND u.entity_id::text = q.entity_id""",
                            {'entries': [q['entry_id'] for q in queries], 'entities': [q['entity_id'] for q in queries]})
                accessions = [row['uniprot_id'] for row in cur.fetchall()]
            if accessions:
                cur.execute('SELECT DISTINCT bmrb_id, entity_id, uniprot_id FROM web.uniprot_mappings '
                            'WHERE uniprot_id = ANY(%(accessions)s)', {'accessions': accessions})
                for row in cur.fetchall():
                    if not is_query(row['bmrb_id'], row['entity_id']):
                        add(row['bmrb_id'], row['entity_id'], 'same_uniprot', uniprot_id=row['uniprot_id'])
            elif 'uniprot_id' not in arguments:
                notes.append('The query has no UniProt mapping, so no same_uniprot matches were possible.')

        if 'similar_sequence' in methods:
            # Imported here: it pulls in the REST views, which aren't needed for the other tools
            from bmrbapi.views.search import run_fasta
            # A popular UniProt accession maps to many entities, mostly with the same few sequences: search
            #  with the commonest three
            searched = {}
            for query in queries:
                if query['sequence'] and query['polymer_type'] in POLYMER_TYPES.values():
                    searched.setdefault(query['sequence'], []).append(query)
            if len(searched) > 3:
                notes.append('The %d entities%s have %d different sequences; the similarity search used '
                             'the 3 most common.'
                             % (len(queries), ' mapped to %s' % arguments['uniprot_id']
                                if arguments.get('uniprot_id') else ' searched for', len(searched)))
            for _, group in sorted(searched.items(), key=lambda item: -len(item[1]))[:3]:
                query = group[0]
                try:
                    hits = run_fasta(query['sequence'], query['polymer_type'])
                except ServerException:
                    notes.append('Sequence similarity search is not available on this server.')
                    break
                for hit in hits:
                    coverage = hit['alignment_length'] / len(query['sequence'])
                    if (hit['percent_id'] >= arguments['min_percent_identity']
                            and coverage >= arguments['min_query_coverage']
                            and not is_query(hit['entry_id'], hit['entity_id'])):
                        add(hit['entry_id'], hit['entity_id'], 'similar_sequence',
                            percent_identity=float(hit['percent_id']), query_coverage=round(coverage, 3),
                            e_value=float(hit['e-value']), query_entity_id=_as_int(query['entity_id']))

        # Describe each related entity, best matches first
        records = sorted(related.values(), key=lambda r: (min(MATCH_ORDER[m] for m in r['matches']),
                                                          -(r.get('percent_identity') or 0),
                                                          len(r['entry_id']), r['entry_id'], str(r['entity_id'])))
        total_entries = len({r['entry_id'] for r in records})
        kept_entries = []
        for record in records:
            if record['entry_id'] not in kept_entries:
                if len(kept_entries) >= arguments['limit']:
                    continue
                kept_entries.append(record['entry_id'])
        records = [r for r in records if r['entry_id'] in kept_entries]

        titles = _entry_titles(cur, kept_entries + sorted(query_entries))
        cur.execute('SELECT "Entry_ID" AS entry_id, "ID" AS entity_id, "Name" AS name, "Mutation" AS mutation '
                    'FROM macromolecules."Entity" WHERE "Entry_ID" = ANY(%(entries)s)', {'entries': kept_entries})
        names = {(row['entry_id'], row['entity_id']): row for row in cur.fetchall()}

        conditions = defaultdict(list)
        if arguments['include_conditions'] and kept_entries + sorted(query_entries):
            entries = kept_entries + sorted(query_entries)
            cur.execute("""
WITH lists AS ({conditions}),
     counts AS (SELECT "Atom_chem_shift.Entry_ID" AS entry_id, "Atom_chem_shift.Assigned_chem_shift_list_ID"::text AS list_id,
                       count(*) AS shifts
                  FROM web.chem_shifts
                 WHERE database = 'macromolecules' AND "Atom_chem_shift.Entry_ID" = ANY(%(entries)s)
                 GROUP BY 1, 2)
SELECT l.entry_id, l.list_id, l.ph, l.ph_deposited, l.ph_scale, l.temperature_k, l.field_strengths_mhz,
       coalesce(c.shifts, 0) AS shifts
FROM lists AS l LEFT JOIN counts AS c USING (entry_id, list_id)
ORDER BY l.entry_id, web.convert_to_numeric(l.list_id)""".format(
                conditions=shift_list_conditions_sql('"Entry_ID" = ANY(%(entries)s)')), {'entries': entries})
            rows = cur.fetchall()
            kinds = describe_lists(cur, entries)
            for row in rows:
                entry_id, list_id = row.pop('entry_id'), row.pop('list_id')
                row['assigned_chem_shift_list_id'] = _as_int(list_id)
                kind = kinds[(entry_id, list_id)]
                row['sample_state'] = kind['sample_state']
                # Only where there is something to warn about, to keep the result short
                if any(copy['flagged'] for copy in kind['referencing'] or ()):
                    row['probably_misreferenced'] = True
                conditions[entry_id].append(row)

        result = {'query': [], 'related': [], 'related_entries': total_entries,
                  'truncated': total_entries > len(kept_entries), 'notes': notes}
        for query in queries:
            described = {'entry_id': query['entry_id'], 'entity_id': _as_int(query['entity_id']),
                         'name': query['name'], 'polymer_type': query['polymer_type'],
                         'length': len(query['sequence'] or '')}
            # Starting from a UniProt accession, the query's entities are among the related ones, lists and all
            if query['entry_id'] in query_entries and arguments['include_conditions']:
                described['shift_lists'] = conditions.get(query['entry_id'], [])
            result['query'].append(described)
        for record in records:
            name = names.get((record['entry_id'], str(record['entity_id'])), {})
            record.update(entity_name=name.get('name'), mutation=name.get('mutation'),
                          entry_title=titles.get(record['entry_id']))
            record['matches'].sort(key=MATCH_ORDER.get)
            if arguments['include_conditions']:
                record['shift_lists'] = conditions.get(record['entry_id'], [])
            result['related'].append({k: v for k, v in record.items() if v is not None})

        result['provenance'] = provenance(
            cur, 'find_related_entries', arguments,
            ['Entry', 'Entity'] + (['Assigned_chem_shift_list', 'Sample_condition_variable', 'Chem_shift_experiment',
                                    'Experiment', 'NMR_spectrometer', 'Sample', 'web.chem_shifts']
                                   if arguments['include_conditions'] else [])
            + (['web.uniprot_mappings'] if 'same_uniprot' in methods else []),
            counting_unit='one record per related entity; an entry can appear once for each of its entities',
            notes=['identical_sequence compares one-letter sequences (canonical where an entity has one); same_uniprot '
                   'uses BMRB\'s UniProt '
                   'mappings; similar_sequence uses FASTA (fasta36) against every BMRB sequence of the same '
                   'polymer type.',
                   'Starting from an entry, the other entities of that same entry are not reported as related.',
                   'shift_lists gives each entry\'s assigned chemical shift lists with their conditions and the '
                   'number of shifts in each. probably_misreferenced marks a list PANAV finds off; '
                   'get_experimental_conditions has the offsets, and more on the sample.']
            + ([PH_NOTE] if arguments['include_conditions'] else []) + notes)
    return result
