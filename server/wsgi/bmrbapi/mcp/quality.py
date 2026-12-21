""" Filters on what kind of data a chemical shift comes from, shared by the shift tools: the entries
BMRB's filtered statistics use, probable mis-referencing, and the sample (solution or solid state,
folded or not, paramagnetic). All are off unless asked for, and a tool that applies any reports what
each one left out.

Two of them read tables dbloader builds in the web schema with each release:
  web.cs_stat_excluded_entries (cs_stats.sql): the entries left out of the filtered tables of
    https://bmrb.io/ref_info/csstats.php, per kind of polymer, with the reason.
  web.shift_referencing (loader/referencing.py): PANAV's reference offsets per protein shift list and
    copy of the entity.
The API only reads them. On a database built before they existed, a tool asked to use them says so.

The sample is described by free text the depositors gave, sorted into classes here. The patterns were
checked against every distinct value in the archive (2026-12). A blank, or text that doesn't say, is
"unknown", never assumed to be the ordinary case.

Sample state, per shift list: from Sample.Type of the samples behind the list's experiments (all of
  the entry's samples when none are linked). Bicelles, membranes, gels and the like are studied both
  ways, so there, and when there is no type, Entry.Experimental_method_subtype decides if it says.
Folding state, per molecule (Entity_assembly.Physical_state).
Paramagnetic, per entry: "yes" if the assembly or any entity in it is marked so, "no" if one is marked
  "no" and none "yes".
"""

from bmrbapi.exceptions import RequestException

SAMPLE_STATES = ('solution', 'solid', 'mixed', 'unknown')
FOLDING_STATES = ('native', 'disordered', 'partly_folded', 'unfolded', 'other', 'unknown')
PARAMAGNETIC = ('yes', 'no', 'unknown')

# Properties of the tools' input schemas
QUALITY_PROPERTIES = {
    'entry_set': {
        'type': 'string', 'enum': ['all', 'filtered'], 'default': 'all',
        'description': '"filtered" leaves out the entries BMRB leaves out of the filtered statistics on its website: '
                       'those with an aromatic ligand or a paramagnetic molecule, or with any shift more than 8 SD '
                       'from the mean or outside fixed limits (about a fifth of protein shifts). Use it for '
                       'reference values, such as a typical mean and SD.'},
    'exclude_misreferenced': {
        'type': 'boolean', 'default': False,
        'description': 'Leave out shift lists that PANAV finds probably mis-referenced: an offset of at least 1 ppm '
                       'for C, CA or CB, or 2 ppm for N. Proteins only; other lists are kept.'},
    'sample_states': {
        'type': 'array', 'minItems': 1, 'uniqueItems': True, 'items': {'type': 'string', 'enum': list(SAMPLE_STATES)},
        'description': 'Keep only shift lists measured on these kinds of sample, solution or solid state. "mixed" is '
                       'both. "unknown" means the entry doesn\'t say; include it to keep those.'},
    'folding_states': {
        'type': 'array', 'minItems': 1, 'uniqueItems': True, 'items': {'type': 'string', 'enum': list(FOLDING_STATES)},
        'description': 'Keep only molecules the depositors describe so. "disordered": intrinsically; '
                       '"partly_folded": partially disordered, molten globule, intermediate; "unfolded": denatured; '
                       '"other": such as fibrils. "unknown" (blank) is common: include it to keep those.'},
    'paramagnetic': {
        'type': 'array', 'minItems': 1, 'uniqueItems': True, 'items': {'type': 'string', 'enum': list(PARAMAGNETIC)},
        'description': 'Keep only entries marked so. "unknown" means the entry doesn\'t say. For diamagnetic '
                       'molecules, use ["no", "unknown"].'},
}
CLASS_FILTERS = ('sample_states', 'folding_states', 'paramagnetic')

EXCLUDED_ENTRIES = 'web.cs_stat_excluded_entries'
REFERENCING = 'web.shift_referencing'

AMINO_ACIDS = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE',
               'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')

REFERENCING_NOTE = ('Referencing is judged by PANAV (Wang, Wang & Wishart 2010, doi:10.1007/s10858-010-9407-y), per '
                    'protein shift list and copy of the molecule. Its offsets, in ppm, are what it would add to the '
                    'deposited values, which are not corrected. A list is flagged when an offset is at least 1 ppm '
                    'for C, CA or CB, or 2 ppm for N. It is an estimate: an unusual protein can be flagged though it '
                    'is referenced correctly.')
SAMPLE_NOTE = ('sample_state, folding_state and paramagnetic are read from the depositors\' free text (Sample.Type, '
               'with Entry.Experimental_method_subtype where the type doesn\'t settle it; '
               'Entity_assembly.Physical_state; the Paramagnetic tags of Entity and Assembly). "unknown" means that '
               'the entry doesn\'t say.')


def _entry_filter(entry_filter: str, alias: str) -> str:
    return entry_filter.replace('"Entry_ID"', '%s."Entry_ID"' % alias)


def sample_state_sql(entry_filter: str = 'TRUE') -> str:
    """ SQL for entry_id, list_id (text), sample_state and sample_types (as deposited), one row per
    assigned chemical shift list. `entry_filter` as in semantics.shift_list_conditions_sql. """

    # First what settles it whatever the sample is made of, then the ambiguous kinds (null)
    kind = """CASE
            WHEN t.type ~* 'solid|powder|crystal|crytsal|lyophil|fib(re|er|ril|rous)|phage|filamentous|sediment|magic angle|frozen|oriented membrane'
                 AND t.type !~* 'liquid crystal|hydrogel' THEN 'solid'
            WHEN t.type ~* 'solution|soultion' THEN 'solution'
            WHEN t.type ~* 'bi-?_?cell|lipid bilayer|membrane|liposome|gel|liquid crystal|suspen|emulsion' THEN NULL
            WHEN t.type ~* 'micelle|isotropic|^\\s*liquid\\s*$' THEN 'solution' END"""
    summary = """CASE WHEN bool_or(k.kind = 'solid') AND bool_or(k.kind = 'solution') THEN 'mixed' ELSE max(k.kind) END"""
    return """
SELECT acl."Entry_ID" AS entry_id, acl."ID"::text AS list_id,
       coalesce(CASE WHEN linked.types IS NOT NULL THEN linked.state ELSE whole.state END, method.state, 'unknown')
           AS sample_state,
       coalesce(linked.types, whole.types) AS sample_types
FROM macromolecules."Assigned_chem_shift_list" AS acl
LEFT JOIN (
    SELECT k."Entry_ID", k.list_id, {summary} AS state, array_agg(DISTINCT k.type ORDER BY k.type) AS types
    FROM (SELECT t.*, {kind} AS kind
          FROM (SELECT DISTINCT cse."Entry_ID", cse."Assigned_chem_shift_list_ID"::text AS list_id, smp."Type" AS type
                FROM macromolecules."Chem_shift_experiment" AS cse
                JOIN macromolecules."Sample" AS smp ON smp."Entry_ID" = cse."Entry_ID" AND smp."ID" = cse."Sample_ID"
                WHERE {filter_cse} AND nullif(trim(smp."Type"), '') IS NOT NULL) AS t) AS k
    GROUP BY 1, 2
) AS linked ON linked."Entry_ID" = acl."Entry_ID" AND linked.list_id = acl."ID"::text
LEFT JOIN (
    SELECT k."Entry_ID", {summary} AS state, array_agg(DISTINCT k.type ORDER BY k.type) AS types
    FROM (SELECT t.*, {kind} AS kind
          FROM (SELECT DISTINCT smp."Entry_ID", smp."Type" AS type FROM macromolecules."Sample" AS smp
                WHERE {filter_smp} AND nullif(trim(smp."Type"), '') IS NOT NULL) AS t) AS k
    GROUP BY 1
) AS whole ON whole."Entry_ID" = acl."Entry_ID"
LEFT JOIN (
    SELECT ent."ID" AS entry_id,
           CASE WHEN m.solid AND m.solution THEN 'mixed' WHEN m.solid THEN 'solid' WHEN m.solution THEN 'solution' END
               AS state
    FROM macromolecules."Entry" AS ent
    CROSS JOIN LATERAL (SELECT ent."Experimental_method_subtype" ~* 'solid|^\\s*state\\s*$|magic angle' AS solid,
                               ent."Experimental_method_subtype" ~* 'solution' AS solution) AS m
) AS method ON method.entry_id = acl."Entry_ID"
WHERE {filter_acl}""".format(kind=kind, summary=summary, filter_cse=_entry_filter(entry_filter, 'cse'),
                             filter_smp=_entry_filter(entry_filter, 'smp'), filter_acl=_entry_filter(entry_filter, 'acl'))


def folding_state_sql(entry_filter: str = 'TRUE') -> str:
    """ SQL for entry_id, assembly_id (text), folding_state and physical_state (as deposited), one row
    per molecule of an assembly. """

    return """
SELECT ea."Entry_ID" AS entry_id, ea."ID"::text AS assembly_id, min(ea."Physical_state") AS physical_state,
       min(CASE
           WHEN ea."Physical_state" ~* 'partially|molten|intermediate' THEN 'partly_folded'
           WHEN ea."Physical_state" ~* 'intrinsically|natively unstructured' THEN 'disordered'
           WHEN ea."Physical_state" ~* 'denatured|unfolded' THEN 'unfolded'
           WHEN ea."Physical_state" ~* '^\\s*(native|folded)' THEN 'native'
           WHEN ea."Physical_state" ~* 'fibril|amyloid|aggregat|misfold|non-native|sediment' THEN 'other'
           ELSE 'unknown' END) AS folding_state
FROM macromolecules."Entity_assembly" AS ea
WHERE {filter}
GROUP BY 1, 2""".format(filter=_entry_filter(entry_filter, 'ea'))


def paramagnetic_sql(entry_filter: str = 'TRUE') -> str:
    """ SQL for entry_id and paramagnetic (yes or no), for the entries that say. """

    return """
SELECT m.entry_id, CASE WHEN bool_or(m.mark LIKE 'yes%%') THEN 'yes' ELSE 'no' END AS paramagnetic
FROM (SELECT e."Entry_ID" AS entry_id, lower(trim(e."Paramagnetic")) AS mark
      FROM macromolecules."Entity" AS e WHERE {entity}
      UNION ALL
      SELECT a."Entry_ID", lower(trim(a."Paramagnetic")) FROM macromolecules."Assembly" AS a WHERE {assembly}) AS m
WHERE m.mark LIKE 'yes%%' OR m.mark LIKE 'no%%'
GROUP BY 1""".format(entity=_entry_filter(entry_filter, 'e'), assembly=_entry_filter(entry_filter, 'a'))


def _applies_to(comp_id: str) -> str:
    """ SQL for which of the website's tables a residue belongs to; any other residue goes by whether its
    entry has an aromatic ligand or is paramagnetic, which leaves an entry out of all of them. """

    return """CASE WHEN {c} IN ('A', 'C', 'G', 'U') THEN 'rna' WHEN {c} IN ('DA', 'DC', 'DG', 'DT') THEN 'dna'
        WHEN {c} IN ({aa}) THEN 'aa' ELSE 'other' END""".format(c=comp_id, aa=', '.join("'%s'" % a for a in AMINO_ACIDS))


def _excluded_sql(entry: str, polymer: str) -> str:
    return """SELECT 1 FROM {table} AS x WHERE x.entry_id = {e}
          AND (x.applies_to = {p} OR ({p} = 'other' AND x.reason IN ('aromatic ligand', 'paramagnetic')))""".format(
        table=EXCLUDED_ENTRIES, e=entry, p=polymer)


def _flagged_sql(entry: str, shift_list: str) -> str:
    """ Any copy flagged leaves out the whole list: its shifts share one referencing. """

    return ('SELECT 1 FROM {table} AS r WHERE r.flagged AND r.entry_id = {e} AND r.assigned_chem_shift_list_id = {l}'
            .format(table=REFERENCING, e=entry, l=shift_list))


def needs_quality_filter(arguments: dict) -> bool:
    return bool(arguments.get('entry_set') == 'filtered' or arguments.get('exclude_misreferenced')
                or any(name in arguments for name in CLASS_FILTERS))


def has_table(cur, table: str) -> bool:
    cur.execute('SELECT to_regclass(%s) IS NOT NULL AS there', [table])
    return cur.fetchone()['there']


def check_available(cur, arguments: dict) -> None:
    """ Raises RequestException if a filter needs a table this database doesn't have. """

    for asked, table, name in ((arguments.get('entry_set') == 'filtered', EXCLUDED_ENTRIES, 'entry_set "filtered"'),
                               (arguments.get('exclude_misreferenced'), REFERENCING, 'exclude_misreferenced')):
        if asked and not has_table(cur, table):
            raise RequestException('%s is not available yet: its table (%s) is not in this database, and is built by '
                                   'the next database reload. Leave it out for now.' % (name, table))


def quality_conditions(arguments: dict, params: dict, entry: str, shift_list: str, assembly: str,
                       comp_id: str) -> list[str]:
    """ SQL conditions for the filters asked for, on a query whose columns for the entry, the shift list,
    the entity assembly and the residue type are given as SQL. """

    of_entries = '"Entry_ID" = ANY(%(entry_ids)s)' if 'entry_ids' in arguments else 'TRUE'
    conditions = []
    if arguments.get('entry_set') == 'filtered':
        conditions.append('NOT EXISTS (%s)' % _excluded_sql(entry, _applies_to(comp_id)))
    if arguments.get('exclude_misreferenced'):
        conditions.append('NOT EXISTS (%s)' % _flagged_sql(entry, '%s::text' % shift_list))
    for name, source, keys, columns in (
            ('sample_states', sample_state_sql(of_entries), (entry, '%s::text' % shift_list), 'entry_id, list_id'),
            ('folding_states', folding_state_sql(of_entries), (entry, '%s::text' % assembly), 'entry_id, assembly_id'),
            ('paramagnetic', paramagnetic_sql(of_entries), (entry,), 'entry_id')):
        if name not in arguments:
            continue
        # The class is the column named as the filter, in the singular
        column = name.removesuffix('s')
        params[name] = arguments[name]
        if 'unknown' not in arguments[name]:
            conditions.append('(%s) IN (SELECT %s FROM (%s) AS q WHERE q.%s = ANY(%%(%s)s))'
                              % (', '.join(keys), columns, source, column, name))
        else:
            # What has no row (no such molecule, nothing said) is unknown too, so: not of another class
            conditions.append('(%s) IS NOT TRUE' % '(%s) IN (SELECT %s FROM (%s) AS q WHERE q.%s <> ALL(%%(%s)s))'
                              % (', '.join(keys), columns, source, column, name))
    return conditions


def quality_report(cur, arguments: dict, params: dict, base: str) -> dict:
    """ What each filter asked for leaves out, on its own, of the shift lists the other arguments select.
    `base` is SQL for their distinct entry_id, list_id, assembly_id and comp_id (residue type), all text.
    It runs once, as it can read much of the archive; the rest works on what it returned. """

    cur.execute('SELECT DISTINCT b.entry_id, b.list_id, b.assembly_id, %s AS polymer FROM (%s) AS b'
                % (_applies_to('b.comp_id'), base), params)
    rows = cur.fetchall()
    names = ('entry_id', 'list_id', 'assembly_id', 'polymer')
    params = dict(params, **{'base_' + name: [row[name] for row in rows] for name in names})
    ctes = 'WITH base AS MATERIALIZED (SELECT * FROM unnest(%s) AS b(%s))\n' % (
        ', '.join('%%(base_%s)s::text[]' % name for name in names), ', '.join(names))

    of_entries = '"Entry_ID" = ANY(%(entry_ids)s)' if 'entry_ids' in arguments else 'TRUE'
    lists = 'count(DISTINCT (b.entry_id, b.list_id))'
    report = {'before': {'entries': len({row['entry_id'] for row in rows}),
                         'shift_lists': len({(row['entry_id'], row['list_id']) for row in rows})}}
    if arguments.get('entry_set') == 'filtered':
        cur.execute(ctes + """
SELECT x.reason, count(DISTINCT b.entry_id) AS entries, GROUPING(x.reason) AS is_total
FROM base AS b JOIN {table} AS x ON x.entry_id = b.entry_id
 AND (x.applies_to = b.polymer OR (b.polymer = 'other' AND x.reason IN ('aromatic ligand', 'paramagnetic')))
GROUP BY GROUPING SETS ((), (x.reason))""".format(table=EXCLUDED_ENTRIES), params)
        rows = cur.fetchall()
        report['entry_set'] = {'entries_left_out': next(row['entries'] for row in rows if row['is_total']),
                               'by_reason': {row['reason']: row['entries'] for row in rows if not row['is_total']}}
    if arguments.get('exclude_misreferenced'):
        cur.execute(ctes + """
SELECT {lists} FILTER (WHERE EXISTS ({flagged})) AS shift_lists_left_out,
       {lists} FILTER (WHERE NOT EXISTS (SELECT 1 FROM {table} AS r WHERE r.entry_id = b.entry_id
                                          AND r.assigned_chem_shift_list_id = b.list_id)) AS shift_lists_not_assessed
FROM base AS b""".format(lists=lists, flagged=_flagged_sql('b.entry_id', 'b.list_id'), table=REFERENCING), params)
        report['exclude_misreferenced'] = dict(cur.fetchone())
    for name, source, on in (
            ('sample_states', sample_state_sql(of_entries), 'q.entry_id = b.entry_id AND q.list_id = b.list_id'),
            ('folding_states', folding_state_sql(of_entries), 'q.entry_id = b.entry_id AND q.assembly_id = b.assembly_id'),
            ('paramagnetic', paramagnetic_sql(of_entries), 'q.entry_id = b.entry_id')):
        if name in arguments:
            cur.execute(ctes + "SELECT coalesce(q.%s, 'unknown') AS class, %s AS shift_lists FROM base AS b "
                               "LEFT JOIN (%s) AS q ON %s GROUP BY 1 ORDER BY 2 DESC"
                        % (name.removesuffix('s'), lists, source, on), params)
            counts = {row['class']: row['shift_lists'] for row in cur.fetchall()}
            report[name] = {'kept': arguments[name], 'shift_lists_by_class': counts}
    return report


def describe_lists(cur, entries: list) -> dict:
    """ What is known of the kind of sample and the referencing of the shift lists of these entries:
    {(entry_id, list_id): {sample_state, sample_types, paramagnetic, folding_states, referencing}}.
    folding_states is {entity_assembly_id: state} for the entry's molecules. referencing is a list with
    PANAV's offsets per copy of a protein, or None where the database doesn't have them. """

    params = {'entries': list(entries)}
    of_entries = '"Entry_ID" = ANY(%(entries)s)'
    cur.execute(paramagnetic_sql(of_entries), params)
    paramagnetic = {row['entry_id']: row['paramagnetic'] for row in cur.fetchall()}
    cur.execute(folding_state_sql(of_entries) + ' ORDER BY length(ea."ID"::text), ea."ID"::text', params)
    folding = {}
    for row in cur.fetchall():
        folding.setdefault(row['entry_id'], {})[row['assembly_id']] = row['folding_state']
    referencing = {}
    assessed = has_table(cur, REFERENCING)
    if assessed:
        cur.execute("""SELECT entry_id, assigned_chem_shift_list_id AS list_id, entity_assembly_id, flagged,
       offset_c, offset_ca, offset_cb, offset_n FROM {table} WHERE entry_id = ANY(%(entries)s)
ORDER BY length(entity_assembly_id), entity_assembly_id""".format(table=REFERENCING), params)
        for row in cur.fetchall():
            referencing.setdefault((row.pop('entry_id'), row.pop('list_id')), []).append(dict(row))
    cur.execute(sample_state_sql(of_entries), params)
    return {(row['entry_id'], row['list_id']): {
        'sample_state': row['sample_state'], 'sample_types': row['sample_types'] or [],
        'paramagnetic': paramagnetic.get(row['entry_id'], 'unknown'),
        'folding_states': folding.get(row['entry_id'], {}),
        'referencing': referencing.get((row['entry_id'], row['list_id']), []) if assessed else None,
    } for row in cur.fetchall()}


def quality_notes(arguments: dict) -> list[str]:
    notes = []
    if needs_quality_filter(arguments):
        notes.append('filters_applied gives, for each filter on the kind of data, what it leaves out on its own of the '
                     'shift lists the other arguments select ("before"); one list can be left out by several, or have '
                     'molecules of several classes.')
    if arguments.get('entry_set') == 'filtered':
        notes.append('entry_set "filtered" uses the entries of the filtered tables at '
                     'https://bmrb.io/ref_info/csstats.php. An entry is left out whole, even for one bad value. '
                     'Residues other than the standard amino acids and nucleotides, which those tables don\'t cover, '
                     'lose only entries with an aromatic ligand or a paramagnetic molecule.')
    if arguments.get('exclude_misreferenced'):
        notes.append(REFERENCING_NOTE + ' Lists that were not assessed, such as those of nucleic acids, are kept.')
    if any(name in arguments for name in CLASS_FILTERS):
        notes.append(SAMPLE_NOTE)
    return notes


def quality_tables(arguments: dict) -> list[str]:
    return (([EXCLUDED_ENTRIES] if arguments.get('entry_set') == 'filtered' else [])
            + ([REFERENCING] if arguments.get('exclude_misreferenced') else [])
            + (['Sample', 'Chem_shift_experiment', 'Entry'] if 'sample_states' in arguments else [])
            + (['Entity_assembly'] if 'folding_states' in arguments else [])
            + (['Entity', 'Assembly'] if 'paramagnetic' in arguments else []))
