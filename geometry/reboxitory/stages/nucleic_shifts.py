""" BMRB's assigned chemical shifts of RNA and DNA, and the PDB residues they belong to. TODO.md: L.

They are kept out of bmrb_shifts, bmrb_entity_map and bmrb_residue_map, which are about proteins: the
steps built on those (random coil shifts, PANAV, RCI, shift statistics) and the "bmrb" set of chains
expect amino acids. The conditions of every shift list, nucleic acids' included, are in
bmrb_shift_lists. Read from BMRB's database as in bmrb_shifts.py, and empty when it can't be.

The map: each nucleic acid entity of a linked BMRB entry is aligned to the nucleic acid entities of the PDB
entry (by letters, modified nucleotides as their parent; overhanging ends free). The protein rule asks for ten
identical residues, more than many of these have, so here the match has to cover the shorter of the two instead,
and only the best match in the PDB entry is kept: the two strands of a duplex are different entities.
"""

import functools
import logging
import os

import pyarrow as pa
from Bio.Align import PairwiseAligner

from reboxitory.columns import B, D, I, LS, S
from reboxitory.stages import ReleaseStep
from reboxitory.stages.bmrb_shifts import CREATE_SHIFTS, SEQUENCES_SQL, SHIFT_TABLES, SHIFTS_SQL, PROTEIN

logger = logging.getLogger(__name__)

ENABLED = True

PARAMETERS = {
    # Of the residues of the shorter sequence, the share that must be aligned to an identical one
    'min_identical': 0.8,
    # Shorter than this, nothing can be told from the sequence
    'min_length': 3,
}
NUCLEIC = """e."Polymer_type" IN ('polyribonucleotide', 'polydeoxyribonucleotide',
                         'polydeoxyribonucleotide/polyribonucleotide hybrid')"""

MAP_COLUMNS = [
    ('entry_id', S, 'BMRB entry ID.'),
    ('entity_id', S, 'BMRB entity ID.'),
    ('comp_index_id', I, 'BMRB residue number (Comp_index_ID).'),
    ('bmrb_comp_id', S, 'BMRB residue code.'),
    ('pdb_id', S, 'PDB ID.'),
    ('pdb_entity_id', S, 'PDB entity ID (nucleic_chains.entity_id).'),
    ('label_seq_id', I, 'mmCIF label_seq_id: the position in the PDB entity sequence.'),
    ('pdb_comp_id', S, 'PDB residue code.'),
    ('identical', B, 'The two are the same nucleotide (modified ones as their parent).'),
    ('match_types', LS, 'The kinds of link between the two entries: "exact" (deposited together) or "author" (named '
                        'by the depositors).'),
    ('identity', D, 'Share of the aligned residues of the two entities that are identical.'),
]

TABLES = {
    'bmrb_nucleic_shifts': {
        'description': 'One row per assigned chemical shift of an RNA or DNA entity in BMRB, every entry, whether or '
                       'not it is linked to a PDB entry: bmrb_shifts for nucleic acids, with the same columns. As '
                       'deposited; there are no reference values or referencing checks for these. Conditions: join '
                       'bmrb_shift_lists on (entry_id, assigned_chem_shift_list_id). PDB residues: the view '
                       'bmrb_nucleic_shifts_mapped.',
        'order': SHIFT_TABLES['bmrb_shifts']['order'],
        'columns': [(name, kind, {
            'entity_id': 'BMRB entity ID (bmrb_nucleic_residue_map.entity_id).',
            'comp_index_id': 'BMRB residue number (Comp_index_ID; bmrb_nucleic_residue_map.comp_index_id).',
            'comp_id': 'Residue code, upper case: A, C, G, U for RNA; DA, DC, DG, DT for DNA; or a modified one.',
            'atom_id': 'Atom name as deposited, such as "H8", "H1\'", "C6", "P". Names with a prime need the '
                       'quote doubled in SQL: atom_id = \'H1\'\'\'.',
        }.get(name, description)) for name, kind, description in SHIFT_TABLES['bmrb_shifts']['columns']],
    },
    'bmrb_nucleic_residue_map': {
        'description': 'Residue to residue: each aligned residue of an RNA or DNA entity in BMRB and the PDB residue '
                       'it corresponds to, for exact and author links: bmrb_residue_map for nucleic acids. A BMRB '
                       'entity maps to its best match in a PDB entry (to several, when the entry has the same '
                       'sequence as several entities). Join nucleic_chains on pdb_id and entity_id = pdb_entity_id, '
                       'then base_stacking or nucleic_hbonds on (pdb_id, a_label_asym_id = label_asym_id, '
                       'a_label_seq_id = label_seq_id).',
        'order': 'entry_id, entity_id, pdb_id, pdb_entity_id, comp_index_id',
        'columns': MAP_COLUMNS,
    },
}
VIEW_SQL = """
SELECT s.*, r.pdb_id, r.pdb_entity_id, r.label_seq_id, r.pdb_comp_id, r.identical, r.match_types
FROM bmrb_nucleic_shifts AS s
JOIN bmrb_nucleic_residue_map AS r USING (entry_id, entity_id, comp_index_id)"""
VIEWS = {
    'bmrb_nucleic_shifts_mapped': {
        'view': True,
        'description': 'View: bmrb_nucleic_shifts joined to bmrb_nucleic_residue_map, one row per shift and PDB entity '
                       'its residue maps to. Every chain of the entity matches: join nucleic_chains on pdb_id and '
                       'entity_id = pdb_entity_id for its label_asym_id. Filter on list_contains(match_types, '
                       '\'exact\') for structures deposited with the entry.',
        'columns': TABLES['bmrb_nucleic_shifts']['columns'] + MAP_COLUMNS[4:10],
    },
}

ALIGNER = PairwiseAligner(mode='global', match_score=5, mismatch_score=-4, open_gap_score=-12, extend_gap_score=-1)
ALIGNER.end_gap_score = 0


@functools.lru_cache(maxsize=20_000)
def align(query: str, target: str) -> tuple:
    """ ((query index, target index), ...) of two one-letter sequences, overhanging ends free. """

    if not query or not target:
        return ()
    result = ALIGNER.align(query, target)[0]
    return tuple((int(qs) + k, int(ts) + k) for (qs, qe), (ts, _) in zip(*result.aligned) for k in range(int(qe - qs)))


def residue_map(links: list, bmrb: dict, pdb: dict) -> list[dict]:
    """ The rows of bmrb_nucleic_residue_map. links: bmrb.BmrbLinks.links. bmrb: {(entry_id, entity_id):
    [(comp_index_id, comp_id), ...]}. pdb: {pdb_id: {entity_id: [comp_id, ...]}}. """

    from reboxitory.bmrb import MATCH_TYPES, one_letter

    by_entry = {}
    for entry_id, entity_id in bmrb:
        by_entry.setdefault(entry_id, []).append(entity_id)
    pairs = {}
    for link in links:
        # A link that names an entity is for that one only
        for entity_id in by_entry.get(link['entry_id'], []):
            if link['entity_id'] in (None, entity_id) and link['pdb_id'] in pdb:
                pairs.setdefault((link['entry_id'], entity_id, link['pdb_id']), set()).add(link['match_type'])

    rows = []
    for (entry_id, entity_id, pdb_id), match_types in pairs.items():
        residues = bmrb[(entry_id, entity_id)]
        query = ''.join(one_letter(comp_id) for _, comp_id in residues)
        found = []
        for pdb_entity_id, comp_ids in pdb[pdb_id].items():
            target = ''.join(one_letter(comp_id) for comp_id in comp_ids)
            aligned = align(query, target)
            identical = [query[q] == target[t] != 'X' for q, t in aligned]
            shorter = min(len(query), len(target))
            if shorter >= PARAMETERS['min_length'] and sum(identical) >= PARAMETERS['min_identical'] * shorter:
                found.append((sum(identical), pdb_entity_id, comp_ids, aligned, identical))
        best = max((f[0] for f in found), default=0)
        for n_identical, pdb_entity_id, comp_ids, aligned, identical in found:
            if n_identical < best:
                continue
            rows += [{'entry_id': entry_id, 'entity_id': entity_id, 'comp_index_id': residues[q][0],
                      'bmrb_comp_id': residues[q][1], 'pdb_id': pdb_id, 'pdb_entity_id': pdb_entity_id,
                      'label_seq_id': t + 1, 'pdb_comp_id': comp_ids[t], 'identical': same,
                      'match_types': [m for m in MATCH_TYPES if m in match_types],
                      'identity': n_identical / len(aligned)} for (q, t), same in zip(aligned, identical)]
    return rows


def _create(con, name: str, rows: list) -> None:
    table = TABLES[name]
    schema = pa.schema([pa.field(column, kind) for column, kind, _ in table['columns']])
    con.register('nucleic_arrow', pa.Table.from_pylist(rows, schema=schema))
    con.execute('CREATE TABLE %s AS SELECT * FROM nucleic_arrow ORDER BY %s' % (name, table['order']))
    con.unregister('nucleic_arrow')


def _read(context, connection) -> dict:
    """ Creates bmrb_nucleic_shifts; returns the sequences, {(entry_id, entity_id): [(comp_index_id, comp_id)]}. """

    from reboxitory.stages.bmrb_shifts import _copy_out

    path = context.building / 'bmrb-nucleic-shifts.csv'
    try:
        _copy_out(connection, SHIFTS_SQL.replace(PROTEIN, NUCLEIC), path)
        context.con.execute(CREATE_SHIFTS.replace('CREATE TABLE bmrb_shifts', 'CREATE TABLE bmrb_nucleic_shifts'),
                            [str(path)])
    finally:
        if path.exists():
            os.unlink(path)
    sequences = {}
    with connection.cursor() as cur:
        cur.execute(SEQUENCES_SQL.replace(PROTEIN, NUCLEIC))
        for entry_id, entity_id, comp_index_id, comp_id in cur.fetchall():
            try:
                index = int(float(comp_index_id))
            except (TypeError, ValueError):
                continue
            if comp_id:
                residues = sequences.setdefault((entry_id, entity_id), {})
                # Several residues at one position: the alphabetically first, as bmrb_sequences
                residues[index] = min(residues.get(index, comp_id.upper()), comp_id.upper())
    return {key: sorted(residues.items()) for key, residues in sequences.items()}


def run(context) -> None:
    """ context: stages.ReleaseContext. Needs the entry table nucleic_chains. """

    from reboxitory import bmrb_db

    con = context.con
    rows, info = [], {}
    try:
        info['source'] = bmrb_db.describe_source(context.settings)
    except RuntimeError as error:
        logger.warning('No BMRB nucleic acid shifts in this release: %s', error)
        _create(con, 'bmrb_nucleic_shifts', [])
        info.update(source=None, note=str(error))
    else:
        with bmrb_db.connect(context.settings) as connection:
            sequences = _read(context, connection)
        pdb = {}
        for pdb_id, entity_id, comp_ids in con.execute(
                'SELECT DISTINCT pdb_id, entity_id, comp_ids FROM nucleic_chains ORDER BY pdb_id, entity_id').fetchall():
            pdb.setdefault(pdb_id, {})[entity_id] = comp_ids
        if context.bmrb is not None:
            rows = residue_map(context.bmrb.links, sequences, pdb)
        info.update(shifts=con.execute('SELECT count(*) FROM bmrb_nucleic_shifts').fetchall()[0][0],
                    entities=len(sequences), entities_mapped=len({(r['entry_id'], r['entity_id']) for r in rows}))
        logger.info('nucleic_shifts: %(shifts)d shifts, %(entities_mapped)d of %(entities)d entities mapped', info)
    _create(con, 'bmrb_nucleic_residue_map', rows)
    con.execute('CREATE VIEW bmrb_nucleic_shifts_mapped AS ' + VIEW_SQL)
    context.info['nucleic_shifts'] = info


STEP = ReleaseStep(name='nucleic_shifts', tables={**TABLES, **VIEWS}, run=run, enabled=ENABLED, parameters=PARAMETERS)
