""" Chemical shift referencing of every BMRB protein shift list: PANAV's reference offsets for
13C' (C), 13CA, 13CB and 15N, and the shifts it finds deviant or suspicious, per shift list and
chain. A list referenced to the wrong standard is off by a constant for a nucleus, which biases
every comparison with random-coil values, statistics or structure. The deposited values are not
changed (the user's decision, 2026-12-21): the offsets are there to filter on or to correct with.

PANAV (Wang, Wang & Wishart 2010, J Biomol NMR 47:85) is panav_rs, its Rust port
(https://github.com/bmrb-io/panav, the PANAV the BMRB API's validation runs), with six bugs of the
Java PANAV fixed (its CHANGES.md), so its results differ from the Java's for some lists. It is run
on the shifts of each list and entity_assembly_id from bmrb_shifts, in shift ID order: their
Comp_index_ID, Comp_ID, Atom_ID and Val, which are all PANAV reads of them, and on the entity's
sequence from bmrb_sequences, for the residue before each (its 15N statistics depend on it). The
Java PANAV gave the same output for a loop built from bmrb_shifts as for the deposited one on every
list of entries 4020, 5387, 6457, 15000, 17769 and 18857 (2026-12-21). Not per whole list: PANAV
reads only residue numbers, so a list with two chains would mix them (as the API's commit 4948ba4
explains).

panav_rs gives no offset for a nucleus with 20 or fewer shifts that go into it (not CB of Gly and
Cys, nor N of Pro): it is null here. The counts of shifts are stored with the offsets. It takes
about a millisecond a list, so nothing is cached.
"""

import importlib.metadata
import logging
from concurrent.futures import ThreadPoolExecutor

import panav_rs
import pyarrow as pa

from reboxitory.columns import B, D, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

CITATION = ('Wang B, Wang Y, Wishart DS (2010) A probabilistic approach for validating protein NMR chemical shift '
            'assignments. J Biomol NMR 47:85-99. doi:10.1007/s10858-010-9407-y')
# PANAV's names for the offsets, and the atom each is for
NUCLEI = {'CO': 'C', 'CA': 'CA', 'CB': 'CB', 'N': 'N'}
# flagged: an offset at least this large (ppm); panav_rs gives one only from more than 20 shifts. This pipeline's
#  choice, not PANAV's. Its 13C offsets for well referenced lists are a few tenths of a ppm; its 15N ones
#  scatter more (ubiquitin, 6457: +1.09; the lists of 18857: -1.2 to -1.6), hence the larger N threshold
FLAG_PPM = {'C': 1.0, 'CA': 1.0, 'CB': 1.0, 'N': 2.0}

TABLES = {
    'bmrb_shift_referencing': {
        'description': 'One row per BMRB protein shift list and copy of the entity (entity_assembly_id): PANAV\'s '
                       'chemical shift reference offsets (%s) for C (carbonyl), CA, CB and N, and the assignments '
                       'it finds deviant or suspicious. An offset is the correction PANAV estimates, to add to the '
                       'deposited values (entry 7351: C\' median 173.2 ppm, offset +2.63). It is null where the '
                       'list has too few shifts of that atom to estimate one (20 or fewer). The deposited shifts '
                       'are not corrected anywhere in this database: filter on flagged or the offsets, or add them in '
                       'SQL. '
                       'Shifts without an Entity_assembly_ID are not given to PANAV.' % CITATION,
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'The shift list (bmrb_shift_lists).'),
            ('entity_assembly_id', I, 'Which copy of the entity: one PANAV run per copy.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('status', S, '"ok", or why there are no offsets ("failed: ...", where PANAV fails).'),
            ('no_reference', B, 'PANAV found no offset for any of the four nuclei, because the list has too few '
                                'shifts of each (20 or fewer): all four are null.'),
        ] + [(name, kind, text) for atom in NUCLEI.values() for name, kind, text in (
            ('offset_%s' % atom.lower(), D, 'PANAV\'s %s offset, ppm (add to the deposited values); null with 20 or '
                                            'fewer %s shifts that go into it, or without a result.' % (atom, atom)),
            ('n_%s' % atom.lower(), I, '%s shifts given to PANAV.' % atom))] + [
            ('flagged', B, 'At least one offset is as large as %g ppm (13C) or %g ppm (15N): '
                           'this pipeline\'s thresholds, not PANAV\'s (its 13C offsets for well referenced '
                           'lists are a few tenths of a ppm; its 15N ones scatter more, about 1 ppm for ubiquitin, '
                           '6457). Apply your own on the offsets.' % (FLAG_PPM['CA'], FLAG_PPM['N'])),
            ('n_deviant', I, 'Assignments PANAV calls deviant (likely misassigned).'),
            ('n_suspicious', I, 'Assignments PANAV calls suspicious, after re-referencing.'),
            ('deviant', LS, 'Those assignments, "residue number:residue:atom:value" as PANAV prints them.'),
            ('suspicious', LS, 'The suspicious ones, the same way.'),
        ],
    },
}

PARAMETERS = {'program': 'PANAV (panav_rs %s, https://github.com/bmrb-io/panav)'
                         % importlib.metadata.version('panav_rs'), 'flag_ppm': FLAG_PPM}


def _schema() -> pa.Schema:
    return pa.schema([pa.field(c, k) for c, k, _ in TABLES['bmrb_shift_referencing']['columns']])


def _create(con, rows: list) -> None:
    con.register('referencing_arrow', pa.Table.from_pylist(rows, schema=_schema()))
    con.execute('CREATE TABLE bmrb_shift_referencing AS SELECT * FROM referencing_arrow ORDER BY %s'
                % TABLES['bmrb_shift_referencing']['order'])
    con.unregister('referencing_arrow')


def shift_value(value) -> str:
    """ A value of bmrb_shifts as PANAV is given it: as it was written into the loop the Java PANAV read. """
    return '.' if value is None else repr(value) if isinstance(value, float) else str(value)


def run_panav(rows: list, sequence: list | None = None) -> dict:
    """ PANAV on the rows of one job (see _jobs()) and its entity's sequence ([(comp_index_id, comp_id)], if known):
    {'status': 'ok' or 'failed: ...', and if ok 'offsets' (PANAV name: ppm, None for a nucleus with too few shifts),
    'no_reference' (all four are None), 'deviant' and 'suspicious' ("residue number:residue:atom:value")}. """
    shifts = [[shift_value(v) for v in (index, comp, atom, value)]
              for _, _, _, index, _, comp, atom, _, _, value, *_ in rows]
    try:
        found = panav_rs.check_shifts(shifts, sequence=sequence or None)
    except panav_rs.PanavError as error:
        return {'status': 'failed: %s' % str(error)[:200]}

    def flagged(found_shifts):
        return [':'.join(shift) for shift in found_shifts]

    return {'status': 'ok', 'no_reference': found.offsets is None,
            'offsets': found.offsets or dict.fromkeys(NUCLEI),
            'deviant': flagged(found.deviants), 'suspicious': flagged(found.suspicious)}


def _jobs(con) -> list:
    """ One job per (entry, list, entity_assembly_id): its key and its loop rows. """

    rows = con.execute("""
SELECT entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id,
       shift_id, comp_index_id, comp_id, atom_id, atom_type, isotope, value, value_error, ambiguity_code
  FROM bmrb_shifts
 WHERE entity_assembly_id IS NOT NULL AND value IS NOT NULL
 ORDER BY entry_id, assigned_chem_shift_list_id, entity_assembly_id, shift_id""").fetchall()
    groups = {}
    for entry_id, list_id, assembly, entity_id, shift_id, index, comp, atom, atom_type, isotope, value, error, \
            ambiguity in rows:
        groups.setdefault((entry_id, list_id, assembly, entity_id), []).append(
            (shift_id, assembly, entity_id, index, index, comp, atom, atom_type, isotope, value, error, ambiguity,
             list_id))
    return list(groups.items())


def _sequences(con) -> dict:
    """ (entry_id, entity_id): [(comp_index_id, comp_id)], from bmrb_sequences if the release has it. """

    if not con.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'bmrb_sequences'").fetchall()[0][0]:
        return {}
    sequences = {}
    for entry_id, entity_id, index, comp in con.execute(
            'SELECT entry_id, entity_id, comp_index_id, comp_id FROM bmrb_sequences '
            'ORDER BY entry_id, entity_id, comp_index_id').fetchall():
        sequences.setdefault((entry_id, entity_id), []).append((index, comp))
    return sequences


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    con = context.con
    info = context.info.setdefault('referencing', {'citation': CITATION})
    has_shifts = con.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'bmrb_shifts'").fetchall()[0][0]
    if not has_shifts:
        info['skipped'] = 'no bmrb_shifts table'
        logger.info('referencing: skipped (%s)', info['skipped'])
        _create(con, [])
        return
    jobs = _jobs(con)
    sequences = _sequences(con)

    def one(job):
        key, rows = job
        return key, rows, run_panav(rows, sequences.get((key[0], key[3])))

    out = []
    # panav_rs releases the GIL while it runs
    with ThreadPoolExecutor(max_workers=max(1, context.settings.workers)) as pool:
        for (entry_id, list_id, assembly, entity_id), rows, parsed in pool.map(one, jobs):
            counts = {atom: sum(1 for r in rows if r[6] == atom) for atom in NUCLEI.values()}
            row = dict(entry_id=entry_id, assigned_chem_shift_list_id=list_id, entity_assembly_id=assembly,
                       entity_id=entity_id, status=parsed['status'], flagged=False)
            row.update({'n_%s' % atom.lower(): n for atom, n in counts.items()})
            if parsed['status'] == 'ok':
                row.update(no_reference=parsed['no_reference'], n_deviant=len(parsed['deviant']),
                           n_suspicious=len(parsed['suspicious']), deviant=parsed['deviant'],
                           suspicious=parsed['suspicious'])
                for name, atom in NUCLEI.items():
                    offset = parsed['offsets'][name]
                    row['offset_%s' % atom.lower()] = offset
                    if offset is not None and abs(offset) >= FLAG_PPM[atom]:
                        row['flagged'] = True
            out.append(row)
    _create(con, out)
    statuses = {}
    for row in out:
        statuses[row['status'].split(':')[0]] = statuses.get(row['status'].split(':')[0], 0) + 1
    info.update(runs=len(out), flagged=sum(r['flagged'] for r in out), statuses=statuses, flag_ppm=FLAG_PPM)
    logger.info('referencing: %d runs, %d flagged, %s', len(out), info['flagged'], statuses)


STEP = ReleaseStep(name='referencing', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
