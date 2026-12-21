""" Chemical shift referencing of every BMRB protein shift list: PANAV's reference offsets for
13C' (C), 13CA, 13CB and 15N, and the shifts it finds deviant or suspicious, per shift list and
chain. A list referenced to the wrong standard is off by a constant for a nucleus, which biases
every comparison with random-coil values, statistics or structure. The deposited values are not
changed (the user's decision, 2026-12-21): the offsets are there to filter on or to correct with.

PANAV (Wang, Wang & Wishart 2010, J Biomol NMR 47:85; the jar the BMRB API's validation runs,
copied into reboxitory/data with its licence note) is run on one NMR-STAR shift loop per list and
entity_assembly_id, built from bmrb_shifts (ID, Entity_assembly_ID, Entity_ID, Comp_index_ID,
Seq_ID, Comp_ID, Atom_ID, Atom_type, Atom_isotope_number, Val, Val_err, Ambiguity_code,
Assigned_chem_shift_list_ID). PANAV gave the same output for such a loop as for the deposited
one on every list of entries 4020, 5387, 6457, 15000, 17769 and 18857 (2026-12-21). Not per whole
list: PANAV reads only residue numbers, so a list with two chains would mix them (as the API's
commit 4948ba4 explains).

PANAV prints an offset for each of the four nuclei whether or not the list has any of its shifts
(15000, without CA or CB shifts, gets CA -0.19 and CB 0.12 ppm), so an offset is kept only where
the loop had shifts of that atom; the counts are stored with it. Its output is cached by the
SHA-256 of the jar and the loop (work/panav/), so a release build reruns only changed lists.
"""

import hashlib
import logging
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow as pa

from reboxitory.columns import B, D, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

JAR = Path(__file__).resolve().parent.parent / 'data' / 'panav.jar'
CITATION = ('Wang B, Wang Y, Wishart DS (2010) A probabilistic approach for validating protein NMR chemical shift '
            'assignments. J Biomol NMR 47:85-99. doi:10.1007/s10858-010-9407-y')
# Seconds one run may take (most take a tenth of a second)
TIMEOUT = 120
# PANAV's names for the offsets, and the atom each is for
NUCLEI = {'CO': 'C', 'CA': 'CA', 'CB': 'CB', 'N': 'N'}
# flagged: an offset at least this large (ppm) from at least MIN_SHIFTS shifts of its atom. This pipeline's
#  choice, not PANAV's. Its 13C offsets for well referenced lists are a few tenths of a ppm; its 15N ones
#  scatter more (ubiquitin, 6457: +1.09; the lists of 18857: -1.2 to -1.6), hence the larger N threshold
FLAG_PPM = {'C': 1.0, 'CA': 1.0, 'CB': 1.0, 'N': 2.0}
MIN_SHIFTS = 10
TAGS = ('ID', 'Entity_assembly_ID', 'Entity_ID', 'Comp_index_ID', 'Seq_ID', 'Comp_ID', 'Atom_ID', 'Atom_type',
        'Atom_isotope_number', 'Val', 'Val_err', 'Ambiguity_code', 'Assigned_chem_shift_list_ID')

TABLES = {
    'bmrb_shift_referencing': {
        'description': 'One row per BMRB protein shift list and copy of the entity (entity_assembly_id): PANAV\'s '
                       'chemical shift reference offsets (%s) for C (carbonyl), CA, CB and N, and the assignments '
                       'it finds deviant or suspicious. An offset is the correction PANAV estimates, to add to the '
                       'deposited values (entry 15000: C\' median 179.8 ppm, offset -3.42). It is null where the '
                       'list has no shifts of that atom (PANAV prints one anyway). The deposited shifts are not '
                       'corrected anywhere in this database: filter on flagged or the offsets, or add them in SQL. '
                       'Shifts without an Entity_assembly_ID are not given to PANAV.' % CITATION,
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'The shift list (bmrb_shift_lists).'),
            ('entity_assembly_id', I, 'Which copy of the entity: one PANAV run per copy.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('status', S, '"ok", or why there are no offsets ("failed: ...", "timeout", "unparsed").'),
            ('no_reference', B, 'PANAV printed "No reference offsets required" and no offsets (taken as 0 where the '
                                'list has shifts of the atom). It prints the same for a list too small to estimate '
                                'any, so check the counts.'),
        ] + [(name, kind, text) for atom in NUCLEI.values() for name, kind, text in (
            ('offset_%s' % atom.lower(), D, 'PANAV\'s %s offset, ppm (add to the deposited values); null without %s '
                                            'shifts or without a result.' % (atom, atom)),
            ('n_%s' % atom.lower(), I, '%s shifts given to PANAV.' % atom))] + [
            ('flagged', B, 'At least one offset is as large as %g ppm (13C) or %g ppm (15N), from at least %d shifts of '
                           'its atom: this pipeline\'s thresholds, not PANAV\'s (its 13C offsets for well referenced '
                           'lists are a few tenths of a ppm; its 15N ones scatter more, about 1 ppm for ubiquitin, '
                           '6457). Apply your own on the offsets.' % (FLAG_PPM['CA'], FLAG_PPM['N'], MIN_SHIFTS)),
            ('n_deviant', I, 'Assignments PANAV calls deviant (likely misassigned).'),
            ('n_suspicious', I, 'Assignments PANAV calls suspicious, after re-referencing.'),
            ('deviant', LS, 'Those assignments, "residue number:residue:atom:value" as PANAV prints them.'),
            ('suspicious', LS, 'The suspicious ones, the same way.'),
        ],
    },
}

PARAMETERS = {'program': 'PANAV (reboxitory/data/panav.jar)', 'flag_ppm': FLAG_PPM, 'min_shifts': MIN_SHIFTS}

_OFFSET = re.compile(r'^\s*(CO|CA|CB|N):\s*(-?[0-9.]+)\s*ppm', re.IGNORECASE)
_COUNT = re.compile(r'^\s*Num(?:ber)? of (?:of )?(Deviant|Suspicious) Assignments[^:]*:\s*([0-9]+)', re.IGNORECASE)


def _schema() -> pa.Schema:
    return pa.schema([pa.field(c, k) for c, k, _ in TABLES['bmrb_shift_referencing']['columns']])


def _create(con, rows: list) -> None:
    con.register('referencing_arrow', pa.Table.from_pylist(rows, schema=_schema()))
    con.execute('CREATE TABLE bmrb_shift_referencing AS SELECT * FROM referencing_arrow ORDER BY %s'
                % TABLES['bmrb_shift_referencing']['order'])
    con.unregister('referencing_arrow')


def loop_text(rows: list) -> str:
    """ An NMR-STAR shift loop with TAGS, from rows of those values in that order. """

    def value(v):
        return '.' if v is None else repr(v) if isinstance(v, float) else str(v)

    lines = ['loop_'] + ['    _Atom_chem_shift.%s' % tag for tag in TAGS] + ['']
    lines += ['  ' + ' '.join(value(v) for v in row) for row in rows]
    return '\n'.join(lines + ['', 'stop_', ''])


def parse_output(text: str) -> dict:
    """ PANAV's standard output: {'offsets': {PANAV name: ppm}, 'no_reference': bool, 'deviant': [...],
    'suspicious': [...]}; ValueError if it isn't PANAV's report. """

    lines = text.splitlines()
    result = {'offsets': {}, 'no_reference': bool(lines) and 'no reference' in lines[0].lower(),
              'deviant': [], 'suspicious': []}
    current, expected = None, {}
    for line in lines:
        offset, count = _OFFSET.match(line), _COUNT.match(line)
        if offset:
            result['offsets'][offset.group(1).upper()] = float(offset.group(2))
            current = None
        elif count:
            current = count.group(1).lower()
            expected[current] = int(count.group(2))
        elif current and line.strip():
            result[current].append(':'.join(token.rstrip(':') for token in line.split()))
    if result['no_reference']:
        result['offsets'] = {name: 0.0 for name in NUCLEI}
    if set(result['offsets']) != set(NUCLEI) or set(expected) != {'deviant', 'suspicious'} or \
            any(len(result[k]) != n for k, n in expected.items()):
        raise ValueError('not a PANAV report: %r' % text[:200])
    return result


def run_panav(java: str, text: str, cache: Path) -> tuple[str, str]:
    """ (status, PANAV's output) for one loop, from the cache if it ran before. """

    key = hashlib.sha256(_jar_hash().encode() + text.encode()).hexdigest()
    cached = cache / key[:2] / (key + '.txt')
    if cached.is_file():
        return 'ok', cached.read_text()
    with tempfile.NamedTemporaryFile('w', suffix='.str') as handle:
        handle.write(text)
        handle.flush()
        try:
            result = subprocess.run([java, '-cp', str(JAR), 'CLI', '-f', 'star', '-i', handle.name],
                                    capture_output=True, text=True, timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            return 'timeout', ''
    try:
        parse_output(result.stdout)
    except ValueError:
        last = (result.stderr.strip().splitlines() or result.stdout.strip().splitlines() or ['no output'])[-1]
        return 'failed: %s' % last[:200], result.stdout
    cached.parent.mkdir(parents=True, exist_ok=True)
    temporary = cached.with_suffix('.tmp%d' % id(text))
    temporary.write_text(result.stdout)
    temporary.replace(cached)
    return 'ok', result.stdout


_JAR_HASH = None


def _jar_hash() -> str:
    global _JAR_HASH
    if _JAR_HASH is None:
        _JAR_HASH = hashlib.sha256(JAR.read_bytes()).hexdigest()
    return _JAR_HASH


def _java_works(java: str) -> bool:
    try:
        return subprocess.run([java, '-version'], capture_output=True, timeout=60).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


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


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    con = context.con
    info = context.info.setdefault('referencing', {'citation': CITATION})
    java = getattr(context.settings, 'java', 'java')
    has_shifts = con.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'bmrb_shifts'").fetchall()[0][0]
    if not has_shifts or not _java_works(java):
        info['skipped'] = 'no bmrb_shifts table' if not has_shifts else 'no Java (REBOXITORY_JAVA: %s)' % java
        logger.info('referencing: skipped (%s)', info['skipped'])
        _create(con, [])
        return
    cache = Path(context.settings.work_dir) / 'panav'
    jobs = _jobs(con)

    def one(job):
        key, rows = job
        return key, rows, run_panav(java, loop_text(rows), cache)

    out = []
    with ThreadPoolExecutor(max_workers=max(1, context.settings.workers)) as pool:
        for (entry_id, list_id, assembly, entity_id), rows, (status, text) in pool.map(one, jobs):
            counts = {atom: sum(1 for r in rows if r[6] == atom) for atom in NUCLEI.values()}
            row = dict(entry_id=entry_id, assigned_chem_shift_list_id=list_id, entity_assembly_id=assembly,
                       entity_id=entity_id, status=status, flagged=False)
            row.update({'n_%s' % atom.lower(): n for atom, n in counts.items()})
            if status == 'ok':
                parsed = parse_output(text)
                row.update(no_reference=parsed['no_reference'], n_deviant=len(parsed['deviant']),
                           n_suspicious=len(parsed['suspicious']), deviant=parsed['deviant'],
                           suspicious=parsed['suspicious'])
                for name, atom in NUCLEI.items():
                    offset = parsed['offsets'][name] if counts[atom] else None
                    row['offset_%s' % atom.lower()] = offset
                    if offset is not None and abs(offset) >= FLAG_PPM[atom] and counts[atom] >= MIN_SHIFTS:
                        row['flagged'] = True
            out.append(row)
    _create(con, out)
    statuses = {}
    for row in out:
        statuses[row['status'].split(':')[0]] = statuses.get(row['status'].split(':')[0], 0) + 1
    info.update(runs=len(out), flagged=sum(r['flagged'] for r in out), statuses=statuses, flag_ppm=FLAG_PPM,
                min_shifts=MIN_SHIFTS)
    logger.info('referencing: %d runs, %d flagged, %s', len(out), info['flagged'], statuses)


STEP = ReleaseStep(name='referencing', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
