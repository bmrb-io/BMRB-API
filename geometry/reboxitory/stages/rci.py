""" The Random Coil Index (Berjanskii & Wishart 2005) of every BMRB protein shift list: protein
flexibility predicted from backbone chemical shifts, per residue, as RCI and the model-free S², NMR
ensemble RMSD and MD RMSD RCI predicts. Another estimate of flexibility beside the spread of the
deposited models (bond_order, ensemble_residues). TODO.md: G.

RCI is the Wishart lab's program, rci_v_1n_10_6_12_A.py, ported to Python 3 (its outputs checked
against the Python 2 original; the port's PORT.md). It has no licence text, so it is not in this
repository: Settings.rci_dir points at a directory holding the port (the script, stats.py,
pstat.py and Total_average_coeff_all), mounted read-only. Without it the tables are empty and
release.json says why.

Input (no NMR-STAR 2.1 files, the user's decision): from bmrb_shifts and bmrb_sequences, one run
per shift list and chain (entity_assembly_id), in the minimal format RCI's own -sh option writes
(a residue loop and an assignment loop). RCI knows only the 20 standard residues: any other
residue (caps such as ACE or NH2, modified or D residues) is left out of the input, sequence and
shifts, so it gets no row and its neighbours are computed without it. RCI's own settings are left
as they are (its defaults, Schwarzinger et al. 2001 random-coil shifts among them).
"""

import logging
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pyarrow as pa

from reboxitory.columns import D, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

SCRIPT = 'rci_v_1n_10_6_12_A.py'
SUPPORT = ('Total_average_coeff_all', 'stats.py', 'pstat.py')
# Seconds one run may take (most take well under one)
TIMEOUT = 300

STANDARD = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE',
            'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')
# The atoms RCI reads, and their element for its input
ATOMS = {'CA': 'C', 'CB': 'C', 'C': 'C', 'N': 'N', 'H': 'H', 'HA': 'H', 'HA2': 'H', 'HA3': 'H'}
# Output file suffix -> column
OUTPUTS = {'.RCI.txt': 'rci', '.S2.txt': 's2', '.NMR_RMSD.txt': 'nmr_rmsd', '.MD_RMSD.txt': 'md_rmsd'}

CITATION = ('Berjanskii MV, Wishart DS (2005) A simple method to predict protein flexibility using secondary '
            'chemical shifts. J Am Chem Soc 127:14970-14971. doi:10.1021/ja054842f')

_KEY = [
    ('entry_id', S, 'BMRB entry ID.'),
    ('assigned_chem_shift_list_id', I, 'The shift list (bmrb_shift_lists).'),
    ('entity_assembly_id', I, 'Which copy of the entity (bmrb_shifts.entity_assembly_id): one run per copy.'),
    ('entity_id', S, 'BMRB entity ID.'),
]

TABLES = {
    'rci_residues': {
        'description': 'One row per residue of a BMRB protein shift list (per copy of the entity) that RCI gave '
                       'values for: the Random Coil Index (%s), predicted from the backbone shifts (CA, CB, C, N, '
                       'H, HA) of the list, and what RCI predicts from it: the model-free order parameter S², and '
                       'the per-residue RMSD of NMR and MD ensembles. A shift-based estimate of flexibility, to '
                       'compare with the spread of deposited models (bond_order, ensemble_residues) through '
                       'bmrb_residue_map. Computed by the Wishart lab\'s program (ported to Python 3) with its own '
                       'settings; residues other than the 20 standard ones are left out of its input. Status per '
                       'list: rci_lists.' % CITATION,
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id',
        'columns': _KEY + [
            ('comp_index_id', I, 'BMRB residue number (bmrb_residue_map.comp_index_id).'),
            ('comp_id', S, 'Residue code.'),
            ('rci', D, 'Random Coil Index (larger: more flexible).'),
            ('s2', D, 'Model-free order parameter S² predicted from the RCI (RCI-S²).'),
            ('nmr_rmsd', D, 'RMSD of an NMR ensemble predicted from the RCI, Å (RCI\'s NMR_RMSD output).'),
            ('md_rmsd', D, 'RMSD of an MD ensemble predicted from the RCI, Å (RCI\'s MD_RMSD output).'),
        ],
    },
    'rci_lists': {
        'description': 'One row per BMRB protein shift list and copy of the entity that has backbone shifts: '
                       'whether RCI ran on it (rci_residues has its results). Shifts without an '
                       'Entity_assembly_ID are not given to RCI, so a list with only such shifts has no row.',
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id',
        'columns': _KEY + [
            ('status', S, '"ok", or why there are no results ("failed: ..." with RCI\'s last error line, '
                          '"no output", "timeout", "no standard residues").'),
            ('n_residues', I, 'Residues of the entity given to RCI (standard ones).'),
            ('n_shifts', I, 'Shifts given to RCI.'),
            ('n_results', I, 'Residues RCI gave values for.'),
            ('left_out', LS, 'Residue codes left out of the input (not one of the 20 standard residues).'),
        ],
    },
}

PARAMETERS = {'program': SCRIPT, 'atoms': sorted(ATOMS), 'residues': 'the 20 standard ones; others left out'}


def _schema(name: str) -> pa.Schema:
    return pa.schema([pa.field(c, k) for c, k, _ in TABLES[name]['columns']])


def _create(con, name: str, rows: list) -> None:
    con.register('%s_arrow' % name, pa.Table.from_pylist(rows, schema=_schema(name)))
    con.execute('CREATE TABLE %s AS SELECT * FROM %s_arrow ORDER BY %s' % (name, name, TABLES[name]['order']))
    con.unregister('%s_arrow' % name)


def input_text(sequence: list, shifts: list) -> str:
    """ RCI's input: sequence [(comp_index_id, comp_id)], shifts [(comp_index_id, comp_id, atom_id,
    value)], in the format RCI's -sh option writes (write_bmrb). """

    lines = ['loop_', '_Residue_seq_code', '_Residue_label', '']
    for start in range(0, len(sequence), 5):
        lines.append(' ' + ''.join('%d %s ' % (n, c) for n, c in sequence[start:start + 5]))
    lines += ['', ' stop_', '  loop_', '      _Atom_shift_assign_ID', '      _Residue_seq_code',
              '      _Residue_label', '      _Atom_name', '      _Atom_type', '      _Chem_shift_value',
              '      _Chem_shift_value_error', '      _Chem_shift_ambiguity_code', '']
    for i, (seq, comp, atom, value) in enumerate(sorted(shifts, key=lambda r: (r[0], r[2])), 1):
        lines.append(' %d %d %s %s %s %r . .' % (i, seq, comp, atom, ATOMS[atom], value))
    lines += ['', '   stop_', '', 'save_', '']
    return '\n'.join(lines)


def parse_output(text: str) -> dict:
    """ {residue number: value} from one of RCI's output files (number, value, one-letter code). """

    values = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 2:
            try:
                values[int(float(parts[0]))] = float(parts[1])
            except ValueError:
                continue
    return values


def run_rci(rci_dir: Path, sequence: list, shifts: list) -> tuple:
    """ Runs RCI on one list's chain. Returns (status, {comp_index_id: {column: value}}). """

    work = Path(tempfile.mkdtemp(prefix='rci_'))
    try:
        for name in (SCRIPT,) + SUPPORT:
            shutil.copy(rci_dir / name, work / name)
        (work / 'shifts').write_text(input_text(sequence, shifts))
        try:
            result = subprocess.run([sys.executable, SCRIPT, '-b', 'shifts'], cwd=work, capture_output=True,
                                    text=True, timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            return 'timeout', {}
        values = {}
        for suffix, column in OUTPUTS.items():
            found = list(work.glob('*' + suffix))
            if found:
                for number, value in parse_output(found[0].read_text()).items():
                    values.setdefault(number, {})[column] = value
        if values:
            return 'ok', values
        if result.returncode != 0:
            last = (result.stderr.strip().splitlines() or ['exit %d' % result.returncode])[-1]
            return 'failed: %s' % last[:200], {}
        return 'no output', {}
    finally:
        shutil.rmtree(work, ignore_errors=True)


def _jobs(con) -> list:
    """ One job per (entry, list, entity_assembly_id): its key, sequence, shifts and left-out codes. """

    atoms = ', '.join("'%s'" % a for a in ATOMS)
    shifts = con.execute("""
SELECT entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id, comp_index_id, comp_id, atom_id, value
  FROM bmrb_shifts
 WHERE atom_id IN (%s) AND entity_assembly_id IS NOT NULL AND comp_id IS NOT NULL
 ORDER BY entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom_id""" % atoms).fetchall()
    groups = {}
    for entry_id, list_id, assembly, entity_id, index, comp, atom, value in shifts:
        groups.setdefault((entry_id, list_id, assembly, entity_id), []).append((index, comp, atom, value))
    sequences = {}
    for entry_id, entity_id, index, comp in con.execute(
            'SELECT entry_id, entity_id, comp_index_id, comp_id FROM bmrb_sequences '
            'ORDER BY entry_id, entity_id, comp_index_id').fetchall():
        sequences.setdefault((entry_id, entity_id), []).append((index, comp))
    jobs = []
    for key, rows in groups.items():
        sequence = sequences.get((key[0], key[3]), [])
        if not sequence:
            # No deposited sequence: the residues of the shifts themselves
            sequence = sorted({(index, comp) for index, comp, _, _ in rows})
        standard = {index for index, comp in sequence if comp in STANDARD}
        left_out = sorted({comp for _, comp in sequence if comp not in STANDARD})
        kept = [r for r in rows if r[0] in standard and r[1] in STANDARD]
        jobs.append((key, [(i, c) for i, c in sequence if i in standard], kept, left_out))
    return jobs


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    con = context.con
    info = context.info.setdefault('rci', {'citation': CITATION})
    rci_dir = Path(context.settings.rci_dir) if getattr(context.settings, 'rci_dir', '') else None
    missing = [name for name in (SCRIPT,) + SUPPORT if rci_dir is None or not (rci_dir / name).is_file()]
    has_shifts = con.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'bmrb_shifts'").fetchall()[0][0]
    if missing or not has_shifts:
        info['skipped'] = ('no RCI program (REBOXITORY_RCI_DIR: %s)' % (rci_dir or 'not set')) if missing \
            else 'no bmrb_shifts table'
        logger.info('rci: skipped (%s)', info['skipped'])
        _create(con, 'rci_residues', [])
        _create(con, 'rci_lists', [])
        return

    jobs = _jobs(con)
    residues, lists = [], []

    def one(job):
        key, sequence, shifts, left_out = job
        status, values = run_rci(rci_dir, sequence, shifts) if shifts else ('no standard residues', {})
        return job, status, values

    with ThreadPoolExecutor(max_workers=max(1, context.settings.workers)) as pool:
        for (key, sequence, shifts, left_out), status, values in pool.map(one, jobs):
            entry_id, list_id, assembly, entity_id = key
            comps = dict(sequence)
            for number in sorted(values):
                if number in comps:
                    residues.append(dict(entry_id=entry_id, assigned_chem_shift_list_id=list_id,
                                         entity_assembly_id=assembly, entity_id=entity_id, comp_index_id=number,
                                         comp_id=comps[number], **{c: values[number].get(c) for c in OUTPUTS.values()}))
            lists.append(dict(entry_id=entry_id, assigned_chem_shift_list_id=list_id, entity_assembly_id=assembly,
                              entity_id=entity_id, status=status, n_residues=len(sequence), n_shifts=len(shifts),
                              n_results=sum(1 for n in values if n in comps), left_out=left_out))
    _create(con, 'rci_residues', residues)
    _create(con, 'rci_lists', lists)
    statuses = {}
    for row in lists:
        statuses[row['status'].split(':')[0]] = statuses.get(row['status'].split(':')[0], 0) + 1
    info.update(lists=len(lists), residues=len(residues), statuses=statuses)
    logger.info('rci: %d lists, %d residues, %s', len(lists), len(residues), statuses)


STEP = ReleaseStep(name='rci', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
