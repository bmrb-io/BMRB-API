""" stages/rci.py: RCI on ubiquitin's backbone shifts (BMRB 6457, list 1; tests/data/rci), against
the values the Python 2 original gives for the same input; residues RCI doesn't know left out, a
failing list reported, and no tables' rows without the program.

The program is not in this repository (it has no licence): the tests that run it look for the
port in REBOXITORY_TEST_RCI_DIR, else in rci-python3/rci3 beside this repository, and are skipped
without it. """

import csv
import os
from pathlib import Path

import duckdb
import gemmi
import pytest

from reboxitory.config import Settings
from reboxitory.stages import ReleaseContext, rci

DATA = Path(__file__).parent / 'data'
RCI_DIR = Path(os.environ.get('REBOXITORY_TEST_RCI_DIR') or Path(__file__).resolve().parents[3] / 'rci-python3' / 'rci3')
HAVE_RCI = all((RCI_DIR / name).is_file() for name in (rci.SCRIPT,) + rci.SUPPORT)
needs_rci = pytest.mark.skipif(not HAVE_RCI, reason='no RCI port in %s' % RCI_DIR)

# What the Python 2 original (rci_v_1n_10_6_12_A.py) writes for this input, residues 1, 10, 40, 76
EXPECTED = {
    1: {'rci': 0.0193192735537, 's2': 0.882350147617, 'nmr_rmsd': 0.317608857223, 'md_rmsd': 0.570884533511},
    10: {'rci': 0.0686417481922, 's2': 0.681906453026, 'nmr_rmsd': 1.12847034028, 'md_rmsd': 2.02836365908},
    40: {'rci': 0.0411707032086, 's2': 0.781047165127, 'nmr_rmsd': 0.676846360749, 'md_rmsd': 1.21659427981},
    76: {'rci': 0.533333333333, 's2': 0.0617421670182, 'nmr_rmsd': 8.768, 'md_rmsd': 15.76},
}


def _ubiquitin() -> list[str]:
    structure = gemmi.read_structure(str(DATA / '1UBQ.cif.gz'))
    structure.setup_entities()
    return list(structure.entities[0].full_sequence)


def _shifts() -> list:
    with open(DATA / 'rci' / 'ubiquitin_6457.csv') as handle:
        return [(int(i), comp, atom, float(value)) for i, comp, atom, value in csv.reader(handle)]


def _database():
    """ bmrb_shifts and bmrb_sequences with: 6457 list 1 (ubiquitin); 9001 list 1, the same with its
    Met1 as MSE (left out); 9002 list 1, a single shift (RCI fails). """

    con = duckdb.connect()
    con.execute('CREATE TABLE bmrb_shifts (entry_id VARCHAR, assigned_chem_shift_list_id INTEGER, '
                'entity_assembly_id INTEGER, entity_id VARCHAR, comp_index_id INTEGER, comp_id VARCHAR, '
                'atom_id VARCHAR, value DOUBLE)')
    con.execute('CREATE TABLE bmrb_sequences (entry_id VARCHAR, entity_id VARCHAR, comp_index_id INTEGER, '
                'comp_id VARCHAR)')
    sequence = _ubiquitin()
    shifts = _shifts()
    for entry_id in ('6457', '9001'):
        mse = entry_id == '9001'
        con.executemany('INSERT INTO bmrb_sequences VALUES (?, ?, ?, ?)',
                        [(entry_id, '1', i, 'MSE' if mse and i == 1 else comp) for i, comp in enumerate(sequence, 1)])
        con.executemany('INSERT INTO bmrb_shifts VALUES (?, 1, 1, ?, ?, ?, ?, ?)',
                        [(entry_id, '1', i, 'MSE' if mse and i == 1 else comp, atom, value)
                         for i, comp, atom, value in shifts])
    con.executemany('INSERT INTO bmrb_sequences VALUES (?, ?, ?, ?)',
                    [('9002', '1', i, comp) for i, comp in enumerate(sequence[:5], 1)])
    con.execute("INSERT INTO bmrb_shifts VALUES ('9002', 1, 1, '1', 3, 'ILE', 'CA', 59.8)")
    return con


def _rows(con, sql: str) -> list[dict]:
    cursor = con.execute(sql)
    names = [d[0] for d in cursor.description]
    return [dict(zip(names, row)) for row in cursor.fetchall()]


def test_input_text_and_output():
    text = rci.input_text([(1, 'MET'), (2, 'GLN')], [(2, 'GLN', 'N', 123.0), (1, 'MET', 'CA', 54.45)])
    lines = text.splitlines()
    assert lines[:5] == ['loop_', '_Residue_seq_code', '_Residue_label', '', ' 1 MET 2 GLN ']
    assert ' 1 1 MET CA C 54.45 . .' in lines and ' 2 2 GLN N N 123.0 . .' in lines
    assert rci.parse_output('1 0.25 M\n2 0.5 Q\n\nnot a row\n') == {1: 0.25, 2: 0.5}


@needs_rci
def test_ubiquitin_as_the_original(tmp_path):
    con = _database()
    context = ReleaseContext(con=con, settings=Settings(rci_dir=str(RCI_DIR), workers=3), results={}, bmrb=None,
                             building=tmp_path)
    rci.run(context)
    lists = {r['entry_id']: r for r in _rows(con, 'SELECT * FROM rci_lists')}
    residues = {(r['entry_id'], r['comp_index_id']): r for r in _rows(con, 'SELECT * FROM rci_residues')}

    assert lists['6457']['status'] == 'ok' and lists['6457']['n_results'] == 76
    assert (lists['6457']['n_residues'], lists['6457']['n_shifts'], lists['6457']['left_out']) == (76, 445, [])
    for number, expected in EXPECTED.items():
        row = residues[('6457', number)]
        for column, value in expected.items():
            # The original prints 12 significant digits
            assert row[column] == pytest.approx(value, rel=1e-9, abs=1e-11), (number, column)
    assert residues[('6457', 1)]['comp_id'] == 'MET'

    # MSE is not one of RCI's residues: left out, the rest computed without it
    assert lists['9001']['status'] == 'ok' and lists['9001']['left_out'] == ['MSE']
    assert lists['9001']['n_residues'] == 75 and ('9001', 1) not in residues and ('9001', 2) in residues
    # One shift: RCI fails, and says so
    assert lists['9002']['status'].startswith('failed') and lists['9002']['n_results'] == 0
    assert context.info['rci']['statuses'] == {'ok': 2, 'failed': 1}


def test_without_the_program(tmp_path):
    con = _database()
    context = ReleaseContext(con=con, settings=Settings(rci_dir=''), results={}, bmrb=None, building=tmp_path)
    rci.run(context)
    assert con.execute('SELECT count(*) FROM rci_residues').fetchone() == (0,)
    assert con.execute('SELECT count(*) FROM rci_lists').fetchone() == (0,)
    assert 'no RCI program' in context.info['rci']['skipped']
