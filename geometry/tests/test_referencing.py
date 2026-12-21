""" stages/referencing.py: PANAV's reference offsets per shift list and chain, from ubiquitin's
backbone shifts (6457 list 1, tests/data/rci), the same with every C' moved by +3 ppm as a second
chain, and a list of one shift. Needs Java (the jar is in reboxitory/data). """

import csv
import shutil
from pathlib import Path

import duckdb
import pytest

from reboxitory.config import Settings
from reboxitory.stages import ReleaseContext, referencing

DATA = Path(__file__).parent / 'data'
REPORT = """Reference offsets:
CO: -0.35ppm
CA: -0.21ppm
CB: 0.16ppm
N: 1.09ppm
Number of of Deviant Assignments: 1 
12 THR CA: 52.10
Num of Suspicious Assignments after ref-calibration when necessary: 2 
20 SER N: 104.49
64 GLU CB: 26.06
"""
NO_REFERENCE = """No reference offsets required
Number of of Deviant Assignments: 0 
Num of Suspicious Assignments after ref-calibration when necessary: 0 
"""

needs_java = pytest.mark.skipif(shutil.which('java') is None, reason='Java is not available')


def test_parse_output():
    parsed = referencing.parse_output(REPORT)
    assert parsed['offsets'] == {'CO': -0.35, 'CA': -0.21, 'CB': 0.16, 'N': 1.09} and not parsed['no_reference']
    assert parsed['deviant'] == ['12:THR:CA:52.10'] and parsed['suspicious'] == ['20:SER:N:104.49', '64:GLU:CB:26.06']
    parsed = referencing.parse_output(NO_REFERENCE)
    assert parsed['no_reference'] and parsed['offsets'] == {'CO': 0.0, 'CA': 0.0, 'CB': 0.0, 'N': 0.0}
    for text in ('', 'Exception in thread "main"', REPORT.replace('N: 1.09ppm\n', '')):
        with pytest.raises(ValueError):
            referencing.parse_output(text)


def test_loop_text():
    text = referencing.loop_text([(1, 1, '1', 2, 2, 'GLN', 'H', 'H', 1, 8.9, None, 1, 1)])
    assert '    _Atom_chem_shift.Assigned_chem_shift_list_ID' in text
    assert '  1 1 1 2 2 GLN H H 1 8.9 . 1 1' in text.splitlines()


def _database():
    with open(DATA / 'rci' / 'ubiquitin_6457.csv') as handle:
        shifts = [(int(i), comp, atom, float(value)) for i, comp, atom, value in csv.reader(handle)]
    con = duckdb.connect()
    con.execute('CREATE TABLE bmrb_shifts (entry_id VARCHAR, assigned_chem_shift_list_id INTEGER, shift_id INTEGER, '
                'entity_assembly_id INTEGER, entity_id VARCHAR, comp_index_id INTEGER, comp_id VARCHAR, '
                'atom_id VARCHAR, atom_type VARCHAR, isotope INTEGER, value DOUBLE, value_error DOUBLE, '
                'ambiguity_code INTEGER)')
    rows = []
    for assembly, moved in ((1, 0.0), (2, 3.0)):
        for n, (i, comp, atom, value) in enumerate(shifts, 1):
            rows.append(('6457', 1, n + 1000 * assembly, assembly, '1', i, comp, atom, atom[0],
                         {'H': 1, 'C': 13, 'N': 15}[atom[0]], value + (moved if atom == 'C' else 0.0), None, 1))
    rows.append(('9002', 1, 1, 1, '1', 3, 'ILE', 'CA', 'C', 13, 59.8, None, 1))
    con.executemany('INSERT INTO bmrb_shifts VALUES (%s)' % ', '.join(['?'] * 13), rows)
    return con


@needs_java
def test_offsets_per_chain(tmp_path):
    con = _database()
    settings = Settings(data_dir=tmp_path, workers=2)
    context = ReleaseContext(con=con, settings=settings, results={}, bmrb=None, building=tmp_path)
    referencing.run(context)
    cursor = con.execute('SELECT * FROM bmrb_shift_referencing')
    names = [d[0] for d in cursor.description]
    rows = {(r['entry_id'], r['entity_assembly_id']): r for r in (dict(zip(names, x)) for x in cursor.fetchall())}
    assert names == [c[0] for c in referencing.TABLES['bmrb_shift_referencing']['columns']]
    plain, moved, single = rows[('6457', 1)], rows[('6457', 2)], rows[('9002', 1)]
    assert plain['status'] == moved['status'] == 'ok'
    assert (plain['n_c'], plain['n_ca'], plain['n_cb'], plain['n_n']) == (moved['n_c'], moved['n_ca'], moved['n_cb'],
                                                                         moved['n_n'])
    assert plain['n_ca'] > 70
    # Ubiquitin as deposited: 13C offsets of a few tenths, 15N about 1 ppm (PANAV's 15N scatter more), not
    #  flagged; moving C' by +3 ppm gives an offset of about -3 there only
    assert all(abs(plain['offset_%s' % a]) < 0.5 for a in ('c', 'ca', 'cb')) and abs(plain['offset_n']) < 1.5
    assert not plain['flagged']
    assert moved['offset_c'] - plain['offset_c'] == pytest.approx(-3.0, abs=0.3) and moved['flagged']
    assert moved['offset_ca'] == pytest.approx(plain['offset_ca'], abs=0.3)
    # One CA shift: no offsets for the atoms it lacks
    assert single['n_ca'] == 1 and single['offset_c'] is None and single['offset_n'] is None
    assert not single['flagged']
    assert context.info['referencing']['runs'] == 3 and context.info['referencing']['flagged'] == 1
    # A second build reads PANAV's output from the cache
    cached = list((tmp_path / 'work' / 'panav').rglob('*.txt'))
    assert len(cached) == 3
    con.execute('DROP TABLE bmrb_shift_referencing')
    referencing.run(ReleaseContext(con=con, settings=Settings(data_dir=tmp_path, java='/nonexistent/java'),
                                   results={}, bmrb=None, building=tmp_path))
    assert con.execute('SELECT count(*) FROM bmrb_shift_referencing').fetchone()[0] == 0


def test_without_java(tmp_path):
    con = _database()
    context = ReleaseContext(con=con, settings=Settings(data_dir=tmp_path, java='/nonexistent/java'), results={},
                             bmrb=None, building=tmp_path)
    referencing.run(context)
    assert 'no Java' in context.info['referencing']['skipped']
    assert con.execute('SELECT count(*) FROM bmrb_shift_referencing').fetchone()[0] == 0
