""" stages/referencing.py: PANAV's reference offsets per shift list and chain, from ubiquitin's
backbone shifts (6457 list 1, tests/data/rci), the same with every C' moved by +3 ppm as a second
chain, and a list of one shift. PANAV is panav_rs, its Rust port. """

import csv
from pathlib import Path

import duckdb
import panav_rs
import pytest

from reboxitory.config import Settings
from reboxitory.stages import ReleaseContext, referencing

DATA = Path(__file__).parent / 'data'


def test_run_panav():
    rows = [(n, 1, '1', i, i, comp, atom, atom[0], 13, value, None, 1, 1)
            for n, (i, comp, atom, value) in enumerate([(1, 'MET', 'CA', 55.4), (2, 'GLN', 'CA', 55.1)], 1)]
    result = referencing.run_panav(rows)
    assert result['status'] == 'ok' and result['no_reference'] and result['offsets'] == dict.fromkeys(
        ('CO', 'CA', 'CB', 'N'))
    assert referencing.run_panav([])['status'].startswith('failed: ')
    assert referencing.shift_value(8.9) == '8.9' and referencing.shift_value(None) == '.'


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
    # One CA shift: too few for any offset
    assert single['n_ca'] == 1 and single['no_reference'] and not single['flagged']
    assert all(single['offset_%s' % a] is None for a in ('c', 'ca', 'cb', 'n'))
    assert context.info['referencing']['runs'] == 3 and context.info['referencing']['flagged'] == 1
    assert (plain['offset_c'], plain['offset_ca'], plain['offset_cb'], plain['offset_n']) == (-0.34, -0.18, 0.13, 1.05)
    assert moved['offset_c'] == -3.34
    assert plain['deviant'] == [] and plain['suspicious'] == ['20:SER:N:104.45', '64:GLU:CB:26.03']


def test_against_the_java():
    """ What the Java PANAV gave for ubiquitin's list (its jar, run by this stage before panav_rs), bugs and all. """
    with open(DATA / 'rci' / 'ubiquitin_6457.csv') as handle:
        found = panav_rs.check_shifts([(i, comp, atom, float(value)) for i, comp, atom, value in csv.reader(handle)],
                                      jar=True)
    assert found.offsets == {'CO': -0.35, 'CA': -0.21, 'CB': 0.16, 'N': 1.09}


def test_sequence(tmp_path):
    """ The residue before comes from bmrb_sequences, for the entity of the shifts: with every other residue's shifts
    gone, the 15N offset is the one PANAV finds given the sequence. """
    con = _database()
    con.execute('CREATE TABLE bmrb_sequences AS SELECT DISTINCT entry_id, entity_id, comp_index_id, comp_id '
                "FROM bmrb_shifts WHERE entry_id = '6457'")
    con.execute("DELETE FROM bmrb_shifts WHERE comp_index_id % 2 = 0 OR entry_id != '6457'")
    sequence = referencing._sequences(con)[('6457', '1')]
    assert sequence[:2] == [(1, 'MET'), (2, 'GLN')]
    (_, rows), _ = referencing._jobs(con)
    expected = referencing.run_panav(rows, sequence)['offsets']['N']
    assert expected != referencing.run_panav(rows)['offsets']['N']
    referencing.run(ReleaseContext(con=con, settings=Settings(data_dir=tmp_path, workers=1), results={}, bmrb=None,
                                   building=tmp_path))
    assert {n for n, in con.execute('SELECT offset_n FROM bmrb_shift_referencing').fetchall()} == {expected}


def test_without_shifts(tmp_path):
    con = duckdb.connect()
    context = ReleaseContext(con=con, settings=Settings(data_dir=tmp_path), results={}, bmrb=None, building=tmp_path)
    referencing.run(context)
    assert context.info['referencing']['skipped'] == 'no bmrb_shifts table'
    assert con.execute('SELECT count(*) FROM bmrb_shift_referencing').fetchone()[0] == 0
