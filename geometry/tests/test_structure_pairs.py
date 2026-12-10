""" stages/structure_pairs.py: NMR ubiquitin (1D3Z) against the crystal structure (1UBQ), in a
release built from the test entries with the RCSB cluster excerpts (tests/conftest.py); the
partner cap and shared BMRB entries on a copy of that release with made-up partners. """

import shutil
from pathlib import Path

import duckdb
import pytest

from reboxitory.config import Settings
from reboxitory.ingest import build_release, process_entries
from reboxitory.stages import ReleaseContext, structure_pairs

DATA = Path(__file__).parent / 'data'
ENTRIES = {'1D3Z': DATA / 'g-ensembles' / '1D3Z.cif.gz', '1UBQ': DATA / '1UBQ.cif.gz', '1L2Y': DATA / '1L2Y.cif.gz',
           '4HHB': DATA / '4HHB.cif.gz'}


@pytest.fixture(scope='module')
def release(tmp_path_factory):
    root = tmp_path_factory.mktemp('pairs')
    archive = root / 'archive' / 'pub' / 'pdb' / 'data' / 'structures' / 'divided' / 'mmCIF'
    for pdb_id, source in ENTRIES.items():
        target = archive / pdb_id[1:3].lower() / ('%s.cif.gz' % pdb_id.lower())
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source, target)
    settings = Settings(data_dir=root / 'data', archive=root / 'archive')
    results = process_entries(settings, list(ENTRIES), use_dssp=False, use_reduce=False)
    path = build_release(settings, results, [], {}, use_dssp=False, use_reduce=False)
    return path / 'reboxitory.duckdb'


def _rows(con, sql: str = 'SELECT * FROM structure_pairs') -> list[dict]:
    cursor = con.execute(sql)
    names = [d[0] for d in cursor.description]
    return [dict(zip(names, row)) for row in cursor.fetchall()]


def test_nmr_against_crystal(release):
    con = duckdb.connect(str(release), read_only=True)
    rows = _rows(con)
    con.close()
    # Ubiquitin is the only protein with both: 1L2Y has no crystal structure, 4HHB no NMR one
    assert len(rows) == 1
    row = rows[0]
    assert (row['pdb_id_a'], row['label_asym_id_a'], row['pdb_id_b'], row['label_asym_id_b']) == ('1D3Z', 'A', '1UBQ', 'A')
    assert row['method_a'] == 'SOLUTION NMR' and row['method_b'] == 'X-RAY DIFFRACTION'
    assert row['resolution_b'] == pytest.approx(1.8)
    assert (row['identity_level'], row['partner_rank'], row['n_partners_method']) == (95, 1, 1)
    assert row['shared_bmrb_entries'] == []
    assert (row['n_models_a'], row['n_aligned'], row['n_identical'], row['n_core']) == (10, 76, 76, 71)
    # The NMR ensemble is close to the crystal structure in its core; its disordered C-terminal tail
    #  (73-76) adds to the RMSD over every residue
    assert row['rmsd_ca_core'] < 0.8 and row['rmsd_bb_core'] < 0.9
    assert row['rmsd_ca'] > row['rmsd_ca_core'] and row['rmsd_ca_mean'] > row['rmsd_ca_core_mean']
    assert row['rmsd_bb'] > 0


def test_cap_and_shared_bmrb(release, tmp_path, monkeypatch):
    """ Three made-up crystal structures of ubiquitin (copies of 1UBQ at other resolutions) and a
    made-up EM one: with two partners per method, the worst X-ray one is left out unless it shares a
    BMRB entry with 1D3Z. """

    copy = tmp_path / 'copy.duckdb'
    shutil.copy(release, copy)
    con = duckdb.connect(str(copy))
    for pdb_id, method, resolution in (('9XA1', 'X-RAY DIFFRACTION', 1.2), ('9XA2', 'X-RAY DIFFRACTION', 2.5),
                                       ('9XA3', 'X-RAY DIFFRACTION', 3.0), ('9EM1', 'ELECTRON MICROSCOPY', 3.5)):
        for table in ('chains', 'entities', 'backbone'):
            con.execute("INSERT INTO %s SELECT * REPLACE ('%s' AS pdb_id) FROM %s WHERE pdb_id = '1UBQ'"
                        % (table, pdb_id, table))
        con.execute("INSERT INTO entries SELECT * REPLACE ('%s' AS pdb_id, '%s' AS method, %s AS resolution) "
                    "FROM entries WHERE pdb_id = '1UBQ'" % (pdb_id, method, resolution))
        con.execute("INSERT INTO entity_clusters SELECT * REPLACE ('%s' AS pdb_id) FROM entity_clusters "
                    "WHERE pdb_id = '1UBQ'" % pdb_id)
    con.execute("DELETE FROM bmrb_links")
    con.execute("INSERT INTO bmrb_links (entry_id, pdb_id, match_type) VALUES ('6457', '1D3Z', 'exact'), "
                "('6457', '9XA3', 'author'), ('17769', '9XA1', 'exact')")
    con.execute('DROP TABLE structure_pairs')
    monkeypatch.setattr(structure_pairs, 'MAX_PARTNERS', 2)
    context = ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=tmp_path)
    structure_pairs.run(context)
    rows = {r['pdb_id_b']: r for r in _rows(con)}
    con.close()

    assert set(rows) == {'9XA1', '1UBQ', '9XA3', '9EM1'}  # not 9XA2: third of four X-ray partners
    assert [rows[p]['partner_rank'] for p in ('9XA1', '1UBQ', '9XA3', '9EM1')] == [1, 2, 4, 1]
    assert rows['9XA3']['shared_bmrb_entries'] == ['6457'] and rows['9XA1']['shared_bmrb_entries'] == []
    assert rows['1UBQ']['n_partners_method'] == 4 and rows['9EM1']['n_partners_method'] == 1
    # Identical coordinates, identical RMSDs
    assert rows['9XA1']['rmsd_ca'] == pytest.approx(rows['1UBQ']['rmsd_ca'])
    assert context.info['structure_pairs']['pairs'] == 4


def test_skipped_without_clusters(tmp_path):
    con = duckdb.connect()
    con.execute('CREATE TABLE entity_clusters (identity INTEGER, cluster_id INTEGER, pdb_id VARCHAR, entity_id VARCHAR)')
    context = ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=tmp_path)
    structure_pairs.run(context)
    assert con.execute('SELECT count(*) FROM structure_pairs').fetchall() == [(0,)]
    assert 'entity_clusters' in context.info['structure_pairs']['skipped']
