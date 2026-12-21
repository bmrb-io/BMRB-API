""" stages/structure_pairs.py: NMR ubiquitin (1D3Z) against the crystal structure (1UBQ), in a
release built from the test entries with the RCSB cluster excerpts (tests/conftest.py); the
partner cap, shared BMRB entries, the chain rule and NMR-NMR pairs on copies of that release with
made-up partners. """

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
    assert not row['nmr_b'] and row['n_models_b'] == 1
    assert row['shared_bmrb_entries'] == []
    assert (row['n_models_a'], row['n_aligned'], row['n_identical'], row['n_core']) == (10, 76, 76, 71)
    # The NMR ensemble is close to the crystal structure in its core; its disordered C-terminal tail
    #  (73-76) adds to the RMSD over every residue
    assert row['rmsd_ca_core'] < 0.8 and row['rmsd_bb_core'] < 0.9
    assert row['rmsd_ca'] > row['rmsd_ca_core'] and row['rmsd_ca_mean'] > row['rmsd_ca_core_mean']
    assert row['rmsd_bb'] > 0


def _copy_entry(con, source: str, pdb_id: str, method: str, resolution, tables=('chains', 'entities', 'backbone')):
    """ A made-up entry: every row of `source` in these tables (and entries, entity_clusters) under
    another PDB ID. """

    for table in tables:
        con.execute("INSERT INTO %s SELECT * REPLACE ('%s' AS pdb_id) FROM %s WHERE pdb_id = '%s'"
                    % (table, pdb_id, table, source))
    con.execute("INSERT INTO entries SELECT * REPLACE ('%s' AS pdb_id, '%s' AS method, %s AS resolution) "
                "FROM entries WHERE pdb_id = '%s'" % (pdb_id, method, resolution, source))
    con.execute("INSERT INTO entity_clusters SELECT * REPLACE ('%s' AS pdb_id) FROM entity_clusters "
                "WHERE pdb_id = '%s'" % (pdb_id, source))


def _add_copies(con, pdb_id: str, asym_ids: list):
    """ More copies of chain A of a made-up entry (same coordinates), as chains with these IDs. """

    for asym in asym_ids:
        for table in ('chains', 'backbone'):
            con.execute("INSERT INTO %s SELECT * REPLACE ('%s' AS label_asym_id, '%s' AS auth_asym_id) FROM %s "
                        "WHERE pdb_id = '%s' AND label_asym_id = 'A'" % (table, asym, asym, table, pdb_id))


def _rerun(con, tmp_path):
    con.execute('DROP TABLE structure_pairs')
    context = ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=tmp_path)
    structure_pairs.run(context)
    return context


def test_chains_to_compare():
    one, two, three = [('A', 'A')], [('A', 'A'), ('B', 'B')], [('A', 'A'), ('B', 'B'), ('C', 'C')]
    assert structure_pairs.chains_to_compare(one) == one
    assert structure_pairs.chains_to_compare(two) == two  # a dimer: both
    assert structure_pairs.chains_to_compare(three) == one
    assert structure_pairs.chains_to_compare(three + [('D', 'D')]) == one
    assert structure_pairs.chains_to_compare([]) == []


def test_best_partner_shared_bmrb_and_chains(release, tmp_path):
    """ Made-up crystal structures of ubiquitin (copies of 1UBQ at other resolutions) and a made-up EM
    one: only the best of each method is kept, plus one that shares a BMRB entry with 1D3Z. 9XA1 has
    two copies of ubiquitin (both compared), 9XA3 three (the first only). """

    copy = tmp_path / 'copy.duckdb'
    shutil.copy(release, copy)
    con = duckdb.connect(str(copy))
    for pdb_id, method, resolution in (('9XA1', 'X-RAY DIFFRACTION', 1.2), ('9XA2', 'X-RAY DIFFRACTION', 2.5),
                                       ('9XA3', 'X-RAY DIFFRACTION', 3.0), ('9EM1', 'ELECTRON MICROSCOPY', 3.5)):
        _copy_entry(con, '1UBQ', pdb_id, method, resolution)
    _add_copies(con, '9XA1', ['B'])
    _add_copies(con, '9XA3', ['B', 'C'])
    con.execute("DELETE FROM bmrb_links")
    con.execute("INSERT INTO bmrb_links (entry_id, pdb_id, match_type) VALUES ('6457', '1D3Z', 'exact'), "
                "('6457', '9XA3', 'author'), ('17769', '9XA1', 'exact')")
    context = _rerun(con, tmp_path)
    rows = _rows(con)
    con.close()

    # Not 1UBQ or 9XA2: second and third of four X-ray partners, no shared BMRB entry
    assert sorted((r['pdb_id_b'], r['label_asym_id_b']) for r in rows) == [
        ('9EM1', 'A'), ('9XA1', 'A'), ('9XA1', 'B'), ('9XA3', 'A')]
    by_entry = {r['pdb_id_b']: r for r in rows}
    assert [by_entry[p]['partner_rank'] for p in ('9XA1', '9XA3', '9EM1')] == [1, 4, 1]
    assert by_entry['9XA3']['shared_bmrb_entries'] == ['6457'] and by_entry['9XA1']['shared_bmrb_entries'] == []
    assert by_entry['9XA1']['n_partners_method'] == 4 and by_entry['9EM1']['n_partners_method'] == 1
    assert not any(r['nmr_b'] for r in rows) and all(r['n_models_b'] == 1 for r in rows)
    # Identical coordinates, identical RMSDs; one model of b, so min and max are over a's models
    a, b = [r for r in rows if r['pdb_id_b'] == '9XA1']
    assert a['rmsd_ca'] == pytest.approx(b['rmsd_ca'])
    assert a['rmsd_ca_min'] <= a['rmsd_ca_mean'] <= a['rmsd_ca_max']
    assert context.info['structure_pairs']['pairs'] == 4


def test_nmr_pairs(release, tmp_path):
    """ A made-up second NMR ensemble of ubiquitin (a copy of 1D3Z): compared with 1D3Z once, every
    model against every model; it gets its own crystal partner (1UBQ) too. """

    copy = tmp_path / 'copy.duckdb'
    shutil.copy(release, copy)
    con = duckdb.connect(str(copy))
    _copy_entry(con, '1D3Z', '9NM1', 'SOLUTION NMR', 'NULL',
                tables=('chains', 'entities', 'backbone', 'ensemble_residues'))
    context = _rerun(con, tmp_path)
    rows = _rows(con)
    con.close()

    assert sorted((r['pdb_id_a'], r['pdb_id_b']) for r in rows) == [('1D3Z', '1UBQ'), ('1D3Z', '9NM1'),
                                                                     ('9NM1', '1UBQ')]
    nmr = next(r for r in rows if r['pdb_id_b'] == '9NM1')
    assert nmr['nmr_b'] and nmr['partner_rank'] is None and nmr['n_partners_method'] == 1
    assert (nmr['n_models_a'], nmr['n_models_b'], nmr['n_aligned'], nmr['n_core']) == (10, 10, 76, 71)
    # The same coordinates: model 1 on model 1 (and each model on itself) is 0; other pairs are not
    assert nmr['rmsd_ca'] == pytest.approx(0, abs=1e-3) and nmr['rmsd_ca_min'] == pytest.approx(0, abs=1e-3)
    assert nmr['rmsd_bb_core'] == pytest.approx(0, abs=1e-3)
    assert nmr['rmsd_ca_mean'] > 0.1 and nmr['rmsd_ca_max'] > nmr['rmsd_ca_mean']
    crystal = [r for r in rows if r['pdb_id_b'] == '1UBQ']
    assert crystal[0]['rmsd_ca'] == pytest.approx(crystal[1]['rmsd_ca'])
    assert context.info['structure_pairs']['nmr_entity_pairs'] == 1


def test_skipped_without_clusters(tmp_path):
    con = duckdb.connect()
    con.execute('CREATE TABLE entity_clusters (identity INTEGER, cluster_id INTEGER, pdb_id VARCHAR, entity_id VARCHAR)')
    context = ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=tmp_path)
    structure_pairs.run(context)
    assert con.execute('SELECT count(*) FROM structure_pairs').fetchall() == [(0,)]
    assert 'entity_clusters' in context.info['structure_pairs']['skipped']


def test_sequences_match():
    ubiquitin = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
    assert structure_pairs.sequences_match(ubiquitin, ubiquitin)
    assert structure_pairs.sequences_match(ubiquitin, 'GSHM' + ubiquitin[:-2])  # a tag, a shorter tail
    assert structure_pairs.sequences_match(ubiquitin[10:60], ubiquitin)  # a domain of a longer chain
    # The Fyn SH3 domain (1SHF) and a Fyn SH2 construct (2MRK), in one RCSB cluster at 100 %
    sh3 = 'VTLFVALYDYEARTEDDLSFHKGEKFQILNSSEGDWWEARSLTTGETGYIPSNYVAPVD'
    sh2 = ('WYFGKLGRKDAERQLLSFGNPRGTFLIRESETTKGAYSLSIRDWDDMKGDHVKHYKIRKLDNGGYYITTRAQFETLQQLVQHYSERAAGLCCRLVV'
           'PCHK')
    assert not structure_pairs.sequences_match(sh3, sh2)
    assert structure_pairs.sequences_match(ubiquitin, ubiquitin[:30])  # a fragment: all of the shorter aligned
    assert not structure_pairs.sequences_match(ubiquitin, ubiquitin[:38] + sh3[:38])  # half another protein
    assert not structure_pairs.sequences_match(ubiquitin, None)


def test_unmatched_cluster_members_are_not_partners(release, tmp_path):
    """ A made-up crystal structure in ubiquitin's cluster whose sequence is another protein's
    (a copy of 1UBQ with 1L2Y's sequence): not a partner, and not counted in n_partners_method. """

    copy = tmp_path / 'copy.duckdb'
    shutil.copy(release, copy)
    con = duckdb.connect(str(copy))
    _copy_entry(con, '1UBQ', '9XB1', 'X-RAY DIFFRACTION', 0.9)
    con.execute("UPDATE entities SET sequence = (SELECT sequence FROM entities WHERE pdb_id = '1L2Y' LIMIT 1) "
                "WHERE pdb_id = '9XB1'")
    context = _rerun(con, tmp_path)
    rows = _rows(con)
    con.close()
    assert [(r['pdb_id_b'], r['n_partners_method']) for r in rows] == [('1UBQ', 1)]
    info = context.info['structure_pairs']
    assert (info['candidate_entity_pairs'], info['matched_entity_pairs']) == (2, 1)
