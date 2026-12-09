""" Sequence clusters (stages/clusters.py): downloading, working offline, parsing, and the
representative sets. The RCSB files come from the excerpts in tests/data/a-scale (conftest.py). """

import gzip
import urllib.error

import duckdb
import pyarrow as pa
import pytest

from conftest import serve_clusters
from reboxitory.config import Settings
from reboxitory.stages import ReleaseContext, clusters
from reboxitory.stages.clusters import fetch_clusters, parse_clusters


def test_parse_keeps_pdb_entities_only():
    lines = ['AF_AFP0CG48F1_1 1UBQ_1 1ubq_2 MA_ABCD1234_1 10DV_12\n', '\n', '4HHB_1\n']
    table = parse_clusters(lines, 95).to_pylist()
    assert [(r['cluster_id'], r['pdb_id'], r['entity_id'], r['cluster_size']) for r in table] == [
        (1, '1UBQ', '1', 3), (1, '1UBQ', '2', 3), (1, '10DV', '12', 3), (3, '4HHB', '1', 1)]
    assert {r['identity'] for r in table} == {95}


def test_download_reuse_and_offline(tmp_path, monkeypatch):
    requests = []

    def serve(url):
        requests.append(url)
        return serve_clusters(url)

    monkeypatch.setattr(clusters, '_open', serve)
    path, downloaded = fetch_clusters(95, tmp_path)
    assert downloaded and path == tmp_path / 'clusters-by-entity-95_2026-12-05.txt.gz'
    assert gzip.decompress(path.read_bytes()) == gzip.decompress(
        (clusters.Path(__file__).parent / 'data' / 'a-scale' / 'clusters-by-entity-95.txt.gz').read_bytes())
    assert sorted(p.name for p in tmp_path.iterdir()) == [path.name]  # no temporary files left

    # The same date again: reused
    assert fetch_clusters(95, tmp_path) == (path, False)
    # A newer file: downloaded beside it, and old ones pruned beyond the newest few
    for day in range(6, 10):
        monkeypatch.setattr(clusters, '_open', lambda url, day=day: serve_clusters(url, '%02d Dec 2026 10:00:00 GMT' % day))
        fetch_clusters(95, tmp_path)
    clusters.prune_downloads(tmp_path, keep=2)
    assert sorted(p.name for p in tmp_path.iterdir()) == ['clusters-by-entity-95_2026-12-08.txt.gz',
                                                          'clusters-by-entity-95_2026-12-09.txt.gz']

    # Offline: the newest local copy, or an error if there is none
    def offline(url):
        raise urllib.error.URLError('no network')

    monkeypatch.setattr(clusters, '_open', offline)
    assert fetch_clusters(95, tmp_path) == (tmp_path / 'clusters-by-entity-95_2026-12-09.txt.gz', False)
    with pytest.raises(RuntimeError, match='holds no copy'):
        fetch_clusters(30, tmp_path)


def _release(tmp_path):
    """ A release database with only what the step reads: entities, chains, entries, chain_sets. """

    con = duckdb.connect()
    con.execute('CREATE TABLE entities (pdb_id VARCHAR, entity_id VARCHAR)')
    con.execute('CREATE TABLE chains (pdb_id VARCHAR, label_asym_id VARCHAR, auth_asym_id VARCHAR, '
                'entity_id VARCHAR, n_residues INTEGER)')
    con.execute('CREATE TABLE entries (pdb_id VARCHAR, method VARCHAR, resolution FLOAT)')
    con.execute('CREATE TABLE chain_sets (set_name VARCHAR, pdb_id VARCHAR, auth_asym_id VARCHAR, source VARCHAR, '
                'length INTEGER, method VARCHAR, resolution FLOAT, r_factor FLOAT, r_free FLOAT)')
    entries = [('1UBQ', 'X-RAY DIFFRACTION', 1.8), ('1D3Z', 'SOLUTION NMR', None),
               ('4HHB', 'X-RAY DIFFRACTION', 1.74), ('1A00', 'X-RAY DIFFRACTION', 2.0),
               ('1L2Y', 'SOLUTION NMR', None), ('5XYZ', 'ELECTRON MICROSCOPY', 1.5)]
    con.executemany('INSERT INTO entries VALUES (?, ?, ?)', entries)
    chains = [('1UBQ', 'A', 'A', '1', 76), ('1D3Z', 'A', 'A', '1', 76),
              ('4HHB', 'A', 'A', '1', 141), ('4HHB', 'C', 'C', '1', 141), ('4HHB', 'B', 'B', '2', 146),
              ('4HHB', 'D', 'D', '2', 146), ('1A00', 'A', 'A', '1', 141), ('1A00', 'B', 'B', '2', 146),
              ('1L2Y', 'A', 'A', '1', 20)]
    con.executemany('INSERT INTO chains VALUES (?, ?, ?, ?, ?)', chains)
    con.execute('INSERT INTO entities SELECT DISTINCT pdb_id, entity_id FROM chains')
    settings = Settings(data_dir=tmp_path)
    return ReleaseContext(con=con, settings=settings, results={}, bmrb=None, building=tmp_path)


def _excerpt_line(identity, member):
    lines = gzip.decompress((clusters.Path(__file__).parent / 'data' / 'a-scale' /
                             ('clusters-by-entity-%d.txt.gz' % identity)).read_bytes()).decode().splitlines()
    return next(number for number, line in enumerate(lines, 1) if member in line.split())


def test_entity_clusters_and_sets(tmp_path):
    context = _release(tmp_path)
    clusters.run(context)
    con = context.con

    rows = con.execute('SELECT identity, cluster_id, pdb_id, entity_id FROM entity_clusters WHERE identity = 95 '
                       'ORDER BY pdb_id, entity_id').fetchall()
    line = {member: _excerpt_line(95, member) for member in ('1UBQ_1', '4HHB_1', '4HHB_2', '1L2Y_1')}
    expected = {('1UBQ', '1'): line['1UBQ_1'], ('4HHB', '1'): line['4HHB_1'], ('4HHB', '2'): line['4HHB_2'],
                ('1L2Y', '1'): line['1L2Y_1']}
    got = {(p, e): c for _, c, p, e in rows}
    for key, cluster in expected.items():
        assert got[key] == cluster
    # Only entities of the release, every level that has a file
    assert {p for _, _, p, _ in rows} <= {'1UBQ', '1D3Z', '4HHB', '1A00', '1L2Y'}
    assert [r[0] for r in con.execute('SELECT DISTINCT identity FROM entity_clusters ORDER BY 1 DESC').fetchall()] \
        == list(clusters.IDENTITIES)
    size = con.execute("SELECT cluster_size FROM entity_clusters WHERE identity = 95 AND pdb_id = '1L2Y'").fetchone()
    assert size == (1,)

    # The representatives: one chain per cluster; X-ray before NMR, better resolution first, then the
    #  first chain. 4HHB (1.74 Å) beats 1A00 (2.0 Å) for both hemoglobin chains; 1L2Y is alone.
    sets = con.execute("SELECT set_name, pdb_id, auth_asym_id, method, resolution, length, source FROM chain_sets "
                       "ORDER BY set_name, pdb_id, auth_asym_id").fetchall()
    cluster95 = [(p, a) for s, p, a, *_ in sets if s == 'cluster95']
    assert cluster95 == [('1L2Y', 'A'), ('1UBQ', 'A'), ('4HHB', 'A'), ('4HHB', 'B')]
    assert all(row[6] == 'clusters-by-entity-95_2026-12-05.txt.gz' for row in sets if row[0] == 'cluster95')
    assert {s for s, *_ in sets} == {'cluster95', 'cluster30'}
    info = context.info['clusters']
    assert info['files']['95']['date'] == '2026-12-05' and not info['errors']
    assert info['sets']['cluster95']['chains'] == 4


def test_representative_rule(tmp_path):
    """ X-ray first, then EM, then NMR; resolution; modeled residues; then IDs. """

    context = _release(tmp_path)
    con = context.con
    con.execute('CREATE TABLE entity_clusters (identity INTEGER, cluster_id INTEGER, pdb_id VARCHAR, '
                'entity_id VARCHAR, cluster_size INTEGER)')
    con.execute("INSERT INTO chains VALUES ('5XYZ', 'A', 'A', '1', 76)")
    members = [('1D3Z', '1'), ('5XYZ', '1')]
    con.executemany('INSERT INTO entity_clusters VALUES (95, 1, ?, ?, 2)', members)
    con.execute(clusters.REPRESENTATIVES_SQL, ['test', 'test', 95])
    # EM beats NMR
    assert con.execute("SELECT pdb_id FROM chain_sets WHERE set_name = 'test'").fetchall() == [('5XYZ',)]
    con.execute("INSERT INTO entity_clusters VALUES (95, 1, '1UBQ', '1', 3)")
    con.execute("DELETE FROM chain_sets")
    con.execute(clusters.REPRESENTATIVES_SQL, ['test', 'test', 95])
    # X-ray at 1.8 Å beats EM at 1.5 Å: method comes first
    assert con.execute("SELECT pdb_id FROM chain_sets WHERE set_name = 'test'").fetchall() == [('1UBQ',)]
    # Within an entry, the chain with more modeled residues, then the first label_asym_id
    con.execute("DELETE FROM chain_sets")
    con.execute("DELETE FROM entity_clusters")
    con.execute("INSERT INTO entity_clusters VALUES (95, 1, '4HHB', '1', 1)")
    con.execute(clusters.REPRESENTATIVES_SQL, ['test', 'test', 95])
    assert con.execute("SELECT auth_asym_id FROM chain_sets").fetchall() == [('A',)]
    con.execute("UPDATE chains SET n_residues = 142 WHERE pdb_id = '4HHB' AND label_asym_id = 'C'")
    con.execute("DELETE FROM chain_sets")
    con.execute(clusters.REPRESENTATIVES_SQL, ['test', 'test', 95])
    assert con.execute("SELECT auth_asym_id FROM chain_sets").fetchall() == [('C',)]


def test_no_files_no_failure(tmp_path, monkeypatch):
    """ Without a download and without a local copy, the release goes on: entity_clusters is empty,
    no cluster sets, and release.json says why. """

    def offline(url):
        raise urllib.error.URLError('no network')

    monkeypatch.setattr(clusters, '_open', offline)
    context = _release(tmp_path)
    clusters.run(context)
    assert context.con.execute('SELECT count(*) FROM entity_clusters').fetchone() == (0,)
    assert context.con.execute('SELECT count(*) FROM chain_sets').fetchone() == (0,)
    assert set(context.info['clusters']['errors']) == {str(i) for i in clusters.IDENTITIES}
    # Typed as the table definition says
    schema = context.con.execute('SELECT * FROM entity_clusters').to_arrow_table().schema
    assert [f.type for f in schema] == [pa.int32(), pa.int32(), pa.string(), pa.string(), pa.int32()]
