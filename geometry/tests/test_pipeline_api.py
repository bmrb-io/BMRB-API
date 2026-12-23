""" End to end: ingest the test structures into a release, then query it through the API.

DSSP runs if mkdssp works (REBOXITORY_MKDSSP, plus REBOXITORY_CCD and LIBCIFPP_SHARE as the
README describes); otherwise the release is built without secondary structure and the tests that
need it are skipped. Likewise Reduce (REBOXITORY_REDUCE): without it, hydrogens are placed on the
heavy atoms.
"""

import gzip
import shutil
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from reboxitory.api import app as app_module
from reboxitory.api.db import Database
from reboxitory.config import Settings
from reboxitory.hydrogens import reduce_version
from reboxitory.ingest import build_release, mkdssp_version, process_entries
from reboxitory.sets import parse_id_list, parse_pisces

DATA = Path(__file__).parent / 'data'
PISCES = """PDBchain   len  method   resol   rfac  freerfac
1UBQA       76  XRAY      1.80  0.176  NA
4HHBA      141  XRAY      1.74  0.135  NA
"""


@pytest.fixture(scope='module')
def release(tmp_path_factory):
    root = tmp_path_factory.mktemp('reboxitory')
    archive = root / 'archive' / 'pub' / 'pdb' / 'data' / 'structures' / 'divided' / 'mmCIF'
    for source in DATA.glob('*.cif.gz'):
        target = archive / source.name[1:3].lower() / source.name.lower()
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source, target)
    # An entry with neither protein nor nucleic acid (Trp-cage relabelled as another polymer) is skipped, not failed
    other = gzip.open(DATA / '1L2Y.cif.gz', 'rt').read().replace('1L2Y', '8OTH').replace('polypeptide(L)', 'other')
    (archive / 'ot').mkdir(exist_ok=True)
    with gzip.open(archive / 'ot' / '8oth.cif.gz', 'wt') as out:
        out.write(other)
    # An entry with RNA only (an NMR tetraloop hairpin) is processed
    (archive / 'ko').mkdir(exist_ok=True)
    shutil.copy(DATA / 'nucleic' / '2KOC.cif.gz', archive / 'ko' / '2koc.cif.gz')
    settings = Settings(data_dir=root / 'data', archive=root / 'archive')
    use_dssp = bool(settings.ccd) and mkdssp_version(settings.mkdssp) is not None
    use_reduce = reduce_version(settings.reduce) is not None

    chains = parse_pisces(PISCES, 'test-pisces') + parse_id_list('1L2Y\n9ZZZ  # not in the archive\n8OTH\n2KOC\n', 'ids.txt', 'nmr')
    pdb_ids = list(dict.fromkeys(chain.pdb_id for chain in chains))
    results = process_entries(settings, pdb_ids, use_dssp=use_dssp, use_reduce=use_reduce)
    path = build_release(settings, results, chains, {'test-pisces': PISCES}, use_dssp=use_dssp,
                         use_reduce=use_reduce)

    # Processing again reuses every processed entry from the work cache, skipped ones too (missing ones
    #  are looked for again)
    again = process_entries(settings, pdb_ids, use_dssp=use_dssp, use_reduce=use_reduce)
    assert results['8OTH']['status'] == 'skipped' and results['8OTH']['error'] == 'No protein or nucleic acid chains'
    processed = [pdb_id for pdb_id, entry in results.items() if entry['status'] in ('ok', 'skipped')]
    assert len(processed) == 5
    assert [again[p]['processed_at'] for p in processed] == [results[p]['processed_at'] for p in processed]
    return settings, path, use_dssp


@pytest.fixture(scope='module')
def client(release):
    settings, _, _ = release
    patch = pytest.MonkeyPatch()
    patch.setattr(app_module, 'settings', settings)
    patch.setattr(app_module, 'database', Database(settings))
    yield TestClient(app_module.app)
    patch.undo()


def test_release_contents(release, client):
    _, path, _ = release
    assert (path / 'reboxitory.duckdb').exists() and (path / 'parquet' / 'contacts.parquet').exists()
    status = client.get('/v1/status').json()['release']
    assert (status['entries_ok'], status['entries_failed'], status['entries_skipped']) == (4, 1, 1)
    assert status['sets']['pisces']['chains_processed'] == 2
    # A set of whole entries gets every protein chain of the entry
    assert status['sets']['nmr']['chains_processed'] == 1
    assert status['counts']['chains'] == 6  # 1UBQ: 1, 4HHB: 4, 1L2Y: 1

    failed = client.post('/v1/sql', json={'sql': "SELECT pdb_id, status, error FROM entries WHERE status <> 'ok' "
                                                 "ORDER BY pdb_id"}).json()
    assert failed['rows'] == [['8OTH', 'skipped', 'No protein or nucleic acid chains'],
                              ['9ZZZ', 'error', 'Not found in the archive']]


def test_rna_only(client):
    """ 2KOC (5 models) has RNA and no protein: its rows are in the nucleic acid tables, and the README's query
    on stacking works. """

    body = client.get('/v1/entries/2KOC').json()
    assert (body['entry']['status'], body['entry']['n_protein_chains'], body['entry']['n_nucleic_chains']) == ('ok', 0, 1)
    assert body['chains'] == [] and body['residues'] == []
    assert [(c['polymer_type'], c['sequence']) for c in body['nucleic_chains']] == [('RNA', 'GGCACUUCGGUGCC')]
    rows = client.post('/v1/sql', json={'sql': """
        SELECT a_auth_seq_id, b_auth_seq_id, count(DISTINCT model) AS models, any_value(n_models_used) AS of_models
        FROM base_stacking JOIN entries USING (pdb_id)
        WHERE pdb_id = '2KOC' AND NOT mirror AND distance <= 5.0 AND angle <= 30 AND "offset" <= 2.5
        GROUP BY ALL ORDER BY 1, 2"""}).json()['rows']
    assert [2, 3, 5, 5] in rows


def test_ring_protons(client):
    # Trp-cage (1L2Y): Tyr3 (4 protons) and Trp6 (5), in each of its 38 models. Tyr3's protons see
    #  both of Trp6's rings, and Trp6's see Tyr3's: a residue's own rings never count
    rows = client.post('/v1/sql', json={'sql': "SELECT comp_id, count(*), count(DISTINCT model), min(n_rings), "
                                               "max(n_rings) FROM ring_protons WHERE pdb_id = '1L2Y' GROUP BY 1 "
                                               "ORDER BY 1"}).json()['rows']
    assert rows == [['TRP', 38 * 5, 38, 1, 1], ['TYR', 38 * 4, 38, 2, 2]]

    body = client.get('/v1/entries/1UBQ', params={'include': ['ring_protons']}).json()
    protons = {(p['auth_seq_id'], p['atom']): p for p in body['ring_protons']}
    # Phe4, Phe45, Tyr59 and His68 of ubiquitin (His has HD2 and HE1, no HD1 C-H)
    assert {k for k in protons if k[1] in ('HD1', 'HD2')} == {(4, 'HD1'), (4, 'HD2'), (45, 'HD1'), (45, 'HD2'),
                                                             (59, 'HD1'), (59, 'HD2'), (68, 'HD2')}
    # The two sides of a ring sit in different places, so their factors differ
    assert protons[(45, 'HD1')]['g_tyr_assembly'] != protons[(45, 'HD2')]['g_tyr_assembly']
    assert all(not (p['nearest_ring'] or '').startswith('A:%d:' % p['label_seq_id']) for p in body['ring_protons'])
    # ubiquitin is a monomer: its own chain is its whole assembly
    assert all(p['g_phe_chain'] == p['g_phe_assembly'] for p in body['ring_protons'])


def test_entry(client):
    body = client.get('/v1/entries/1ubq').json()
    assert body['entry']['method'] == 'X-RAY DIFFRACTION'
    assert body['chains'][0]['sets'] == ['cluster30', 'cluster95', 'pisces']
    assert len(body['residues']) == 76
    # Ubiquitin's aromatic residues: Phe4, Phe45, Tyr59, His68
    assert sorted((r['comp_id'], r['auth_seq_id']) for r in body['rings']) == \
        [('HIS', 68), ('PHE', 4), ('PHE', 45), ('TYR', 59)]
    assert all(c['d_hm'] <= 6.0 for c in body['contacts'])
    # An entry that failed is reported with its error; one never processed is not found
    failed = client.get('/v1/entries/9ZZZ').json()
    assert failed['entry']['status'] == 'error' and failed['residues'] == []
    assert client.get('/v1/entries/8ZZZ').status_code == 404
    assert 'error' in client.get('/v1/entries/notanid').json()


def test_hemoglobin_assembly_contacts(client):
    """ 4HHB's assembly is the tetramer, so contacts between its chains are found. """

    rows = client.post('/v1/sql', json={'sql': "SELECT count(*) FROM contacts WHERE pdb_id = '4HHB' AND interchain "
                                               "AND donor_auth_asym_id <> ring_auth_asym_id"}).json()['rows']
    assert rows[0][0] > 0
    # Each residue is less exposed in the tetramer than in its chain alone, never more
    more = client.post('/v1/sql', json={'sql': "SELECT count(*) FROM residues WHERE pdb_id = '4HHB' AND "
                                               "sasa_assembly > sasa_chain + 0.01"}).json()['rows']
    assert more[0][0] == 0


def test_nh_pi_stats(client):
    body = client.post('/v1/stats/nh-pi', json={'scope': {'set_name': None}, 'donor_kinds': ['backbone', 'sidechain'],
                                                'exclude_ambiguous': False,
                                                'criteria': {'max_h_centroid': 6.0, 'min_nhm_angle': 0,
                                                             'max_theta': 90}}).json()
    total = client.post('/v1/sql', json={'sql': 'SELECT count(*), count(DISTINCT pdb_id || donor_id) FROM contacts'}).json()
    # With every criterion relaxed, every stored contact counts
    assert [body['totals']['contacts'], body['totals']['donors_with_contact']] == total['rows'][0]
    donors = client.post('/v1/sql', json={'sql': 'SELECT count(*) FROM donors'}).json()['rows'][0][0]
    assert body['totals']['donors_considered'] == donors

    grouped = client.post('/v1/stats/nh-pi', json={'scope': {'set_name': None}, 'group_by': ['donor_comp_id'],
                                                   'donor_kinds': ['backbone', 'sidechain'],
                                                   'criteria': {'max_h_centroid': 4.5, 'max_theta': 90,
                                                                'min_nhm_angle': 90}}).json()
    assert grouped['groups'] and all(g['n_donors'] <= g['n_donors_total'] for g in grouped['groups'])

    bad = client.post('/v1/stats/nh-pi', json={'criteria': {'max_theta': 100}})
    assert bad.status_code == 422 and 'max_theta' in bad.json()['error']
    bad = client.post('/v1/stats/nh-pi', json={'group_by': ['h.pdb_id; DROP TABLE x']})
    assert bad.status_code == 422


def test_exposure_stats(client):
    body = client.post('/v1/stats/exposure', json={'scope': {'set_name': None}, 'histogram': True}).json()
    by_residue = {g['comp_id']: g for g in body['groups']}
    assert set(by_residue) <= {'PHE', 'TYR', 'TRP', 'HIS'}
    for group in body['groups']:
        assert sum(group['histogram']) == group['n_residues']
        assert 0 <= group['fraction_exposed'] <= 1
    pisces = client.post('/v1/stats/exposure', json={'residues': ['PHE']}).json()['groups'][0]
    everything = by_residue['PHE']
    assert pisces['n_residues'] < everything['n_residues']


def test_dssp(release, client):
    _, _, use_dssp = release
    if not use_dssp:
        pytest.skip('mkdssp is not available')
    rows = client.post('/v1/sql', json={'sql': "SELECT dssp, count(*) FROM residues WHERE pdb_id = '1UBQ' "
                                               "GROUP BY dssp"}).json()['rows']
    codes = dict(rows)
    # Ubiquitin: a five-stranded sheet and one long helix
    assert codes.get('E', 0) >= 20 and codes.get('H', 0) >= 10


def test_sql_is_read_only(client):
    for sql in ['DROP TABLE contacts', 'SELECT 1; SELECT 2', "COPY contacts TO '/tmp/x.csv'",
                'CREATE TABLE x AS SELECT 1', "INSTALL httpfs"]:
        response = client.post('/v1/sql', json={'sql': sql})
        assert response.status_code == 400, sql
    response = client.post('/v1/sql', json={'sql': "SELECT * FROM read_csv('/etc/passwd')"})
    assert response.status_code == 400 and 'disabled' in response.json()['error']
    response = client.post('/v1/sql', json={'sql': 'SELECT * FROM residues', 'max_rows': 5}).json()
    assert response['row_count'] == 5 and response['truncated']


def test_slow_queries_are_stopped(release, client):
    settings, _, _ = release
    database = app_module.database
    original = settings.query_timeout
    settings.query_timeout = 0.5
    try:
        response = client.post('/v1/sql', json={'sql': 'SELECT count(*) FROM range(100000000000) AS a(x) '
                                                       'WHERE x % 7 = 3'})
    finally:
        settings.query_timeout = original
    assert response.status_code == 400 and 'longer than' in response.json()['error']
    # The connection still works afterwards
    assert database.query('SELECT 1').rows == [[1]]


def test_reduce(release, client):
    settings, _, _ = release
    if reduce_version(settings.reduce) is None:
        pytest.skip('Reduce is not available')
    hydrogens = client.post('/v1/sql', json={'sql': "SELECT DISTINCT hydrogens FROM entries WHERE status = 'ok'"}).json()
    assert hydrogens['rows'] == [['reduce']]
    # Reduce decided about every Asn, Gln and His of ubiquitin
    rows = client.post('/v1/sql', json={'sql': "SELECT comp_id, reduce_flip_category FROM residues WHERE pdb_id = '1UBQ' "
                                               "AND comp_id IN ('ASN', 'GLN', 'HIS')"}).json()['rows']
    assert rows and all(category in ('K', 'F', 'X', 'C') for _, category in rows)
    # Its backbone amide hydrogens sit where geometry puts them (N-H 1.0-1.02 Å, on the bisector)
    rows = client.post('/v1/sql', json={'sql': "SELECT max(abs(sqrt((hx-nx)^2 + (hy-ny)^2 + (hz-nz)^2) - 1.01)) "
                                               "FROM donors WHERE donor_kind = 'backbone'"}).json()['rows']
    assert rows[0][0] < 0.05


def test_json_values_round_only_single_precision():
    """ FLOAT columns lose their noise digits; doubles (shifts, sums, ppm from the views) keep theirs. """

    import struct

    from reboxitory.api.db import json_value

    single = struct.unpack('f', struct.pack('f', 2.041))[0]
    assert single != 2.041 and json_value(single) == 2.041
    assert json_value(1234567.89) == 1234567.89
    # Exactly a float32 value too, but more than six digits: not rounded
    assert json_value(1234567.0) == 1234567.0
    assert json_value(16777216.0) == 16777216.0
    assert json_value(struct.unpack('f', struct.pack('f', 0.1))[0]) == 0.1
    assert json_value(176.52734) == 176.52734
    assert json_value(1e300) == 1e300
    assert json_value(float('nan')) is None


def test_tables_read_by_a_query():
    """ The tables and views a query names, for the provenance of its result. """

    import duckdb

    from reboxitory.api.db import tables_read

    con = duckdb.connect()
    assert tables_read(con, 'WITH x AS (SELECT * FROM rings) SELECT * FROM x, main.donors, not_ours '
                            'WHERE EXISTS (SELECT 1 FROM entries)') == ['donors', 'entries', 'rings']
    assert tables_read(con, 'SELECT FROM WHERE') == []
    # JOIN ... USING, which DuckDB's get_table_names can't bind; a view by its own name
    assert tables_read(con, 'WITH reps AS (SELECT pdb_id, auth_asym_id FROM chain_sets) '
                            'SELECT * FROM chains JOIN reps USING (pdb_id, auth_asym_id) '
                            'JOIN bmrb_shifts_mapped m ON m.pdb_id = chains.pdb_id') \
        == ['bmrb_shifts_mapped', 'chain_sets', 'chains']
