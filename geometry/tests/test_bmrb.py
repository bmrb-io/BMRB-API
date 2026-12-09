""" BMRB links: the "bmrb" set, the entity and residue maps, and the endpoints that use them.

The links are made up, but realistic: ubiquitin with a His tag, deposited with 1UBQ ("exact"); a
point mutant whose depositors named 1UBQ for its one entity ("author"); hemoglobin, both chains of
a complex named by the depositors ("author"), which must pair alpha with alpha and beta with beta;
and Trp-cage (1L2Y). A BLAST link is left out.
"""

import json
import shutil
from pathlib import Path

import gemmi
import pytest
from fastapi.testclient import TestClient

from reboxitory.api import app as app_module
from reboxitory.api.db import Database
from reboxitory.bmrb import align, bmrb_request_headers, parse_bmrb_links
from reboxitory.config import Settings
from reboxitory.ingest import build_release, process_entries
from reboxitory.sets import read_source

DATA = Path(__file__).parent / 'data'
TAG = ['MET', 'GLY', 'SER', 'SER'] + ['HIS'] * 6


def _sequences(pdb_id: str) -> dict:
    structure = gemmi.read_structure(str(DATA / ('%s.cif.gz' % pdb_id)))
    structure.setup_entities()
    return {e.name: list(e.full_sequence) for e in structure.entities if e.entity_type == gemmi.EntityType.Polymer}


def _links() -> dict:
    ubiquitin = _sequences('1UBQ')['1']
    mutant = list(ubiquitin)
    mutant[43] = 'ALA'  # I44A
    hemoglobin = _sequences('4HHB')
    entities = [
        # Numbered from 1, the tag first: Met1 of ubiquitin is comp_index_id 11
        {'entry_id': '5387', 'entity_id': '1', 'comp_ids': TAG + ubiquitin},
        {'entry_id': '90001', 'entity_id': '1', 'comp_ids': mutant, 'comp_index_ids': list(range(101, 177))},
        {'entry_id': '90002', 'entity_id': '1', 'comp_ids': hemoglobin['2']},
        {'entry_id': '90002', 'entity_id': '2', 'comp_ids': hemoglobin['1']},
        {'entry_id': '5292', 'entity_id': '1', 'comp_ids': _sequences('1L2Y')['1']},
    ]
    links = [
        {'entry_id': '5387', 'entity_id': None, 'pdb_id': '1ubq', 'match_type': 'exact'},
        {'entry_id': '90001', 'entity_id': '1', 'pdb_id': '1UBQ', 'match_type': 'author', 'pdb_chain': 'A'},
        {'entry_id': '90001', 'entity_id': '1', 'pdb_id': '3ABC', 'match_type': 'blast'},  # left out
        {'entry_id': '90002', 'entity_id': None, 'pdb_id': '4HHB', 'match_type': 'author'},
        {'entry_id': '5292', 'entity_id': None, 'pdb_id': '1L2Y', 'match_type': 'exact'},
        {'entry_id': '5292', 'entity_id': None, 'pdb_id': 'pdb_00001l2y', 'match_type': 'exact'},  # left out
    ]
    return {'links': links, 'entities': entities}


@pytest.fixture(scope='module')
def release(tmp_path_factory):
    root = tmp_path_factory.mktemp('reboxitory-bmrb')
    archive = root / 'archive' / 'mmCIF'
    for source in DATA.glob('*.cif.gz'):
        target = archive / source.name[1:3].lower() / source.name.lower()
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(source, target)
    settings = Settings(data_dir=root / 'data', archive=root / 'archive')
    bmrb = parse_bmrb_links(json.dumps(_links()), 'bmrb-links.json')
    results = process_entries(settings, bmrb.pdb_ids(), use_dssp=False, use_reduce=False)
    build_release(settings, results, [], {}, use_dssp=False, bmrb=bmrb, use_reduce=False)
    return settings


@pytest.fixture(scope='module')
def client(release):
    patch = pytest.MonkeyPatch()
    patch.setattr(app_module, 'settings', release)
    patch.setattr(app_module, 'database', Database(release))
    yield TestClient(app_module.app)
    patch.undo()


def _sql(client, sql: str) -> list:
    response = client.post('/v1/sql', json={'sql': sql})
    assert response.status_code == 200, response.text
    return response.json()['rows']


def test_parsing():
    bmrb = parse_bmrb_links(json.dumps(_links()), 'test')
    assert bmrb.pdb_ids() == ['1UBQ', '4HHB', '1L2Y']
    assert bmrb.entities[('5387', '1')].comp_index_ids[:2] == [1, 2]
    with pytest.raises(ValueError):
        parse_bmrb_links('{"links": []}', 'test')


def test_alignment_ignores_overhangs():
    alignment = align('MGSSHHHHHHMQIFVKTLTGKTITLEV', 'MQIFVKTLTGKTITLEVEPSD')
    assert (alignment.n_aligned, alignment.n_identical, alignment.segments) == (17, 17, [(10, 0, 17)])


def test_entities(client):
    rows = _sql(client, "SELECT pdb_id, entity_id, description, length, n_chains, substr(sequence, 1, 4) "
                        "FROM entities ORDER BY pdb_id, entity_id")
    assert rows == [['1L2Y', '1', 'TC5b', 20, 1, 'NLYI'], ['1UBQ', '1', 'UBIQUITIN', 76, 1, 'MQIF'],
                    ['4HHB', '1', 'Hemoglobin subunit alpha', 141, 2, 'VLSP'],
                    ['4HHB', '2', 'Hemoglobin subunit beta', 146, 2, 'VHLT']]


def test_entity_map(client):
    rows = _sql(client, "SELECT entry_id, entity_id, pdb_id, pdb_entity_id, match_types, n_aligned, n_identical, "
                        "best FROM bmrb_entity_map ORDER BY entry_id, entity_id")
    assert rows == [
        ['5292', '1', '1L2Y', '1', ['exact'], 20, 20, True],
        ['5387', '1', '1UBQ', '1', ['exact'], 76, 76, True],
        ['90001', '1', '1UBQ', '1', ['author'], 76, 75, True],
        # Hemoglobin alpha and beta are homologous (45 % identical), but each pairs only with its best match
        ['90002', '1', '4HHB', '2', ['author'], 146, 146, True],
        ['90002', '2', '4HHB', '1', ['author'], 141, 141, True],
    ]


def test_residue_map(client):
    # Ubiquitin Phe4 is comp_index_id 14 behind the 10-residue tag, and 104 in the mutant's numbering
    rows = _sql(client, """
SELECT r.entry_id, r.comp_index_id, r.bmrb_comp_id, c.auth_asym_id, res.auth_seq_id, res.comp_id
  FROM bmrb_residue_map AS r
  JOIN chains AS c ON c.pdb_id = r.pdb_id AND c.entity_id = r.pdb_entity_id
  JOIN residues AS res ON res.pdb_id = c.pdb_id AND res.label_asym_id = c.label_asym_id
   AND res.label_seq_id = r.label_seq_id
 WHERE r.pdb_id = '1UBQ' AND res.auth_seq_id IN (4, 44) ORDER BY 1, 2""")
    assert rows == [['5387', 14, 'PHE', 'A', 4, 'PHE'], ['5387', 54, 'ILE', 'A', 44, 'ILE'],
                    ['90001', 104, 'PHE', 'A', 4, 'PHE'], ['90001', 144, 'ALA', 'A', 44, 'ILE']]
    assert _sql(client, "SELECT count(*) FILTER (WHERE NOT identical), count(*) FROM bmrb_residue_map "
                        "WHERE entry_id = '90001'") == [[1, 76]]
    # The tag isn't mapped
    assert _sql(client, "SELECT min(comp_index_id) FROM bmrb_residue_map WHERE entry_id = '5387'") == [[11]]


def test_bmrb_set_and_match_types(client):
    status = client.get('/v1/status').json()['release']
    assert status['sets']['bmrb']['chains_processed'] == 6  # 1UBQ A, 4HHB A-D, 1L2Y A
    assert status['bmrb_links'] == {'source': 'bmrb-links.json', 'links': 4, 'entities': 5}

    def residues(**scope):
        body = client.post('/v1/stats/exposure', json={'scope': {'set_name': 'bmrb', **scope},
                                                       'residues': ['TRP'], 'complete_only': False, 'group_by': []})
        assert body.status_code == 200, body.text
        return body.json()['groups'][0]['n_residues']

    # Trp: 1L2Y has one, 1UBQ none, hemoglobin alpha one and beta two in each of two copies
    assert residues() == 1  # exact links by default: 1UBQ and 1L2Y
    assert residues(bmrb_match_types=['author']) == 6  # 4HHB; 1UBQ has no Trp
    assert residues(bmrb_match_types=['exact', 'author']) == 7
    bad = client.post('/v1/stats/exposure', json={'scope': {'set_name': 'bmrb', 'bmrb_match_types': ['blast']}})
    assert bad.status_code == 422


def test_bmrb_endpoint(client):
    body = client.get('/v1/bmrb/90002', params={'match_types': ['author'], 'residues': 'true'}).json()
    assert [(m['entity_id'], m['pdb_entity_id'], m['pdb_entity_description'], m['chains'])
            for m in body['entity_map']] == [
        ('1', '2', 'Hemoglobin subunit beta', [{'label_asym_id': 'B', 'auth_asym_id': 'B'},
                                               {'label_asym_id': 'D', 'auth_asym_id': 'D'}]),
        ('2', '1', 'Hemoglobin subunit alpha', [{'label_asym_id': 'A', 'auth_asym_id': 'A'},
                                                {'label_asym_id': 'C', 'auth_asym_id': 'C'}])]
    assert len(body['residue_map']) == 146 + 141

    # Exact links only, by default
    assert client.get('/v1/bmrb/90002').json()['entity_map'] == []
    assert client.get('/v1/bmrb/123456').status_code == 404
    assert client.get('/v1/bmrb/5387', params={'match_types': ['nope']}).status_code == 400

    entry = client.get('/v1/entries/1UBQ', params={'include': ['rings']}).json()
    assert [(m['entry_id'], m['match_types']) for m in entry['bmrb_entity_map']] == [('5387', ['exact']),
                                                                                    ('90001', ['author'])]
    assert entry['chains'][0]['sets'] == ['bmrb', 'cluster30', 'cluster95']


def test_api_key_goes_with_the_links_request_only(monkeypatch):
    url = 'https://api.example.org/v2/mappings/bmrb/pdb/sequences'
    assert bmrb_request_headers(url, 'secret') == {'X-BMRB-API-Key': 'secret'}
    assert bmrb_request_headers(url, '') == {}
    assert bmrb_request_headers('/data/bmrb-links.json', 'secret') == {}
    assert bmrb_request_headers('http://localhost:9001/v2/mappings/bmrb/pdb/sequences', 'secret')
    with pytest.raises(ValueError):
        bmrb_request_headers('http://api.example.org/v2/mappings/bmrb/pdb/sequences', 'secret')

    sent = {}

    class Response:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return b'{}'

    def urlopen(request, timeout):
        sent.update(request.header_items())
        return Response()

    monkeypatch.setattr('urllib.request.urlopen', urlopen)
    assert read_source(url, bmrb_request_headers(url, 'secret')) == ('{}', url)
    assert sent['X-bmrb-api-key'] == 'secret' and sent['User-agent'] == 'reboxitory'
