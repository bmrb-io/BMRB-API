""" The file's recorded links (stages/covalent_links.py): every _struct_conn record, both partners
resolved, with the model-1 and the file's distance. """

import functools
from pathlib import Path

import pytest

from reboxitory import structure
from reboxitory.stages import covalent_links

DATA = Path(__file__).parent / 'data'
BC = DATA / 'bc-interactions'


@functools.lru_cache(maxsize=None)
def links(pdb_id: str) -> list[dict]:
    path = DATA / ('%s.cif.gz' % pdb_id)
    if not path.exists():
        path = BC / ('%s.cif.gz' % pdb_id)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(structure, 'entry_stages', lambda: [covalent_links.STAGE])
        return structure.process_entry(pdb_id, path, None, None)['covalent_links']


def test_enabled():
    assert covalent_links.STAGE.enabled


def test_no_records():
    assert links('1UBQ') == []


def test_heme_iron():
    """ Hemoglobin: each proximal His NE2 to its heme's iron; the heme is a non-polymer residue,
    resolved by its author number. """

    rows = links('4HHB')
    assert len(rows) == 4 and {r['conn_type'] for r in rows} == {'metalc'}
    row = next(r for r in rows if r['link_id'] == 'metalc1')
    assert (row['p1_comp_id'], row['p1_label_asym_id'], row['p1_label_seq_id'], row['p1_atom'], row['p1_element'],
            row['p1_kind']) == ('HIS', 'A', 87, 'NE2', 'N', 'protein')
    assert (row['p2_comp_id'], row['p2_label_asym_id'], row['p2_label_seq_id'], row['p2_auth_seq_id'], row['p2_atom'],
            row['p2_element'], row['p2_kind']) == ('HEM', 'E', None, 142, 'FE', 'Fe', 'ligand')
    for r in rows:
        assert r['distance'] == pytest.approx(r['file_distance'], abs=0.002)


def test_metal_ion():
    """ Rubredoxin: four Cys SG to an iron ion (a "metal" partner). """

    rows = links('1IRO')
    assert sorted(r['p1_label_seq_id'] for r in rows) == [6, 9, 39, 42]
    assert {(r['p1_atom'], r['p2_comp_id'], r['p2_element'], r['p2_kind'], r['p2_symmetry']) for r in rows} == \
        {('SG', 'FE', 'Fe', 'metal', '1_555')}
    assert all(2.2 < r['distance'] < 2.3 for r in rows)


def test_disulfides():
    rows = links('5PTI')
    assert sorted((r['p1_label_seq_id'], r['p2_label_seq_id']) for r in rows) == [(5, 55), (14, 38), (30, 51)]
    assert {r['conn_type'] for r in rows} == {'disulf'}
    assert all(r['distance'] == pytest.approx(r['file_distance'], abs=0.002) for r in rows)


def test_covalent_peptide():
    """ 8PAY: a peptide (chain B, with non-standard residues) covalently bound to His NE2 of the clamp;
    the file also records the peptide's own links to its non-standard residues. """

    rows = links('8PAY')
    his = next(r for r in rows if r['p1_comp_id'] == 'HIS')
    assert (his['conn_type'], his['p1_atom'], his['p2_comp_id'], his['p2_atom'], his['p2_kind']) == \
        ('covale', 'NE2', 'LV8', 'CE', 'protein')
    assert his['distance'] == pytest.approx(1.445, abs=0.002)
    assert len(rows) == 5


def test_lactam():
    """ 6OBW, an NMR structure whose single record is written as key-value pairs (not a loop). """

    rows = links('6OBW')
    assert [(r['p1_comp_id'], r['p1_atom'], r['p2_comp_id'], r['p2_atom']) for r in rows] == \
        [('LYS', 'CE', 'ASN', 'ND2')]
    assert rows[0]['distance'] == pytest.approx(rows[0]['file_distance'], abs=0.002)
