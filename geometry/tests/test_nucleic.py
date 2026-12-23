""" Nucleic acids (stages/nucleic.py): the first five models of 2ERR (the Fox-1 RRM with UGCAUGU) for
what stacks on and hydrogen bonds to the bases in each model, 1AAY (Zif268 with DNA) for base pairs
and a known protein-DNA contact; and entries without protein: 2KOC (the cUUCGg hairpin, five models)
and 1EHZ (yeast tRNA-Phe, X-ray, with modified nucleotides and metal ions). """

import collections
import functools
from pathlib import Path

import numpy as np
import pytest

from reboxitory import structure
from reboxitory.stages import nucleic

DATA = Path(__file__).parent / 'data'


@functools.lru_cache(maxsize=None)
def entry(pdb_id: str) -> dict:
    path = DATA / 'nucleic' / ('%s.cif.gz' % pdb_id)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(structure, 'entry_stages', lambda: [nucleic.STAGE])
        return structure.process_entry(pdb_id, path if path.exists() else DATA / path.name, None, None)


def models(rows, *keys) -> dict:
    """ {values of keys: the number of models they are in} """

    found = collections.defaultdict(set)
    for row in rows:
        found[tuple(row[k] for k in keys)].add(row['model'])
    return {key: len(value) for key, value in found.items()}


def stacks(pdb_id: str, **where) -> list:
    return [r for r in entry(pdb_id)['base_stacking'] if r['distance'] <= 5.0 and r['angle'] <= 30 and r['offset'] <= 2.5
            and all(r[k] == v for k, v in where.items())]


def hbonds(pdb_id: str, **where) -> list:
    return [r for r in entry(pdb_id)['nucleic_hbonds'] if r['distance'] <= 3.5
            and (r['angle'] is None or r['angle'] >= 120) and all(r[k] == v for k, v in where.items())]


def test_columns():
    for name, table in nucleic.TABLES.items():
        names = {c[0] for c in table['columns']}
        assert entry('2ERR')[name]
        for row in entry('2ERR')[name]:
            assert set(row) == names


def test_chains():
    chain, = entry('2ERR')['nucleic_chains']
    assert (chain['polymer_type'], chain['sequence'], chain['n_residues']) == ('RNA', 'UGCAUGU', 7)
    assert [c['polymer_type'] for c in entry('1AAY')['nucleic_chains']] == ['DNA', 'DNA']
    assert [c['sequence'] for c in entry('1AAY')['nucleic_chains']] == ['AGCGTGGGCGT', 'TACGCCCACGC']


def test_protein_without_nucleic_acid():
    assert all(entry('1UBQ')[name] == [] for name in nucleic.TABLES)


def test_side_chains_stacked_on_bases():
    """ Phe126, His120 and Phe160 of the Fox-1 RRM stack on bases of the RNA in every model. """

    seen = models(stacks('2ERR', b_kind='protein'), 'b_comp_id', 'b_auth_seq_id', 'a_comp_id', 'a_auth_seq_id')
    assert seen[('PHE', 126, 'G', 198)] == seen[('HIS', 120, 'U', 201)] == seen[('PHE', 160, 'G', 202)] == 5
    assert seen[('ARG', 184, 'G', 198)] == 4  # a guanidinium
    assert not any(r['mirror'] for r in entry('2ERR')['base_stacking'] if r['b_kind'] == 'protein')


def test_measures():
    for row in entry('2ERR')['base_stacking']:
        assert row['distance'] <= 6.0 and 0 <= row['angle'] <= 90 and row['offset'] <= row['offset_max'] + 1e-9
        assert row['height'] ** 2 + row['offset'] ** 2 == pytest.approx(row['distance'] ** 2)


def test_protein_rna_hydrogen_bonds():
    seen = models(hbonds('2ERR', b_kind='protein'), 'b_comp_id', 'b_auth_seq_id', 'b_atom', 'a_comp_id', 'a_auth_seq_id',
                  'a_atom', 'a_role')
    assert seen[('ILE', 124, 'O', 'G', 198, 'N1', 'donor')] == 5
    assert seen[('ILE', 124, 'O', 'G', 198, 'N2', 'donor')] == 5
    assert seen[('THR', 192, 'N', 'U', 201, 'O2', 'acceptor')] == 5
    assert seen[('ARG', 118, 'NE', 'G', 202, 'O6', 'acceptor')] == 5


def test_base_pairs():
    """ Zif268's site: 10 Watson-Crick pairs, each from both sides, and Arg174 on a guanine. """

    pairs = hbonds('1AAY', b_kind='nucleic', a_part='base', b_part='base', mirror=False)
    gc = [r for r in pairs if (r['a_comp_id'], r['a_atom'], r['b_comp_id'], r['b_atom']) == ('DG', 'N1', 'DC', 'N3')]
    at = [r for r in pairs if (r['a_comp_id'], r['a_atom'], r['b_comp_id'], r['b_atom']) == ('DT', 'N3', 'DA', 'N1')]
    assert (len(gc), len(at)) == (8, 2)
    assert all(r['angle'] > 150 and r['h_distance'] < 2.3 and r['h_atom'] == 'H1' and r['interchain'] for r in gc)
    mirrors = hbonds('1AAY', a_comp_id='DC', a_atom='N3', b_comp_id='DG', b_atom='N1', a_role='acceptor')
    assert len(mirrors) == 8 and all(r['mirror'] for r in mirrors)
    arg = {(r['b_atom'], r['a_atom']) for r in hbonds('1AAY', b_comp_id='ARG', b_auth_seq_id=174, a_comp_id='DG')}
    assert {('NH1', 'N7'), ('NH2', 'O6')} <= arg
    # Neighbours in a strand stack; the two bases of a pair are coplanar and side by side, so have no row
    steps = [r for r in stacks('1AAY', b_kind='nucleic', mirror=False) if r['seq_sep'] is not None]
    assert steps and all(abs(r['seq_sep']) == 1 for r in steps)


def test_base_hydrogens():
    """ The placed base hydrogens are where the depositors put theirs in 2ERR, to 0.25 Å (the two
    hydrogens of an amino group are 1.7 Å apart, so none is swapped). """

    import gemmi

    st = gemmi.read_structure(str(DATA / 'nucleic' / '2ERR.cif.gz'))
    st.setup_entities()
    checked = collections.Counter()
    for chain in st[0]:
        for res in chain:
            donors = nucleic.BASE_DONORS.get(res.name, {})
            residue = structure.Residue(None, None, None, None, '', res.name,
                                        {a.name: np.array(a.pos.tolist()) for a in res}, None)
            for atom, placements in donors.items():
                for name, h in nucleic._place(residue, atom, placements):
                    assert np.linalg.norm(h - residue.atoms[name]) < 0.25, (res.name, name)
                    checked[name] += 1
    assert checked['H1'] and checked['H3'] and checked['H61'] and checked['H41'] and checked['H21']


def test_modified_nucleotides():
    """ A pseudouridine-like ring is found by its atom names; a puckered one (dihydrouridine) is not flat. """

    angles = np.radians(np.arange(0, 360, 60))
    flat = np.stack([1.39 * np.cos(angles), 1.39 * np.sin(angles), np.zeros(6)], axis=1)
    names = ('N1', 'C2', 'N3', 'C4', 'C5', 'C6')
    residue = structure.Residue('A', 1, 'A', 1, '', 'PSU', dict(zip(names, flat)), None)
    assert [name for name, _ in nucleic.nucleotide_rings(residue)] == ['URA']
    residue.name = 'XYZ'
    assert [name for name, _ in nucleic.nucleotide_rings(residue)] == ['PYR']
    residue.atoms['C6'] = residue.atoms['C6'] + np.array([0, 0, 0.7])
    assert nucleic.nucleotide_rings(residue) == []


def test_rna_hairpin_without_protein():
    """ 2KOC: the stem's five Watson-Crick pairs, and the loop's U6-G9 pair (U O2 with G N1 and N2), in every model. """

    result = entry('2KOC')
    assert (result['entry']['status'], result['entry']['n_protein_chains'], result['entry']['n_nucleic_chains'],
            result['entry']['n_models_used']) == ('ok', 0, 1, 5)
    assert all(result[table] == [] for table in ('chains', 'entities', 'residues', 'rings', 'donors', 'contacts',
                                                 'ring_protons'))
    seen = models(hbonds('2KOC', b_kind='nucleic', a_part='base', b_part='base'), 'a_auth_seq_id', 'a_atom',
                  'b_auth_seq_id', 'b_atom')
    for g, c in ((1, 14), (2, 13), (10, 5), (12, 3)):
        assert seen[(g, 'N1', c, 'N3')] == 5, (g, c)
    assert seen[(11, 'N3', 4, 'N1')] == 5  # U-A
    assert seen[(9, 'N1', 6, 'O2')] == 5


def test_trna():
    """ 1EHZ: the modified nucleotides keep their parents' letters and rings (dihydrouridine has no aromatic
    ring), and the other stages take an entry without protein. """

    path = DATA / 'nucleic' / '1EHZ.cif.gz'
    result = structure.process_entry('1EHZ', path, None, None)
    chain, = result['nucleic_chains']
    assert chain['length'] == chain['n_residues'] == 76 and 'PSU' in chain['comp_ids']
    rings = {(r['a_comp_id'], r['a_ring']) for r in result['base_stacking']}
    assert ('PSU', 'URA') in rings and ('2MG', 'GUA6') in rings
    assert not any(comp_id == 'H2U' for comp_id, _ in rings)
    assert any(r['a_comp_id'] == '2MG' and r['ambiguity'] == 'by_element' for r in result['nucleic_hbonds'])
    # Metals near RNA are in the RNA's assembly
    assert {r['assembly_id'] for r in result['metal_coordination']} == {'1'}
    assert result['interactions'] == []


def test_phosphate_traces_are_skipped(tmp_path):
    import gemmi

    st = gemmi.read_structure(str(DATA / 'nucleic' / '2KOC.cif.gz'))
    for model in st:
        for chain in model:
            for residue in chain:
                for i in reversed(range(len(residue))):
                    if residue[i].name != 'P':
                        del residue[i]
    path = tmp_path / 'trace.cif'
    st.make_mmcif_document().write_file(str(path))
    with pytest.raises(structure.NothingToProcess, match='Only phosphorus'):
        structure.process_entry('2KOC', path, None, None)
