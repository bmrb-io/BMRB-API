""" stages/ensembles.py: superposition, order parameters, and the three tables on NMR ensembles
(1L2Y, 38 models; 1D3Z, ubiquitin, 10 models) and single-model entries (1UBQ, 4HHB). """

import numpy as np
import pytest

from fake_reduce import DATA, process
from reboxitory.stages import ensembles

D3Z = DATA / 'g-ensembles' / '1D3Z.cif.gz'


def _rotation(seed: int) -> np.ndarray:
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    return q if np.linalg.det(q) > 0 else -q


def test_superpose_recovers_a_rotation():
    rng = np.random.default_rng(1)
    target = rng.normal(size=(20, 3)) * 5
    mobile = np.stack([target @ _rotation(s).T + rng.normal(size=3) for s in range(4)])
    assert np.allclose(ensembles.superposed_rmsd(mobile, target), 0, atol=1e-9)
    # A mirror image is not superposable by a proper rotation
    assert ensembles.superposed_rmsd((target * [1, 1, -1])[None], target)[0] > 1


def _y2(theta: np.ndarray, phi: np.ndarray) -> list:
    """ The normalized second-order spherical harmonics, as Lange et al. (2008, supplement) write them. """

    c, s = np.cos(theta), np.sin(theta)
    y = {0: np.sqrt(5 / (16 * np.pi)) * (3 * c ** 2 - 1)}
    for m in (1, -1):
        y[m] = -m * np.sqrt(15 / (8 * np.pi)) * np.exp(1j * m * phi) * c * s
    for m in (2, -2):
        y[m] = np.sqrt(15 / (32 * np.pi)) * np.exp(1j * m * phi) * s ** 2
    return list(y.values())


@pytest.mark.parametrize('spread', [0.05, 0.5, 3.0])
def test_s2_matches_the_spherical_harmonic_form(spread):
    """ S² = 4π/5 Σ_M <Y2M><Y2M*> (Lange et al. 2008) equals (3/2) Σ_ij <u_i u_j>² - 1/2. """

    rng = np.random.default_rng(7)
    u = ensembles._unit(np.array([0.3, -0.2, 0.9]) + spread * rng.normal(size=(25, 3)))
    theta, phi = np.arccos(u[:, 2]), np.arctan2(u[:, 1], u[:, 0])
    lange = 4 * np.pi / 5 * sum(abs(y.mean()) ** 2 for y in _y2(theta, phi))
    assert ensembles.ensemble_s2(u) == pytest.approx(lange, abs=1e-12)


def test_s2_limits():
    assert ensembles.ensemble_s2(np.tile([0.0, 0.6, 0.8], (10, 1))) == pytest.approx(1)
    # Random orientations: about 1/N, not 0
    rng = np.random.default_rng(3)
    values = [ensembles.ensemble_s2(ensembles._unit(rng.normal(size=(20, 3)))) for _ in range(300)]
    assert np.mean(values) == pytest.approx(1 / 20, abs=0.01)


def test_s2_over_distinct_pairs():
    """ Against the mean of P2(u_m . u_n) over pairs of different models, computed directly. """

    rng = np.random.default_rng(11)
    for n, spread in ((5, 0.3), (20, 1.0), (10, 0.05)):
        u = ensembles._unit(np.array([0.1, 0.7, -0.4]) + spread * rng.normal(size=(n, 3)))
        cos = u @ u.T
        p2 = 1.5 * cos ** 2 - 0.5
        direct = (p2.sum() - n) / (n * (n - 1))
        assert ensembles.distinct_pairs_s2(ensembles.ensemble_s2(u), n) == pytest.approx(direct, abs=1e-12)
    # Random orientations: about 0 whatever the number of models
    values = [ensembles.distinct_pairs_s2(ensembles.ensemble_s2(ensembles._unit(rng.normal(size=(20, 3)))), 20)
              for _ in range(300)]
    assert np.mean(values) == pytest.approx(0, abs=0.01)


def test_angular_order():
    angles = np.array([[60.0, 0.0, 10.0], [60.0, 180.0, np.nan], [60.0, 90.0, np.nan]])
    s = ensembles.angular_order(angles)
    assert s[0] == pytest.approx(1)
    assert s[1] == pytest.approx(1 / 3)  # 0°, 180°, 90°: |1 - 1 + i| / 3
    assert np.isnan(s[2])  # one model only


@pytest.fixture(scope='module')
def ubiquitin():
    patch = pytest.MonkeyPatch()
    rows = process(patch, D3Z, ensembles.STAGE)
    patch.undo()
    return rows


def test_ubiquitin_ensemble(ubiquitin):
    residues = {r['label_seq_id']: r for r in ubiquitin['ensemble_residues']}
    assert len(residues) == 76 and all(r['n_models'] == 10 for r in residues.values())
    # The C-terminal tail (Leu73-Gly76) is disordered, the rest well defined: the fit leaves the tail out
    #  (as Lange et al. 2008 fitted residues 1-70)
    assert [n for n, r in residues.items() if not r['in_core']] == [1, 73, 74, 75, 76]
    assert residues[1]['s_phi'] is None and residues[76]['s_psi'] is None
    assert max(r['rmsf_ca'] for r in residues.values() if r['in_core']) < 0.5
    assert residues[76]['rmsf_ca'] > 3
    # Fitting on every CA spreads the tail's disorder over the core
    assert residues[30]['rmsf_ca_all'] > residues[30]['rmsf_ca']
    assert residues[75]['rmsf_sidechain'] is None and residues[75]['n_sidechain_atoms'] == 0
    assert residues[4]['n_sidechain_atoms'] == 7  # Phe: CB, CG, CD1, CD2, CE1, CE2, CZ


def test_ubiquitin_bond_order(ubiquitin):
    vectors = {(r['label_seq_id'], r['vector']): r for r in ubiquitin['bond_order']}
    kinds = {}
    for r in ubiquitin['bond_order']:
        kinds.setdefault(r['kind'], []).append(r)
        assert 0 <= r['s2'] <= 1 + 1e-6 and r['n_models'] == 10
        assert r['s2_distinct'] == pytest.approx((10 * r['s2'] - 1) / 9) and r['s2_distinct'] <= r['s2'] + 1e-9
    # N-H: not Met1 (no previous residue), not Pro19, Pro37, Pro38
    assert len(kinds['N-H']) == 72 and (19, 'N-H') not in vectors
    # CA-HA: every residue but the six Gly (10, 35, 47, 53, 75, 76)
    assert len(kinds['CA-HA']) == 70
    assert {v for (_, v) in vectors if v not in ('N-H', 'CA-HA', 'CA-CB')} == {'CB-CG1', 'CB-CG2', 'CG-CD1', 'CG-CD2',
                                                                              'CG1-CD1', 'SD-CE'}
    assert vectors[(30, 'N-H')]['s2'] > 0.99 and vectors[(76, 'N-H')]['s2'] < 0.3
    assert vectors[(23, 'CB-CG2')]['kind'] == 'methyl' and vectors[(46, 'CA-CB')]['kind'] == 'methyl'  # Ile23, Ala46


def test_backbone(ubiquitin):
    rows = ubiquitin['backbone']
    assert len(rows) == 76 * 10 and {r['model'] for r in rows} == set(range(1, 11))
    first = next(r for r in rows if r['model'] == 1 and r['label_seq_id'] == 1)
    # Met1 of 1D3Z model 1 as deposited
    assert (first['ca_x'], first['ca_y'], first['ca_z']) == pytest.approx((51.653, -89.304, 8.833), abs=1e-3)


def test_trp_cage(monkeypatch):
    rows = process(monkeypatch, DATA / '1L2Y.cif.gz', ensembles.STAGE)
    residues = rows['ensemble_residues']
    assert len(residues) == 20 and all(r['n_models'] == 38 for r in residues)
    assert sum(r['in_core'] for r in residues) >= 10
    assert len(rows['backbone']) == 20 * 38
    assert [r['vector'] for r in rows['bond_order'] if r['comp_id'] == 'TRP' and r['kind'] == 'sidechain N-H'] == \
        ['NE1-HE1']


@pytest.mark.parametrize('pdb_id, n_residues', [('1UBQ', 76), ('4HHB', 574)])
def test_single_model(monkeypatch, pdb_id, n_residues):
    rows = process(monkeypatch, DATA / ('%s.cif.gz' % pdb_id), ensembles.STAGE)
    assert rows['ensemble_residues'] == [] and rows['bond_order'] == []
    assert len(rows['backbone']) == n_residues and {r['model'] for r in rows['backbone']} == {1}
    assert all(r['n_x'] is not None and r['c_x'] is not None for r in rows['backbone'])


def test_same_with_reduce(monkeypatch, ubiquitin):
    """ With Reduce (here its stand-in: the deposited hydrogens) the rows are the same: every vector
    comes from the deposited heavy atoms, before any flip Reduce makes in one model and not another. """

    def flip_asn25_in_model_2(structure):
        for chain in structure[1]:
            for residue in chain:
                if residue.seqid.num == 25:
                    od1, nd2 = residue['OD1'][0], residue['ND2'][0]
                    od1.pos, nd2.pos = nd2.pos, od1.pos

    rows = process(monkeypatch, D3Z, ensembles.STAGE, reduce=True, move=flip_asn25_in_model_2)
    assert rows['entry']['hydrogens'] == 'reduce'
    for table in ('ensemble_residues', 'bond_order', 'backbone'):
        assert rows[table] == ubiquitin[table], table
