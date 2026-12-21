""" proton_terms (stages/proton_terms.py) and the calibrations (stages/calibrations.py).

Without Reduce the pipeline builds only N-H and aromatic C-H hydrogens, so the path that takes
every hydrogen (as with Reduce) is tested on 1L2Y with the hydrogens its depositors gave it; the
end-to-end Reduce test skips when Reduce isn't installed.
"""

import json
import shutil
from collections import defaultdict
from pathlib import Path

import duckdb
import gemmi
import numpy as np
import pytest

from reboxitory import structure
from reboxitory.config import Settings
from reboxitory.hydrogens import haigh_mallion_g, reduce_version
from reboxitory.ingest import build_release, process_entries
from reboxitory.sets import parse_id_list
from reboxitory.stages import calibrations, proton_terms

DATA = Path(__file__).parent / 'data'
KEY = ('model', 'label_asym_id', 'label_seq_id', 'atom')


@pytest.fixture(scope='module')
def entries():
    return {pdb_id: structure.process_entry(pdb_id, DATA / ('%s.cif.gz' % pdb_id), None, None)
            for pdb_id in ('1L2Y', '1UBQ', '4HHB')}


@pytest.fixture(scope='module')
def deposited():
    """ 1L2Y model 1 with its deposited hydrogens, standing in for Reduce's: every hydrogen. """

    st = gemmi.read_structure(str(DATA / '1L2Y.cif.gz'))
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_ligands_and_waters()
    st.remove_empty_chains()
    chains = structure.collect_chains(st, 0)
    return st, chains, proton_terms.model_rows('1L2Y', 1, st, chains, built=False)


def test_charges_file():
    data = json.loads(proton_terms.CHARGES_FILE.read_text())
    assert 'Maier' in data['source_info']['reference'] and len(data['source_sha256']) == 64
    licence = proton_terms.CHARGES_FILE.with_suffix('.LICENSE').read_text()
    assert 'MIT License' in licence and 'Maier' in licence
    nets = {'ALA': 0, 'GLY': 0, 'LYS': 1, 'ARG': 1, 'ASP': -1, 'GLU': -1, 'HIE': 0, 'HID': 0, 'HIP': 1, 'CYX': 0,
            'NALA': 1, 'NPRO': 1, 'CALA': -1, 'CLYS': 0}
    templates = proton_terms.templates()
    for name, net in nets.items():
        assert sum(templates[name]['charges'].values()) == pytest.approx(net, abs=1e-3), name
    for name, entry in templates.items():
        hydrogens = {a for a in entry['charges'] if a.startswith('H')}
        assert set(entry['bonded']) == hydrogens, name
        assert all(heavy in entry['charges'] for heavy in entry['bonded'].values()), name


def test_units():
    # 1 e/Å^2 in statvolt/cm: 4.80320471e-10 statC / (1e-8 cm)^2
    assert proton_terms.ESU_PER_E_A2 == pytest.approx(4.80320471e6, rel=1e-8)


def test_aromatic_protons_match_ring_protons(entries):
    """ The ring-current columns are ring_protons' for the protons both tables have, in every model. """

    for pdb_id, rows in entries.items():
        terms = {tuple(r[k] for k in KEY): r for r in rows['proton_terms']}
        assert rows['ring_protons']
        for ring_row in rows['ring_protons']:
            row = terms[tuple(ring_row[k] for k in KEY)]
            assert row['n_rings'] == ring_row['n_rings']
            assert row['d_nearest_ring'] == pytest.approx(ring_row['d_nearest_ring'], abs=1e-9) \
                if ring_row['d_nearest_ring'] is not None else row['d_nearest_ring'] is None
            for column in proton_terms.G_COLUMNS:
                assert row[column] == pytest.approx(ring_row[column], abs=1e-9), (pdb_id, column)


def test_built_hydrogens(entries):
    """ Without Reduce: N-H and aromatic C-H only, every model; Lys NH3+ averaged. """

    rows = entries['1L2Y']['proton_terms']
    assert {r['model'] for r in rows} == set(range(1, 39))
    assert {r['proton_kind'] for r in rows} == {'amide', 'other'}
    assert {r['bond'] for r in rows} == {'N-H', 'C-H'}
    assert all(r['heavy_atom'][0] == 'C' for r in rows if r['bond'] == 'C-H')
    model1 = [r for r in rows if r['model'] == 1]
    # Trp-cage: 19 backbone N-H (not residue 1, and Pro12, Pro17, Pro18, Pro19 have none)
    assert sum(r['proton_kind'] == 'amide' for r in model1) == 15
    lys = [r for r in model1 if r['comp_id'] == 'LYS' and r['heavy_atom'] == 'NZ']
    assert len(lys) == 3 and all(r['group_averaged'] for r in lys)
    assert len({(r['e_bond'], r['g_trp6_assembly']) for r in lys}) == 1


def test_every_hydrogen(deposited):
    """ With every hydrogen (as with Reduce): HA, methyls and NH3+ groups averaged, kinds. """

    st, chains, rows = deposited
    by_atom = {(r['label_seq_id'], r['atom']): r for r in rows}
    assert by_atom[(1, 'HA')]['proton_kind'] == 'alpha' and by_atom[(10, 'HA2')]['proton_kind'] == 'alpha'
    assert by_atom[(2, 'H')]['proton_kind'] == 'amide' and by_atom[(1, 'H1')]['proton_kind'] == 'other'
    assert by_atom[(3, 'HH')]['bond'] == 'O-H'
    groups = defaultdict(list)
    for r in rows:
        if r['group_averaged']:
            groups[(r['label_seq_id'], r['heavy_atom'])].append(r)
    # Leu2 CD1/CD2, Ile4 CG2/CD1, Leu7 CD1/CD2, Lys8 NZ, the N-terminal N, ...
    assert (2, 'CD1') in groups and (4, 'CG2') in groups and (8, 'NZ') in groups and (1, 'N') in groups
    for members in groups.values():
        assert len(members) == 3
        assert len({(m['e_bond'], m['g_trp6_assembly'], m['e_sq']) for m in members}) == 1
    assert not by_atom[(1, 'HB2')]['group_averaged']
    # Every atom of every residue has a charge template entry (deposited names are AMBER's)
    for chain in chains:
        for residue in chain.residues:
            template = proton_terms.residue_template(residue, residue.previous is None and residue.label_seq == 1,
                                                     residue.next is None and residue.has('OXT'), False)
            assert set(residue.atoms) <= set(proton_terms.templates()[template]['charges']), residue.name
    assert proton_terms.residue_template(chains[0].residues[0], True, False, False) == 'NASN'
    assert proton_terms.residue_template(chains[0].residues[-1], False, True, False) == 'CSER'


def test_field_by_brute_force(deposited):
    """ The field, summed pair by pair in plain Python: own residue left out, i-1 and i+1 apart. """

    st, chains, rows = deposited
    chain = proton_terms.ChainData(chains[0], False, 20, np.zeros((0, 3)))
    by_atom = {(r['label_seq_id'], r['atom']): r for r in rows}
    for i in range(len(chain.p_res)):
        residue = chains[0].residues[chain.p_res[i]]
        row = by_atom[(residue.label_seq, chain.p_name[i])]
        if row['group_averaged']:
            continue
        h, x = chain.p_h[i], chain.p_x[i]
        u = (h - x) / np.linalg.norm(h - x)
        far, near = np.zeros(3), np.zeros(3)
        for j in range(len(chain.q)):
            r = h - chain.q_xyz[j]
            d = np.linalg.norm(r)
            if chain.q_res[j] == chain.p_res[i] or d > proton_terms.FIELD_CUTOFF:
                continue
            if abs(int(chain.q_res[j]) - int(chain.p_res[i])) == 1:
                near += chain.q[j] * r / d ** 3
            else:
                far += chain.q[j] * r / d ** 3
        scale = proton_terms.ESU_PER_E_A2
        assert row['e_bond'] == pytest.approx(far @ u * scale, rel=1e-6, abs=1e-3)
        assert row['e_bond_neighbors'] == pytest.approx(near @ u * scale, rel=1e-6, abs=1e-3)
        assert row['e_sq'] == pytest.approx(far @ far * scale ** 2, rel=1e-6)
        assert row['e_sq_with_neighbors'] == pytest.approx((far + near) @ (far + near) * scale ** 2, rel=1e-6)


# Atoms within two bonds of a proton (itself, its heavy atom, that atom's other neighbours), by hand
_WITHIN_TWO_BONDS = {
    (6, 'HB2'): {'HB2', 'CB', 'CA', 'CG', 'HB3'},
    (6, 'HE1'): {'HE1', 'NE1', 'CD1', 'CE2'},
    (6, 'HA'): {'HA', 'CA', 'N', 'C', 'CB'},
    (6, 'H'): {'H', 'N', 'CA'},
    (3, 'HH'): {'HH', 'OH', 'CZ'},
}


def test_own_residue_terms(deposited):
    """ Trp6 and Tyr3 of the Trp-cage: the own residue's field from its charges beyond two bonds, in
    plain Python with the excluded atoms written out by hand, and the own rings' Haigh-Mallion
    factors; neither is in the other columns. """

    from reboxitory.structure import residue_rings

    st, chains, rows = deposited
    by_atom = {(r['label_seq_id'], r['atom']): r for r in rows}
    residues = {r.label_seq: r for r in chains[0].residues}
    for (seq, atom), excluded in _WITHIN_TWO_BONDS.items():
        residue, row = residues[seq], by_atom[(seq, atom)]
        charges = proton_terms.residue_charge_map(residue, proton_terms.residue_template(residue, False, False, False))
        h = np.array(residue.atoms[atom], dtype=float)
        heavy = row['heavy_atom']
        u = (h - residue.atoms[heavy]) / np.linalg.norm(h - residue.atoms[heavy])
        field = np.zeros(3)
        for name, q in charges.items():
            if name not in excluded:
                r = h - residue.atoms[name]
                field += q * r / np.linalg.norm(r) ** 3
        assert row['e_bond_own'] == pytest.approx(field @ u * proton_terms.ESU_PER_E_A2, rel=1e-6, abs=1e-3), atom
        own = {ring['ring_name']: haigh_mallion_g(h[None], ring['cycle'])[0] for ring in residue_rings(residue)}
        for kind in ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS'):
            assert row['g_%s_own' % kind.lower()] == pytest.approx(own.get(kind, 0.0), abs=1e-9)
    # A ring's own protons sit in its plane, outside it: deshielded (G < 0); Trp's HB2 sees its rings too
    assert by_atom[(6, 'HZ2')]['g_trp6_own'] < 0 and by_atom[(3, 'HD1')]['g_tyr_own'] < 0
    assert by_atom[(6, 'HB2')]['g_trp5_own'] != 0
    # Other residues have none
    assert all(by_atom[(2, a)]['g_trp6_own'] == 0 for a in ('H', 'HA'))


def test_hydrogen_bonds_and_field_sign(entries):
    """ 4HHB is mostly helix: many amide H bond to O(i-4) (and the field along a hydrogen-bonded
    N-H points from N to H, towards the acceptor's negative charge: e_bond > 0, deshielding). """

    rows = [r for r in entries['4HHB']['proton_terms'] if r['proton_kind'] == 'amide']
    bonded = [r for r in rows if r['d_hb'] is not None and r['d_hb'] < 2.5]
    assert sum(r['hb_seq_sep'] == -4 for r in bonded) > 0.4 * len(bonded) > 100
    assert all(r['angle_xha'] >= proton_terms.HBOND_MIN_ANGLE for r in bonded)
    assert all(r['hb_acceptor'].split(':')[2] in proton_terms.ACCEPTOR_BASE for r in bonded)
    free = [r for r in rows if r['d_hb'] is None]
    assert np.mean([r['e_bond'] for r in bonded]) > 0
    assert np.mean([r['e_bond'] for r in bonded]) > np.mean([r['e_bond'] for r in free])
    # 4HHB's assembly is the tetramer: some acceptors are in other chains
    assert any(r['hb_interchain'] for r in entries['4HHB']['proton_terms'])


def test_calibration_sign():
    """ A proton over a benzene ring is shielded under every calibration. """

    angles = np.radians(np.arange(6) * 60.0)
    ring = np.stack([1.39 * np.cos(angles), 1.39 * np.sin(angles), np.zeros(6)], axis=1)
    g = haigh_mallion_g(np.array([[0.0, 0.0, 3.0], [0.0, 0.0, -3.0], [4.0, 0.0, 0.0]]), ring)
    assert g[0] > 0 and g[1] == pytest.approx(g[0]) and g[2] < 0
    rows = calibrations.ring_rows()
    assert {r['calibration'] for r in rows} == {'case1995', 'shiftx2003', 'christensen2010', 'ring_size',
                                                'crosswright1985'}
    for r in rows:
        delta = r['sign'] * r['b'] * r['intensity'] * g[0]
        assert -4.0 < delta < -0.1, r
    # Each calibration has every proton kind and ring once (protein rings in three sets, the bases in case1995,
    #  ligand rings in ring_size, porphyrins in crosswright1985); one default
    assert len({(r['calibration'], r['proton_kind'], r['ring_name']) for r in rows}) == len(rows) == 45 + 21 + 6 + 6
    assert {r['calibration'] for r in rows if r['is_default']} == {calibrations.DEFAULT_RING_CURRENT}
    case = {r['ring_name']: r for r in rows if r['calibration'] == 'case1995' and r['proton_kind'] == 'alpha'}
    assert case['PHE']['intensity'] == 1.46 and case['PHE']['b'] == 5.455
    # Case 1995 Table 3, Haigh-Mallion column, checked against the page
    assert {ring: (case[ring]['intensity'], case[ring]['intensity_sd'])
            for ring in ('GUA5', 'GUA6', 'ADE5', 'ADE6', 'CYT', 'THY', 'URA')} == {
        'GUA5': (1.00, 0.13), 'GUA6': (0.51, 0.07), 'ADE5': (1.14, 0.05), 'ADE6': (0.90, 0.04),
        'CYT': (0.37, 0.07), 'THY': (0.35, 0.09), 'URA': (0.30, 0.07)}
    assert all(r['verification'] in ('publication', 'source code', 'secondary') for r in rows
               if r['calibration'] != 'ring_size')
    assert {r['verification'] for r in rows if r['calibration'] == 'ring_size'} == {'approximation'}
    # Cross & Wright 1985 Table 4, Haigh-Mallion row, checked against the page
    heme = {r['ring_name']: (r['intensity'], r['intensity_sd'], r['b']) for r in rows
            if r['calibration'] == 'crosswright1985' and r['proton_kind'] == 'other'}
    assert heme == {'PORPHYRIN': (1.993, 0.054, 5.455), 'PYRROLE': (0.55, 0.14, 5.455)}
    # Their B: Eq. 6's 4.06 ppm over K of a benzene proton with their Table 1 geometry
    radius, ch = calibrations.CROSSWRIGHT_BENZENE
    k = haigh_mallion_g(np.array([[radius + ch, 0.0, 0.0]]), ring * radius / 1.39)[0]
    assert calibrations.CROSSWRIGHT_FACTOR / abs(k) == pytest.approx(5.455, abs=1e-3)
    fields = calibrations.field_rows()
    assert {(f['calibration'], f['bond']): (f['a'], f['b_sq']) for f in fields} == {
        ('case1995', 'C-H'): (-2.69e-12, None),
        ('buckingham1960', 'C-H'): (-2e-12, -1e-18), ('buckingham1960', 'N-H'): (-2e-12, -1e-18),
        ('buckingham1960', 'O-H'): (-2e-12, -1e-18), ('buckingham1960', 'S-H'): (-2e-12, -1e-18),
        ('musher1962', 'C-H'): (-2.9e-12, -7.38e-19)}
    # One default per bond: Case for C-H, Buckingham for the rest
    assert {f['bond']: f['calibration'] for f in fields if f['is_default']} == {
        'C-H': 'case1995', 'N-H': 'buckingham1960', 'O-H': 'buckingham1960', 'S-H': 'buckingham1960'}
    assert sum(f['is_default'] for f in fields) == 4
    assert all(f['verification'] == 'publication' and f['citation'] for f in fields)


@pytest.fixture(scope='module')
def release(tmp_path_factory):
    root = tmp_path_factory.mktemp('proton_terms')
    archive = root / 'archive' / 'pub' / 'pdb' / 'data' / 'structures' / 'divided' / 'mmCIF'
    for pdb_id in ('1L2Y', '1UBQ', '1AAY', '4HHB'):
        target = archive / pdb_id[1:3].lower() / ('%s.cif.gz' % pdb_id.lower())
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(DATA / ('%s.cif.gz' % pdb_id), target)
    settings = Settings(data_dir=root / 'data', archive=root / 'archive')
    use_reduce = reduce_version(settings.reduce) is not None
    chains = parse_id_list('1L2Y\n1UBQ\n', 'ids.txt', 'test')
    results = process_entries(settings, ['1L2Y', '1UBQ', '1AAY', '4HHB'], use_dssp=False, use_reduce=use_reduce)
    path = build_release(settings, results, chains, {}, use_dssp=False, use_reduce=use_reduce)
    con = duckdb.connect(str(path / 'reboxitory.duckdb'), read_only=True)
    yield con, use_reduce, path
    con.close()


def test_release(release):
    con, use_reduce, path = release
    assert con.execute("SELECT count(*) FROM proton_terms WHERE pdb_id = '1L2Y'").fetchone()[0] > 0
    assert con.execute('SELECT count(*) FROM ring_current_calibrations').fetchone()[0] == 78
    assert con.execute('SELECT count(*) FROM electric_field_calibrations').fetchone()[0] == 6
    # The view: one row per proton and ring-current calibration, its columns as documented
    n = con.execute('SELECT count(*) FROM proton_terms').fetchone()[0]
    assert con.execute('SELECT count(*) FROM proton_shift_terms').fetchone()[0] == 3 * n
    columns = [c[0] for c in con.execute('SELECT * FROM proton_shift_terms LIMIT 0').description]
    assert columns == [c[0] for c in calibrations.TABLES['proton_shift_terms']['columns']]
    # The view's ring-current shift is the docstring's recipe
    recipe = con.execute("""
        SELECT p.label_seq_id, p.atom, p.model, sum(c.sign * c.b * c.intensity * CASE c.ring_name
               WHEN 'PHE' THEN p.g_phe_assembly WHEN 'TYR' THEN p.g_tyr_assembly
               WHEN 'TRP5' THEN p.g_trp5_assembly WHEN 'TRP6' THEN p.g_trp6_assembly
               WHEN 'HIS' THEN p.g_his_assembly END) AS delta_rc
        FROM proton_terms AS p JOIN ring_current_calibrations AS c ON c.proton_kind = p.proton_kind
        WHERE p.pdb_id = '1L2Y' AND c.calibration = 'case1995' GROUP BY ALL ORDER BY ALL""").fetchall()
    view = con.execute("""SELECT label_seq_id, atom, model, delta_rc_assembly FROM proton_shift_terms
        WHERE pdb_id = '1L2Y' AND is_default ORDER BY ALL""").fetchall()
    assert [r[:3] for r in recipe] == [r[:3] for r in view]
    assert all(a[3] == pytest.approx(b[3], abs=1e-4) for a, b in zip(recipe, view))
    # The own residue's terms, by the same recipe on the _own factors and e_bond_own
    own = con.execute("""
        SELECT s.delta_rc_own, s.delta_el_own, c.sign * c.b * (c.i_trp5 * p.g_trp5_own + c.i_trp6 * p.g_trp6_own
               + c.i_phe * p.g_phe_own + c.i_tyr * p.g_tyr_own + c.i_his * p.g_his_own), -1e6 * e.a * p.e_bond_own
        FROM proton_shift_terms AS s JOIN proton_terms AS p USING (pdb_id, model, label_asym_id, label_seq_id, atom,
                                                                  assembly_id)
        JOIN (SELECT calibration, proton_kind, any_value(sign) AS sign, any_value(b) AS b,
                     max(intensity) FILTER (WHERE ring_name = 'PHE') AS i_phe, max(intensity) FILTER (WHERE ring_name = 'TYR') AS i_tyr,
                     max(intensity) FILTER (WHERE ring_name = 'TRP5') AS i_trp5, max(intensity) FILTER (WHERE ring_name = 'TRP6') AS i_trp6,
                     max(intensity) FILTER (WHERE ring_name = 'HIS') AS i_his
              FROM ring_current_calibrations GROUP BY ALL) AS c ON c.calibration = s.calibration AND c.proton_kind = p.proton_kind
        JOIN electric_field_calibrations AS e ON e.is_default AND e.bond = p.bond
        WHERE p.pdb_id = '1L2Y'""").fetchall()
    assert own and all(a == pytest.approx(c, abs=1e-9) and b == pytest.approx(d, abs=1e-9) for a, b, c, d in own)
    assert any(abs(a) > 0.1 for a, *_ in own)
    # Electric field: every proton, under the default set for its bond (Case's C-H, no E^2; Buckingham's N-H,
    #  with E^2), the field of everything but the own residue
    assert con.execute('SELECT count(*) FROM proton_shift_terms WHERE delta_el IS NULL').fetchone()[0] == 0
    fields = con.execute("""
        SELECT p.bond, s.field_calibration, s.delta_el, p.e_bond + p.e_bond_neighbors, p.e_sq_with_neighbors
        FROM proton_shift_terms AS s JOIN proton_terms AS p USING (pdb_id, model, label_asym_id, label_seq_id, atom,
                                                                  assembly_id)
        WHERE s.is_default AND p.bond IN ('C-H', 'N-H')""").fetchall()
    assert {(bond, calibration) for bond, calibration, *_ in fields} == {('C-H', 'case1995'), ('N-H', 'buckingham1960')}
    for bond, _, delta, e, e_sq in fields:
        expected = -1e6 * -2.69e-12 * e if bond == 'C-H' else -1e6 * (-2e-12 * e - 1e-18 * e_sq)
        assert delta == pytest.approx(expected, rel=1e-9, abs=1e-9)
    # Every set for the bond: three for C-H, one for N-H and O-H
    counts = dict(con.execute('SELECT bond, count(*) FROM proton_terms GROUP BY ALL').fetchall())
    assert con.execute('SELECT count(*) FROM proton_field_shifts').fetchone()[0] == \
        3 * counts.get('C-H', 0) + sum(n for bond, n in counts.items() if bond != 'C-H')
    columns = [c[0] for c in con.execute('SELECT * FROM proton_field_shifts LIMIT 0').description]
    assert columns == [c[0] for c in calibrations.TABLES['proton_field_shifts']['columns']]
    musher = con.execute("""SELECT delta_el_linear, delta_el_sq, delta_el FROM proton_field_shifts
        WHERE calibration = 'musher1962' AND delta_el_sq <> 0 LIMIT 5""").fetchall()
    assert musher and all(sq > 0 and total == pytest.approx(lin + sq) for lin, sq, total in musher)
    assert con.execute("SELECT count(*) FROM proton_field_shifts WHERE calibration = 'case1995' "
                       "AND delta_el_sq IS NOT NULL").fetchone()[0] == 0
    info = json.loads(dict(con.execute('SELECT key, value FROM release_info').fetchall())['release_steps'])
    assert info['calibrations']['default_ring_current'] == calibrations.DEFAULT_RING_CURRENT


def test_release_other_rings(release):
    """ The DNA bases of Zif268's complex (1AAY) and the hemes of haemoglobin (4HHB), in their own view
    columns, by the same recipe as the protein rings. """

    con, _, _ = release
    rows = con.execute("""
        SELECT s.pdb_id, s.delta_rc_nucleic, s.delta_rc_ligand, s.n_ligand_rings, s.delta_rc_porphyrin,
               -5.455 * (1.00 * p.g_gua5_assembly + 0.51 * p.g_gua6_assembly + 1.14 * p.g_ade5_assembly
                         + 0.90 * p.g_ade6_assembly + 0.37 * p.g_cyt_assembly + 0.35 * p.g_thy_assembly
                         + 0.30 * p.g_ura_assembly),
               -5.455 * (5 / 6 * p.g_ligand5_assembly + p.g_ligand6_assembly),
               -5.455 * (1.993 * p.g_porphyrin_assembly + 0.55 * p.g_pyrrole_assembly)
        FROM proton_shift_terms AS s JOIN proton_terms AS p USING (pdb_id, model, label_asym_id, label_seq_id, atom,
                                                                  assembly_id)
        WHERE s.is_default AND s.pdb_id IN ('1AAY', '4HHB', '1UBQ')""").fetchall()
    # (g is FLOAT: the decimal literals here multiply in single precision)
    assert all(r[1] == pytest.approx(r[5], abs=1e-6) and r[2] == pytest.approx(r[6], abs=1e-6)
               and r[4] == pytest.approx(r[7], rel=1e-6, abs=1e-6) for r in rows)
    by_entry = defaultdict(list)
    for r in rows:
        by_entry[r[0]].append(r)
    # Protein protons against the DNA: some shifted by more than 0.3 ppm; no ligand rings there
    assert max(abs(r[1]) for r in by_entry['1AAY']) > 0.3
    assert all(r[2] == 0 and r[3] == 0 and r[4] == 0 for r in by_entry['1AAY'])
    # Haemoglobin: protons near the hemes are flagged (by their pyrroles) and shifted, by the porphyrin
    #  calibration, not ring_size; no bases
    assert sum(r[3] > 0 for r in by_entry['4HHB']) > 20 and min(r[4] for r in by_entry['4HHB']) < -1.0
    assert all(r[1] == 0 and r[2] == 0 for r in by_entry['4HHB'])
    assert all(r[1] == 0 and r[2] == 0 and r[3] == 0 and r[4] == 0 for r in by_entry['1UBQ'])


def test_reduce_hydrogens(release):
    con, use_reduce, _ = release
    if not use_reduce:
        pytest.skip('Reduce is not available')
    kinds = dict(con.execute("SELECT proton_kind, count(*) FROM proton_terms WHERE pdb_id = '1UBQ' "
                             "GROUP BY ALL").fetchall())
    assert kinds.get('alpha', 0) >= 70 and kinds['other'] > kinds['amide']
    # Methyl groups averaged; every C-H has an electric-field shift under case1995
    assert con.execute("SELECT count(*) FROM proton_terms WHERE pdb_id = '1UBQ' AND group_averaged AND "
                       "heavy_atom IN ('CD1', 'CD2', 'CG1', 'CG2', 'CB')").fetchone()[0] > 30
    # Reduce's names match the charge templates: the N-terminal Met's NH3+ is H1-H3
    assert con.execute("SELECT count(*) FROM proton_terms WHERE pdb_id = '1UBQ' AND label_seq_id = 1 AND "
                       "atom IN ('H1', 'H2', 'H3')").fetchone()[0] == 3


def test_trp_cage_against_bmrb(deposited):
    """ Trp-cage's most upfield protons are packed against Trp6 (BMRB 5292, linked exactly to 1L2Y,
    shift list 1, read 2026-12-10: Gly11 HA2 1.048 and HA3 3.144 ppm; Pro18 HA 2.659, HB2 1.366 and
    HB3 0.474 ppm). Model 1 with its deposited hydrogens predicts strong shielding for them under the
    default calibration, and the stereo-assigned partners in the same order. """

    _, _, rows = deposited
    by_atom = {(r['label_seq_id'], r['atom']): r for r in rows}
    case = {r['ring_name']: r for r in calibrations.ring_rows() if r['calibration'] == calibrations.DEFAULT_RING_CURRENT
            and r['proton_kind'] == 'other'}

    def delta(seq, atom):
        r = by_atom[(seq, atom)]
        return sum(c['sign'] * c['b'] * c['intensity'] * r['g_%s_assembly' % ring.lower()] for ring, c in case.items())

    assert delta(11, 'HA2') < delta(11, 'HA3') < 0
    assert delta(18, 'HB3') < delta(18, 'HB2') < 0
    assert delta(11, 'HA2') < -1.5 and delta(18, 'HB3') < -1.5
    shielded = sorted(rows, key=lambda r: delta(r['label_seq_id'], r['atom']))[:6]
    assert {(11, 'HA2'), (18, 'HB3')} <= {(r['label_seq_id'], r['atom']) for r in shielded}


def _hexagon(radius: float, z: tuple) -> np.ndarray:
    angles = np.radians(np.arange(6) * 60.0)
    return np.stack([radius * np.cos(angles), radius * np.sin(angles), np.array(z, dtype=float)], axis=1)


def test_ligand_rings():
    """ Flat conjugated rings are perceived; puckered and saturated ones aren't; fused rings come as
    their rings, not the path around both. """

    benzene = _hexagon(1.39, (0,) * 6)
    assert [(name, len(c)) for name, c in proton_terms.ligand_rings(['C'] * 6, benzene)] == [('LIGAND6', 6)]
    # Cyclohexane, chair: C-C 1.53 Å, atoms 0.25 Å above and below the mean plane
    chair = _hexagon(1.44, (0.25, -0.25) * 3)
    assert proton_terms.ligand_rings(['C'] * 6, chair) == []
    # Flat but saturated (long bonds): not conjugated
    assert proton_terms.ligand_rings(['C'] * 6, _hexagon(1.53, (0,) * 6)) == []
    # Flat, but a substituent 1.2 Å out of the plane (an sp3 ring atom); in the plane it counts
    sp3 = np.vstack([benzene, [[1.39 + 0.9, 0, 1.2]]])
    assert proton_terms.ligand_rings(['C'] * 7, sp3) == []
    sp2 = np.vstack([benzene, [[1.39 + 1.5, 0, 0.1]]])
    assert len(proton_terms.ligand_rings(['C'] * 7, sp2)) == 1
    # Naphthalene: two six-membered rings sharing the bond between the atoms at 60 and 120 degrees
    atoms = np.unique(np.round(np.concatenate([benzene, benzene + [0, np.sqrt(3) * 1.39, 0]]), 3), axis=0)
    assert len(atoms) == 10
    found = proton_terms.ligand_rings(['C'] * 10, atoms)
    assert sorted(len(c) for _, c in found) == [6, 6]
    # A metal is not a ring atom; a five-membered flat ring is LIGAND5
    angles = np.radians(np.arange(5) * 72.0)
    pyrrole = np.stack([1.18 * np.cos(angles), 1.18 * np.sin(angles), np.zeros(5)], axis=1)
    found = proton_terms.ligand_rings(['N', 'C', 'C', 'C', 'C', 'Fe'], np.vstack([pyrrole, [[3.2, 0, 0]]]))
    assert [(name, len(c)) for name, c in found] == [('LIGAND5', 5)]


def _ring_sources(pdb_id: str) -> tuple[dict, list]:
    entry_file = structure.read_entry_file(DATA / ('%s.cif.gz' % pdb_id))
    chains = structure.collect_chains(entry_file.structure, 0)
    return proton_terms.other_ring_sources(entry_file.structure, chains, entry_file.hetero), chains


def test_heme_and_base_rings():
    """ Haemoglobin's four hemes are four pyrroles and a macrocycle each; Zif268's DNA gives its base
    rings. """

    others, _ = _ring_sources('4HHB')
    hemes = others['ligand']
    assert sorted(len(rings) for rings in hemes.values()) == [5, 5, 5, 5]
    for rings in hemes.values():
        assert sorted(name for name, _ in rings) == ['PORPHYRIN'] + ['PYRROLE'] * 4
        macrocycle = next(c for name, c in rings if name == 'PORPHYRIN')
        # Cross & Wright's Table 1 radius, 2.874 Å
        assert len(macrocycle) == 16
        assert np.linalg.norm(macrocycle - macrocycle.mean(axis=0), axis=1).mean() == pytest.approx(2.874, abs=0.1)
    assert others['nucleic'] == {}
    others, chains = _ring_sources('1AAY')
    names = [name for rings in others['nucleic'].values() for _, name, _ in rings]
    # 11 base pairs: purines give two rings each
    assert set(names) == {'GUA5', 'GUA6', 'ADE5', 'ADE6', 'CYT', 'THY'}
    assert names.count('GUA5') == names.count('GUA6') and names.count('ADE5') == names.count('ADE6')
    purines, pyrimidines = names.count('GUA5') + names.count('ADE5'), names.count('CYT') + names.count('THY')
    assert purines + pyrimidines == sum(1 for c in chains if not c.is_protein for r in c.residues)
    assert others['ligand'] == {}  # the zinc ions have no rings


def _aromatic_h(residue, atom: str, a: str, b: str, length: float = 1.084) -> np.ndarray:
    x, u, v = (np.array(residue.atoms[n]) for n in (atom, a, b))
    w = (x - u) / np.linalg.norm(x - u) + (x - v) / np.linalg.norm(x - v)
    return x + length * w / np.linalg.norm(w)


def test_heme_ring_current():
    """ Cross & Wright 1985 Table 3: His 16 HD2 of cytochrome c551 (351C, the structure they used), an
    axial heme ligand, -7.35 ppm observed and -7.03 by their five-loop Haigh-Mallion model; the
    calibration's recipe on this database's porphyrin rings gives the same within 0.1 ppm. """

    others, chains = _ring_sources('351C')
    rings = [(name, cycle) for rings in others['ligand'].values() for name, cycle in rings]
    assert sorted(name for name, _ in rings) == ['PORPHYRIN'] + ['PYRROLE'] * 4
    his = next(r for c in chains if c.is_protein for r in c.residues if r.name == 'HIS' and r.label_seq == 16)
    h = _aromatic_h(his, 'CD2', 'CG', 'NE2')[None]
    intensity = {r['ring_name']: r['intensity'] for r in calibrations.ring_rows()
                 if r['calibration'] == 'crosswright1985' and r['proton_kind'] == 'other'}
    delta = -5.455 * sum(intensity[name] * haigh_mallion_g(h, cycle)[0] for name, cycle in rings)
    assert delta == pytest.approx(-7.03, abs=0.1)


def test_charge_on_top_of_a_proton(deposited):
    """ Overlapping atoms (a clash, coincident copies) must not give an infinite field: a charge
    closer than FIELD_MIN_DISTANCE is left out. """

    st, _, _ = deposited
    st = st.clone()
    residues = st[0][0]
    proton = next(a for a in residues[2] if a.is_hydrogen() and a.name != 'H')
    residues[8]['O'][0].pos = proton.pos  # residue 9's carbonyl O on top of residue 3's proton
    chains = structure.collect_chains(st, 0)
    rows = proton_terms.model_rows('1L2Y', 1, st, chains, built=False)
    for column in ('e_bond', 'e_bond_neighbors', 'e_sq', 'e_sq_with_neighbors'):
        assert all(np.isfinite(r[column]) for r in rows), column
