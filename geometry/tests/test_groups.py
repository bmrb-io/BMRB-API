""" Side-chain functional groups (reboxitory/stages/groups.py). """

import gemmi
import numpy as np
import pytest

from fake_reduce import DATA, FB9, process
from reboxitory.config import Settings
from reboxitory.hydrogens import reduce_version
from reboxitory.stages import groups

# By name; HN1/HN2 are on the N of 1FB9's C-terminal NH2 cap, which the stage counts as backbone (on N)
BACKBONE_H = {'H', 'H1', 'H2', 'H3', 'HA', 'HA2', 'HA3', 'HXT', 'HN1', 'HN2'}


def _rows(monkeypatch, path, reduce=False):
    return process(monkeypatch, path, groups.STAGE, reduce=reduce)


def test_built_has_no_hydrogen_columns(monkeypatch):
    rows = _rows(monkeypatch, DATA / '1L2Y.cif.gz')['groups']
    kinds = {(r['comp_id'], r['group_name']): r['group_kind'] for r in rows}
    # Trp-cage NLYIQWLKDGGPSSGRPPPS: Asn ND2, Leu CD1/CD2 x2, Tyr OH, Ile CG2/CD1, Gln NE2, Trp NE1, Lys NZ,
    #  Asp CG, Ser OG x4, Arg CZ
    assert len(rows) == 16
    assert kinds[('ILE', 'CD1')] == 'methyl' and kinds[('ASP', 'CG')] == 'carboxylate'
    assert kinds[('ARG', 'CZ')] == 'guanidinium' and kinds[('TRP', 'NE1')] == 'indole_nh'
    for row in rows:
        assert row['hydrogens'] is None and row['d_sc_h'] is None and row['n_sc_h_5'] is None
        assert row['d_sc_heavy'] is not None and row['d_bb_heavy'] is not None
        assert row['sasa_chain'] >= 0


def test_sasa_is_the_sum_over_heavy_atoms(monkeypatch):
    out = _rows(monkeypatch, DATA / '1UBQ.cif.gz')
    residues = {(r['label_asym_id'], r['label_seq_id']): r for r in out['residues']}
    for row in out['groups']:
        residue = residues[(row['label_asym_id'], row['label_seq_id'])]
        assert row['sasa_chain'] <= residue['sasa_chain'] + 1e-6
    # Ala methyl (CB) is the whole Ala side chain; Asp's carboxylate is CG, OD1, OD2
    asp = [r for r in out['groups'] if r['comp_id'] == 'ASP']
    assert asp and all(r['atoms'] == ['CG', 'OD1', 'OD2'] for r in asp)


def test_assembly_context(monkeypatch):
    """ Hemoglobin: groups at the subunit interfaces are less exposed in the assembly. """

    rows = _rows(monkeypatch, DATA / '4HHB.cif.gz')['groups']
    assert all(r['sasa_assembly'] <= r['sasa_chain'] + 1e-6 for r in rows)
    assert sum(r['sasa_assembly'] < r['sasa_chain'] - 1 for r in rows) > 20
    assert {r['label_asym_id'] for r in rows} == {'A', 'B', 'C', 'D'}


def _brute_force(path):
    """ {(label_seq_id, group heavy atom): (d_sc_h, n_sc_h_5, d_bb_h, n_bb_h_5)} from model 1 of the file
    with its own hydrogens, by name (H names follow their heavy atom: CD1 -> HD11, ND2 -> HD21, ...). """

    structure = gemmi.read_structure(str(path))
    structure.remove_alternative_conformations()
    hydrogens = [(r.label_seq, a.name, np.array(a.pos.tolist())) for r in structure[0][0] for a in r if a.is_hydrogen()]
    result = {}
    for residue in structure[0][0]:
        for name, kind, atoms in groups.GROUPS.get(residue.name, []):
            own = [h for seq, h, _ in hydrogens if seq == residue.label_seq
                   and any(h.startswith('H' + atom[1:]) and h not in BACKBONE_H for atom in atoms)]
            if residue.name == 'ILE' and name == 'CG2':
                own = [h for h in own if h.startswith('HG2')]
            if not own:
                continue
            points = np.array([p for seq, h, p in hydrogens if seq == residue.label_seq and h in own])
            values = []
            for backbone in (False, True):
                others = np.array([p for seq, h, p in hydrogens
                                   if seq != residue.label_seq and (h in BACKBONE_H) == backbone])
                d = np.linalg.norm(points[:, None] - others[None], axis=-1).min(axis=0)
                values += [d.min(), int((d <= groups.COUNT_CUTOFF).sum())]
            result[(residue.label_seq, name)] = tuple(values)
    return result


@pytest.mark.parametrize('path', [DATA / '1L2Y.cif.gz', FB9], ids=['1L2Y', '1FB9'])
def test_surroundings_with_hydrogens(monkeypatch, path):
    """ With hydrogens (the deposited ones standing in for Reduce's), the nearest hydrogens and the
    counts agree with a brute-force calculation by atom names. """

    rows = _rows(monkeypatch, path, reduce=True)['groups']
    expected = _brute_force(path)
    checked = 0
    for row in rows:
        key = (row['label_seq_id'], row['group_name'])
        if key not in expected:
            assert not row['hydrogens'] and row['d_sc_h'] is None
            continue
        d_sc, n_sc, d_bb, n_bb = expected[key]
        assert row['d_sc_h'] == pytest.approx(d_sc, abs=1e-6) and row['n_sc_h_5'] == n_sc
        assert row['d_bb_h'] == pytest.approx(d_bb, abs=1e-6) and row['n_bb_h_5'] == n_bb
        checked += 1
    assert checked >= 14
    methyls = [r for r in rows if r['group_kind'] == 'methyl']
    assert methyls and all(len(r['hydrogens']) == 3 for r in methyls)
    his = next(r for r in rows if r['comp_id'] == 'HIS') if path == FB9 else None
    if his:
        assert his['hydrogens'] == ['HD1', 'HD2', 'HE1']  # model 1 is HID
    leu = next(r for r in rows if r['comp_id'] == 'LEU' and r['group_name'] == 'CD1')
    assert leu['nearest_sc_h'].count(':') == 3 and leu['nearest_sc_h'].startswith('A:')


def test_chain_hydrogens_by_distance(monkeypatch):
    seen = {}

    def run(data):
        seen['h'] = groups.chain_hydrogens(data.protein_chains[0])
        return groups.run(data)

    stage = groups.STAGE.__class__(name='groups', tables=groups.TABLES, run=run, enabled=True)
    process(monkeypatch, DATA / '1L2Y.cif.gz', stage, reduce=True)
    h = seen['h']
    leu = h.of_residue(1)
    assert leu['HD11'] == 'CD1' and leu['HD23'] == 'CD2' and leu['HG'] == 'CG' and leu['H'] == 'N'
    assert h.of_residue(0)['H1'] == 'N'  # N terminus


def test_reduce():
    """ With Reduce itself: skipped without it. """

    settings = Settings()
    if reduce_version(settings.reduce) is None:
        pytest.skip('Reduce is not available')
    from reboxitory import structure
    reduce = structure.ReduceSettings(settings.reduce, settings.reduce_het_dict or None, settings.reduce_timeout)
    rows = structure.process_entry('1UBQ', DATA / '1UBQ.cif.gz', None, None, reduce)['groups']
    methyls = [r for r in rows if r['group_kind'] == 'methyl']
    assert methyls and all(len(r['hydrogens']) == 3 and r['d_sc_h'] is not None for r in methyls)
    assert all(len(r['hydrogens']) == 3 for r in rows if r['group_kind'] == 'amine')
