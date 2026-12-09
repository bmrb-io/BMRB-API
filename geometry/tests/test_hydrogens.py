""" Hydrogens: reading Reduce's output (without running Reduce: its output is imitated from an NMR
entry that deposits hydrogens), aromatic C-H placement, and the Haigh-Mallion ring-current factor. """

from pathlib import Path

import gemmi
import numpy as np
import pytest

from reboxitory.hydrogens import haigh_mallion_g, merge_reduce_output, parse_flips
from reboxitory.structure import collect_chains, read_entry, ring_hydrogens

DATA = Path(__file__).parent / 'data'

FLIP_LINES = """\
USER  MOD reduce.4.17.261012 H: found=0, std=0, add=33, rem=0, adj=3
USER  MOD -----------------------------------------------------------------
USER  MOD flip categories: "K"=keep, "C"=clashes, "X"=uncertain, "F"=flip
USER  MOD Single : A   1 ASN     :FLIP  amide:sc=   0.716  F(o=-4.8!,f=0.72)
USER  MOD Set 1.1: A   5 GLN     :      amide:sc=  -0.271  X(o=-0.27,f=-0.55)
USER  MOD Set12.2: A 140 HIS     :FLIP no HE2:sc=   0.211  C(o=-3.1!,f=0.21!)
USER  MOD Set103.1: A1234AGLN     :      amide:sc=   0.5    K(o=0.5,f=-1.2)
USER  MOD Single : A   3 TYR OH  :   rot   63:sc=  -0.281
USER  MOD Single : A   1 ASN     :      amide:sc=   0.1    K(o=0.1,f=-2)
USER  MOD -----------------------------------------------------------------
"""


def test_parse_flips():
    flips = parse_flips(FLIP_LINES, {'A': 'AAA'})
    # Sets from the tenth on are "Set12.2", with no space
    assert set(flips) == {('AAA', 1, ''), ('AAA', 5, ''), ('AAA', 140, ''), ('AAA', 1234, 'A')}
    assert (flips[('AAA', 140, '')].flipped, flips[('AAA', 140, '')].category) == (True, 'C')
    first = flips[('AAA', 1, '')]  # reported again for a later model: the first (model 1) is kept
    assert (first.flipped, first.category, first.orientation.strip()) == (True, 'F', 'FLIP  amide')
    assert (flips[('AAA', 5, '')].flipped, flips[('AAA', 5, '')].category) == (False, 'X')


def _imitated_reduce_output() -> str:
    """ 1L2Y with its deposited hydrogens, every model, as Reduce would write it: PDB format, its
    USER MOD lines first, and Asn1's amide flipped (OD1 and ND2 swapped). """

    structure = gemmi.read_structure(str(DATA / '1L2Y.cif.gz'))
    for model in structure:
        asn = model['A'][0]
        od1, nd2 = asn['OD1'][0], asn['ND2'][0]
        od1.pos, nd2.pos = nd2.pos, od1.pos
    options = gemmi.PdbWriteOptions(minimal=True)
    return FLIP_LINES + structure.make_pdb_string(options)


def test_merge_reduce_output():
    structure, _ = read_entry(DATA / '1L2Y.cif.gz')
    deposited = gemmi.read_structure(str(DATA / '1L2Y.cif.gz'))
    assert not any(atom.is_hydrogen() for residue in structure[0]['A'] for atom in residue)

    flips = merge_reduce_output(structure, _imitated_reduce_output(), {'A': 'A'})
    assert flips[('A', 1, '')].flipped
    for model in (0, 37):
        hydrogens = {(r.seqid.num, a.name): np.array(a.pos.tolist()) for r in structure[model]['A'] for a in r
                     if a.is_hydrogen()}
        expected = {(r.seqid.num, a.name): np.array(a.pos.tolist()) for r in deposited[model]['A'] for a in r
                    if a.is_hydrogen()}
        assert hydrogens.keys() == expected.keys()
        assert max(np.linalg.norm(hydrogens[k] - expected[k]) for k in expected) < 0.01
    # The flipped heavy atoms take Reduce's positions
    asn = structure[0]['A'][0]
    assert asn['OD1'][0].pos.dist(deposited[0]['A'][0]['ND2'][0].pos) < 0.01

    # The rest of the pipeline sees them
    chain = collect_chains(structure)[0]
    assert {'HD1', 'HD2', 'HE1', 'HE2'} <= set(chain.residues[2].atoms)  # Tyr3
    # Solvent accessibility still uses the heavy atoms only
    assert len(chain.coords) == sum(1 for residue in structure[0]['A'] for atom in residue if not atom.is_hydrogen())


def test_built_ring_hydrogens_match_deposited_ones():
    structure, _ = read_entry(DATA / '1L2Y.cif.gz')
    deposited = gemmi.read_structure(str(DATA / '1L2Y.cif.gz'))
    chain = collect_chains(structure)[0]
    worst = 0.0
    for residue, original in zip(chain.residues, deposited[0]['A']):
        for proton in ring_hydrogens(residue, built=True):
            worst = max(worst, float(np.linalg.norm(proton['h'] - np.array(original[proton['atom']][0].pos.tolist()))))
    names = [(r.name, p['atom']) for r in chain.residues for p in ring_hydrogens(r)]
    assert names == [('TYR', 'HD1'), ('TYR', 'HD2'), ('TYR', 'HE1'), ('TYR', 'HE2'), ('TRP', 'HD1'), ('TRP', 'HE3'),
                     ('TRP', 'HZ2'), ('TRP', 'HZ3'), ('TRP', 'HH2')]
    assert worst < 0.1


def _benzene(radius=1.39) -> np.ndarray:
    angles = np.radians(np.arange(6) * 60.0)
    return np.stack([radius * np.cos(angles), radius * np.sin(angles), np.zeros(6)], axis=1)


def test_haigh_mallion_g():
    ring = _benzene()
    points = np.array([[0, 0, 3.0], [0, 0, -3.0], [2.48, 0, 0], [0, 0, 2.0], [0.5, 0.3, 4.0]])
    g = haigh_mallion_g(points, ring)
    # Positive over either face, the same on both; negative beside the ring; larger closer
    assert g[0] == pytest.approx(g[1]) and g[0] > 0 and g[3] > g[0] and g[2] < 0
    # Neither the order nor the starting atom of the ring matters, nor moving everything
    assert np.allclose(haigh_mallion_g(points, ring[::-1]), g)
    assert np.allclose(haigh_mallion_g(points, np.roll(ring, 2, axis=0)), g)
    rotation = gemmi.Mat33([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    turn = np.array(rotation.tolist())
    assert np.allclose(haigh_mallion_g(points @ turn.T + 5.0, ring @ turn.T + 5.0), g)
    # Straight above the center every atom is at sqrt(z^2 + R^2), so G = 2 * area / (z^2 + R^2)^1.5
    area = 1.5 * np.sqrt(3) * 1.39 ** 2
    for z in (2.0, 50.0):
        above = haigh_mallion_g(np.array([[0, 0, z]]), ring)[0]
        assert above == pytest.approx(2 * area / (z ** 2 + 1.39 ** 2) ** 1.5)
