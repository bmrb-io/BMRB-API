""" Hydrogens: reading Reduce's output (without running Reduce: its output is imitated from an NMR
entry that deposits hydrogens), aromatic C-H placement, and the Haigh-Mallion ring-current factor. """

from pathlib import Path

import gemmi
import numpy as np
import pytest

from reboxitory.chemistry import NH_BOND_LENGTH
from reboxitory.hydrogens import (_pdb_input, fix_linked_nitrogens, haigh_mallion_g, linked_nitrogens,
                                  merge_reduce_output, parse_flips)
from reboxitory.structure import collect_chains, read_entry, read_entry_file, ring_hydrogens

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


def test_reduce_sees_the_ligands():
    """ Reduce's input has the hemes and waters (so it sees the iron the proximal His binds), and the
    structure itself still has none, nor do Reduce's hydrogens on them come back. """

    entry = read_entry_file(DATA / '4HHB.cif.gz')
    text, names = _pdb_input(entry.structure, entry.hetero)
    hetatm = {line[17:20] for line in text.splitlines() if line.startswith('HETATM')}
    assert {'HEM', 'HOH'} <= hetatm
    # Heme iron near His F8 (His 87 of alpha, chain A) in the same chain name as the protein
    assert any(line.startswith('HETATM') and line[17:20] == 'HEM' and line[21] == 'A' for line in text.splitlines())
    assert set(names.values()) == {chain.name for chain in entry.structure[0]}

    # Without context, as before: polymer only
    plain, _ = _pdb_input(entry.structure)
    assert not any(line.startswith('HETATM') and line[17:20] in ('HEM', 'HOH') for line in plain.splitlines())

    # Imitate Reduce: the input with a hydrogen on a water and on Val 1; only the polymer one is merged
    lines = text.splitlines()
    water = next(line for line in lines if line.startswith('HETATM') and line[17:20] == 'HOH')
    val = next(line for line in lines if line.startswith('ATOM') and line[12:16] == ' CA ' and line[21] == 'A')
    extra = [water[:12] + ' H1 ' + water[16:76] + ' H', val[:12] + ' HA ' + val[16:76] + ' H']
    output = '\n'.join(line for line in lines if line.startswith(('ATOM', 'HETATM', 'TER'))) + '\n' + '\n'.join(extra) + '\nEND\n'
    structure = entry.structure
    merge_reduce_output(structure, output, names)
    hydrogens = [(r.name, a.name) for ch in structure[0] for r in ch for a in r if a.is_hydrogen()]
    assert hydrogens == [('VAL', 'HA')]
    assert not any(r.name in ('HEM', 'HOH') for ch in structure[0] for r in ch)


# ------------------------------------------------------------------------------------------------------------
# Nitrogens bonded to another residue
# ------------------------------------------------------------------------------------------------------------

def _unit(v):
    return v / np.linalg.norm(v)


def test_linked_nitrogens():
    """ RTD-1 (1HVZ) is a head-to-tail cyclic peptide: Gly1 N is bonded to Arg18 C. The ordinary
    entries have no such links (4HHB's hemes bind His through the iron, not to a carbon); 6OBW's lactam,
    which the file doesn't record, is found (modeled as Asn10 ND2 to Lys6 CE). """

    entry = read_entry_file(DATA / '1HVZ.cif.gz')
    links = linked_nitrogens(entry.structure[0], entry.hetero[0] if len(entry.hetero) else None)
    assert [(link.key, link.partner, link.partner_in_model, len(link.neighbours)) for link in links] == \
        [(('A', 1, '', 'N'), ('A', 18, '', 'C'), True, 2)]
    for name in ('1UBQ', '4HHB', '1L2Y'):
        entry = read_entry_file(DATA / ('%s.cif.gz' % name))
        assert linked_nitrogens(entry.structure[0], entry.hetero[0] if len(entry.hetero) else None) == []
    entry = read_entry_file(DATA / 'bc-interactions' / '6OBW.cif.gz')
    assert [(link.key, link.partner) for link in linked_nitrogens(entry.structure[0])] == \
        [(('A', 10, '', 'ND2'), ('A', 6, '', 'CE'))]


def test_fix_linked_nitrogens():
    """ Reduce gives a cyclic peptide's first N an NH3+'s hydrogens, one of them pointing at the carbon
    it is bonded to. The fix leaves one, named H, on the bisector of CA-N-C(Arg18) in their plane, and
    no other hydrogen is touched. """

    entry = read_entry_file(DATA / '1HVZ.cif.gz')
    structure = entry.structure
    gly, cys = structure[0]['A'][0], structure[0]['A'][1]
    n, ca = (np.array(gly[name][0].pos.tolist()) for name in ('N', 'CA'))
    c_arg = np.array(structure[0]['A'][17]['C'][0].pos.tolist())
    # Imitate Reduce: three hydrogens 1.01 Å from N, one of them towards the bonded carbon
    for name, direction in (('H1', c_arg - n), ('H2', n - ca), ('H3', np.cross(n - ca, c_arg - n))):
        atom = gemmi.Atom()
        atom.name, atom.element = name, gemmi.Element('H')
        atom.pos = gemmi.Position(*(n + 1.01 * _unit(direction)))
        gly.add_atom(atom)
    amide = gemmi.Atom()
    amide.name, amide.element = 'H', gemmi.Element('H')
    amide.pos = gemmi.Position(*(np.array(cys['N'][0].pos.tolist()) + [0.0, 0.0, 1.01]))
    cys.add_atom(amide)

    assert fix_linked_nitrogens(structure, entry.hetero) == len(structure)
    hydrogens = [atom for atom in gly if atom.is_hydrogen()]
    assert [atom.name for atom in hydrogens] == ['H']
    h = np.array(hydrogens[0].pos.tolist())
    assert np.linalg.norm(h - n) == pytest.approx(NH_BOND_LENGTH)
    angle = lambda a, b: np.degrees(np.arccos(np.dot(_unit(a), _unit(b))))
    assert angle(ca - n, h - n) == pytest.approx(angle(c_arg - n, h - n), abs=0.01)
    assert angle(ca - n, h - n) + angle(c_arg - n, h - n) + angle(ca - n, c_arg - n) == pytest.approx(360, abs=0.01)
    assert np.linalg.norm(h - c_arg) > 1.9
    # Cys2's amide H is as it was; the other models, without hydrogens, get the amide H too
    assert [atom.name for atom in cys if atom.is_hydrogen()] == ['H']
    assert all([a.name for a in model['A'][0] if a.is_hydrogen()] == ['H'] for model in structure)


def test_linked_residues_downstream():
    """ The cyclic peptide's ends are not termini: no N- or C-terminal charge templates, no N_TERM
    protonation group. A Lys in an isopeptide is neutral (LYN), its one hydrogen HZ1 taking HZ2's charge. """

    from reboxitory.stages.proton_terms import residue_charge_map, residue_template, templates
    from reboxitory.stages.protonation import N_TERM, residue_groups
    from reboxitory.structure import Residue, residue_donors

    entry = read_entry_file(DATA / '1HVZ.cif.gz')
    residues = collect_chains(entry.structure, 0, entry.hetero)[0].residues
    first, last = residues[0], residues[-1]
    assert (first.linked, last.linked) == ({'N'}, {'C'})
    assert all(not r.linked for r in residues[1:-1])
    assert residue_template(first, True, False, False) == 'GLY'
    assert residue_template(last, False, True, False) == 'ARG'
    assert N_TERM not in [group for group, _ in residue_groups(first)]
    # Its first N is an amide donor once the fix has given it its H (with Reduce: built=False)
    assert residue_donors(first, built=True) == []
    first.atoms['H'] = first.atoms['N'] + [0.0, 0.0, 1.01]
    assert [(d['donor_atom'], d['h_atom'], d['donor_kind']) for d in residue_donors(first, built=False)] == \
        [('N', 'H', 'backbone')]

    atoms = {name: np.zeros(3) for name in ('N', 'H', 'CA', 'C', 'O', 'CB', 'CG', 'CD', 'CE', 'NZ', 'HZ1')}
    lys = Residue(subchain='A', label_seq=5, auth_chain='A', auth_seq=5, ins_code='', name='LYS', atoms=atoms,
                  mean_b=0.0, linked=frozenset({'NZ'}))
    assert residue_template(lys, False, False, False) == 'LYN'
    charges = residue_charge_map(lys, 'LYN')
    lyn = templates()['LYN']['charges']
    assert charges['HZ1'] == pytest.approx(lyn['HZ2'])
    assert charges['NZ'] == pytest.approx(lyn['NZ'] + lyn['HZ3'])
    assert [group for group, _ in residue_groups(lys)] == []
