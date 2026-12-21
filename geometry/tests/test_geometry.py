""" Geometry: hydrogen placement against deposited NMR hydrogens, ring planes, contact measures. """

from pathlib import Path

import gemmi
import numpy as np
import pytest

from reboxitory.geometry import contact_measures, dihedral, place_dihedral, ring_plane
from reboxitory.structure import collect_chains, read_entry, residue_donors

DATA = Path(__file__).parent / 'data'


def deposited_hydrogens(path: Path) -> dict:
    """ (label_asym_id, label_seq_id, H name) -> coordinates, from model 1. """

    structure = gemmi.read_structure(str(path))
    structure.setup_entities()
    hydrogens = {}
    for chain in structure[0]:
        for residue in chain:
            for atom in residue:
                if atom.is_hydrogen():
                    hydrogens[(residue.subchain, residue.label_seq, atom.name)] = np.array(atom.pos.tolist())
    return hydrogens


def test_built_hydrogens_match_deposited_nmr_hydrogens():
    """ 1L2Y (Trp-cage) deposits hydrogens: the built ones should sit where they are, and carry the
    same names (so they line up with BMRB atom names). """

    path = DATA / '1L2Y.cif.gz'
    deposited = deposited_hydrogens(path)
    structure, _ = read_entry(path)
    distances = {}
    for chain in collect_chains(structure):
        for residue in chain.residues:
            for donor in residue_donors(residue):
                key = (residue.subchain, residue.label_seq, donor['h_atom'])
                assert key in deposited, key
                distances[(residue.name, donor['h_atom'])] = np.linalg.norm(donor['h'] - deposited[key])

    planar = {key: d for key, d in distances.items() if key[0] != 'LYS'}
    # Backbone, Trp, Asn, Gln and Arg hydrogens are fixed by the heavy atoms
    assert ('ASN', 'HD21') in planar and ('GLN', 'HE22') in planar and ('ARG', 'HH12') in planar
    assert ('TRP', 'HE1') in planar
    # They are all within 0.17 Å; swapping the names of a geminal pair would be off by about 1.7 Å
    assert max(planar.values()) < 0.2, sorted(planar.items(), key=lambda item: -item[1])[:5]


def test_place_dihedral_reproduces_internal_coordinates():
    a, b, c = np.array([0.0, 1.4, 0.0]), np.array([0.0, 0.0, 0.0]), np.array([1.4, 0.0, 0.0])
    for torsion in (-120.0, 0.0, 60.0, 180.0):
        d = place_dihedral(a, b, c, 1.01, 115.0, torsion)
        assert np.linalg.norm(d - c) == pytest.approx(1.01)
        bc, cd = b - c, d - c
        angle = np.degrees(np.arccos(np.dot(bc, cd) / np.linalg.norm(bc) / np.linalg.norm(cd)))
        assert angle == pytest.approx(115.0)
        # Compared on the circle, since 180 and -180 are the same angle
        assert np.cos(np.radians(dihedral(a, b, c, d) - torsion)) == pytest.approx(1.0)


def hexagon(z=0.0, radius=1.39):
    angles = np.radians(np.arange(6) * 60.0)
    return np.stack([radius * np.cos(angles), radius * np.sin(angles), np.full(6, z)], axis=1)


def test_ring_plane():
    centroid, normal, rmsd = ring_plane(hexagon(z=2.0))
    assert centroid == pytest.approx([0, 0, 2.0])
    assert abs(normal[2]) == pytest.approx(1.0)
    assert rmsd == pytest.approx(0.0, abs=1e-9)


def test_contact_measures_for_h_over_the_ring_center():
    ring = hexagon()
    centroid, normal, _ = ring_plane(ring)
    # N-H pointing straight down into the ring from 2.5 Å above it, from either face
    for side in (1.0, -1.0):
        h = np.array([[0.0, 0.0, 2.5 * side]])
        n = np.array([[0.0, 0.0, 3.51 * side]])
        m = contact_measures(n, h, centroid[None], normal[None], ring[None])
        assert m['d_hm'][0] == pytest.approx(2.5)
        assert m['height'][0] == pytest.approx(2.5)
        assert m['offset'][0] == pytest.approx(0.0, abs=1e-6)
        assert m['theta'][0] == pytest.approx(0.0, abs=1e-4)
        assert m['angle_nhm'][0] == pytest.approx(180.0)
        assert m['angle_nh_normal'][0] == pytest.approx(0.0, abs=1e-4)
        assert m['d_h_ring_atom_min'][0] == pytest.approx(np.hypot(2.5, 1.39))


def test_contact_measures_for_h_in_the_ring_plane():
    ring = hexagon()
    centroid, normal, _ = ring_plane(ring)
    h = np.array([[3.0, 0.0, 0.0]])
    n = np.array([[4.01, 0.0, 0.0]])
    m = contact_measures(n, h, centroid[None], normal[None], ring[None])
    assert m['theta'][0] == pytest.approx(90.0)
    assert m['height'][0] == pytest.approx(0.0, abs=1e-9)
    assert m['offset'][0] == pytest.approx(3.0)
    assert m['angle_nh_normal'][0] == pytest.approx(90.0)
    assert m['d_h_ring_atom_min'][0] == pytest.approx(3.0 - 1.39)
