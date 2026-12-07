""" Residue chemistry: aromatic rings, N-H donors and their hydrogens, and reference values.

Hydrogens are built on the heavy atoms, never read from the file, so that X-ray and NMR entries
are treated the same way. Their names follow the PDB (IUPAC) convention, checked against NMR
entries that deposit hydrogens (see tests/test_geometry.py), so that they line up with the atom
names of BMRB chemical shifts.
"""

# N-H bond length used to place hydrogens, in Å: the nuclear position, as NMR uses. X-ray
#  refinement uses the shorter electron-cloud position (about 0.86 Å for N-H); the donor N is
#  stored with every contact, so distances can be recomputed for another bond length.
NH_BOND_LENGTH = 1.01

# Ring atoms of the aromatic side chains. Tryptophan's indole is stored as its two rings.
RINGS = {
    'PHE': {'PHE': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ')},
    'TYR': {'TYR': ('CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ')},
    'TRP': {'TRP5': ('CG', 'CD1', 'NE1', 'CE2', 'CD2'),
            'TRP6': ('CD2', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2')},
    'HIS': {'HIS': ('CG', 'ND1', 'CD2', 'CE1', 'NE2')},
}
RING_NAMES = ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS')

# What is uncertain about a donor in a structure without experimental hydrogen positions.
AMBIGUITY_AMIDE_FLIP = 'amide_flip'  # Asn/Gln: ND2/OD1 (NE2/OE1) may be swapped in the model
AMBIGUITY_HIS = 'his_tautomer'  # His: which ring N carries the H (and the ring may be flipped)
AMBIGUITY_ROTOR = 'rotor'  # Lys NH3+: the hydrogens are placed staggered; their rotation is unknown

# Side chain N-H hydrogens. Each is (donor N, H name, placement, ambiguity), where placement is
#  ('bisector', (a, b)): in the plane of a-N-b, pointing away from both (sp2 N with two heavy neighbors)
#  ('dihedral', (a, b), angle, dihedral): bond angle b-N-H, and dihedral a-b-N-H, in degrees
SIDECHAIN_NH = {
    'TRP': [('NE1', 'HE1', ('bisector', ('CD1', 'CE2')), None)],
    'HIS': [('ND1', 'HD1', ('bisector', ('CG', 'CE1')), AMBIGUITY_HIS),
            ('NE2', 'HE2', ('bisector', ('CD2', 'CE1')), AMBIGUITY_HIS)],
    'ASN': [('ND2', 'HD21', ('dihedral', ('OD1', 'CG'), 120.0, 180.0), AMBIGUITY_AMIDE_FLIP),
            ('ND2', 'HD22', ('dihedral', ('OD1', 'CG'), 120.0, 0.0), AMBIGUITY_AMIDE_FLIP)],
    'GLN': [('NE2', 'HE21', ('dihedral', ('OE1', 'CD'), 120.0, 180.0), AMBIGUITY_AMIDE_FLIP),
            ('NE2', 'HE22', ('dihedral', ('OE1', 'CD'), 120.0, 0.0), AMBIGUITY_AMIDE_FLIP)],
    'ARG': [('NE', 'HE', ('bisector', ('CD', 'CZ')), None),
            ('NH1', 'HH11', ('dihedral', ('NE', 'CZ'), 120.0, 0.0), None),
            ('NH1', 'HH12', ('dihedral', ('NE', 'CZ'), 120.0, 180.0), None),
            ('NH2', 'HH21', ('dihedral', ('NE', 'CZ'), 120.0, 0.0), None),
            ('NH2', 'HH22', ('dihedral', ('NE', 'CZ'), 120.0, 180.0), None)],
    'LYS': [('NZ', 'HZ1', ('dihedral', ('CD', 'CE'), 109.5, -60.0), AMBIGUITY_ROTOR),
            ('NZ', 'HZ2', ('dihedral', ('CD', 'CE'), 109.5, 60.0), AMBIGUITY_ROTOR),
            ('NZ', 'HZ3', ('dihedral', ('CD', 'CE'), 109.5, 180.0), AMBIGUITY_ROTOR)],
}

# The heavy atoms of the standard amino acids, without the C-terminal OXT
_BACKBONE = ('N', 'CA', 'C', 'O')
HEAVY_ATOMS = {name: _BACKBONE + side for name, side in {
    'ALA': ('CB',), 'ARG': ('CB', 'CG', 'CD', 'NE', 'CZ', 'NH1', 'NH2'), 'ASN': ('CB', 'CG', 'OD1', 'ND2'),
    'ASP': ('CB', 'CG', 'OD1', 'OD2'), 'CYS': ('CB', 'SG'), 'GLN': ('CB', 'CG', 'CD', 'OE1', 'NE2'),
    'GLU': ('CB', 'CG', 'CD', 'OE1', 'OE2'), 'GLY': (), 'HIS': ('CB', 'CG', 'ND1', 'CD2', 'CE1', 'NE2'),
    'ILE': ('CB', 'CG1', 'CG2', 'CD1'), 'LEU': ('CB', 'CG', 'CD1', 'CD2'), 'LYS': ('CB', 'CG', 'CD', 'CE', 'NZ'),
    'MET': ('CB', 'CG', 'SD', 'CE'), 'PHE': ('CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ'),
    'PRO': ('CB', 'CG', 'CD'), 'SER': ('CB', 'OG'), 'THR': ('CB', 'OG1', 'CG2'),
    'TRP': ('CB', 'CG', 'CD1', 'CD2', 'NE1', 'CE2', 'CE3', 'CZ2', 'CZ3', 'CH2'),
    'TYR': ('CB', 'CG', 'CD1', 'CD2', 'CE1', 'CE2', 'CZ', 'OH'), 'VAL': ('CB', 'CG1', 'CG2'),
}.items()}

# Maximum accessible surface area of each residue type in a Gly-X-Gly tripeptide, in Å², for
#  relative solvent accessibility: the theoretical values of Tien et al. (2013) PLoS ONE 8:e80635.
MAX_ASA = {
    'ALA': 129.0, 'ARG': 274.0, 'ASN': 195.0, 'ASP': 193.0, 'CYS': 167.0, 'GLN': 225.0, 'GLU': 223.0,
    'GLY': 104.0, 'HIS': 224.0, 'ILE': 197.0, 'LEU': 201.0, 'LYS': 236.0, 'MET': 224.0, 'PHE': 240.0,
    'PRO': 159.0, 'SER': 155.0, 'THR': 172.0, 'TRP': 285.0, 'TYR': 263.0, 'VAL': 174.0,
}

# The longest C(i-1)-N(i) distance still counted as a peptide bond, in Å
PEPTIDE_BOND_MAX = 2.0
