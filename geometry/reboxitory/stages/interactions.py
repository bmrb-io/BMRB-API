""" Interactions between atoms, found by geometry in model 1, in each protein chain's assembly:
hydrogen bonds (every donor and acceptor: backbone, side chain, water, ligand), salt bridges, metal
coordination, disulfides and other covalent bonds (recorded in the file or not), X-H...pi (N-H,
O-H, S-H and C-H to aromatic rings) and cation-pi. TODO.md: C. And metal_coordination: every atom
near each metal atom, so that coordination numbers and geometry are a query.

Criteria are stored generously (looser than the usual definitions) with the geometry measured,
so that queries apply their own in WHERE, as for contacts. The usual definitions, from the sources
checked, are in the table description.

How it is computed. Every polymer chain and every non-polymer subchain (ligands, ions, waters,
glycans; stages/_hetero.py places them in the assembly with the assembly's own generators) is an
atom "block" in the asymmetric unit frame, with KD-trees of its atoms. For each protein chain at
home in an assembly (core Context.home) and each copy of every block in the assembly, the home
chain's atoms are moved into that copy's frame and the copy's trees are queried: no tree of a
whole assembly is built, so capsids cost what their neighbourhoods cost.

Hydrogens: Reduce's (all polymer hydrogens, placed with the ligands, ions and waters as context),
or, without Reduce (entries.hydrogens = "built"), only the N-H and aromatic C-H the core places.
Ligands and waters never have hydrogens. Donors whose hydrogen position is fixed by the heavy
atoms (backbone N-H, Trp, Arg, Asn/Gln NH2, His) are judged by their H; rotatable ones (Ser/Thr/
Tyr OH, Cys SH, Lys NH3+, N-terminal NH3+), waters, ligands and non-standard residues by the heavy
atoms only, so the same rows exist with and without Reduce, and Reduce's H, where there is one, is
reported with its measures and flagged "rotor".
"""

import math
from dataclasses import dataclass, field
from typing import Optional

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from reboxitory.chemistry import AROMATIC_CH, COVALENT_TOLERANCE, HEAVY_ATOMS, RINGS
from reboxitory.columns import B, F, I, S, prefixed
from reboxitory.geometry import ring_plane
from reboxitory.stages import EntryStage
from reboxitory.stages._hetero import (METAL_KIND, POLYMER_KIND, PROTEIN_KIND, WATER_KIND, assembly_subchains,
                                       hetero_copies, hetero_residues, link_key, recorded_pairs, struct_conn)
from reboxitory.structure import Copy, residue_donors, residue_rings, ring_hydrogens

ENABLED = True

# Geometric criteria for storing a row (generous: queries tighten them); part of the work cache key.
PARAMETERS = {
    # Hydrogen bonds: donor heavy atom to acceptor, Å
    'hbond_max_da': 4.1,
    # ... and, for donors with a fixed H, H to acceptor (Å) and the D-H...A angle (degrees)
    'hbond_max_ha': 3.0,
    'hbond_min_dha': 90.0,
    # Salt bridges: the closest N...O of the two charged groups, or their centres, Å
    'salt_bridge_max': 6.0,
    # Metal coordination: metal to a non-carbon atom, Å; to a carbon (CO, CN, organometallics), Å
    'metal_max': 3.5,
    'metal_carbon_max': 2.4,
    # Covalent bonds: at most the sum of the two covalent radii (gemmi's, from Cordero et al. 2008) plus this, Å
    'covalent_tolerance': COVALENT_TOLERANCE,
    # X-H...pi: N, O or S to the ring centroid, Å, and (fixed N-H only) the X-H...centroid angle, degrees
    'xh_pi_max': 5.0,
    'xh_pi_min_angle': 90.0,
    # C-H...pi: C to the ring centroid, Å, and the C-H...centroid angle, degrees (Brandl et al. 2001's values,
    #  Methods p. 374; their third criterion, h_offset, is stored for queries)
    'ch_pi_max': 4.5,
    'ch_pi_min_angle': 120.0,
    # Cation-pi: Lys NZ or Arg CZ to the ring centroid, Å
    'cation_pi_max': 7.0,
    # A hydrogen belongs to the heavy atom of its residue nearest to it, within this, Å
    'h_bond_length_max': 1.3,
}

ROTOR = 'rotor'
AMIDE_FLIP = 'amide_flip'
HIS_TAUTOMER = 'his_tautomer'
HIS_NEUTRAL = 'his_neutral'

# Side chain polar atoms of the standard residues: name -> type
_HYDROXYL, _THIOL, _ACCEPTOR, _AMIDE_O, _AMIDE_N, _HIS, _AMINE, _NH = (
    'hydroxyl', 'thiol', 'acceptor', 'amide_o', 'amide_n', 'his', 'amine', 'nh')
SIDE_CHAIN_POLAR = {
    'SER': {'OG': _HYDROXYL}, 'THR': {'OG1': _HYDROXYL}, 'TYR': {'OH': _HYDROXYL}, 'CYS': {'SG': _THIOL},
    'MET': {'SD': _ACCEPTOR}, 'ASP': {'OD1': _ACCEPTOR, 'OD2': _ACCEPTOR}, 'GLU': {'OE1': _ACCEPTOR, 'OE2': _ACCEPTOR},
    'ASN': {'OD1': _AMIDE_O, 'ND2': _AMIDE_N}, 'GLN': {'OE1': _AMIDE_O, 'NE2': _AMIDE_N},
    'HIS': {'ND1': _HIS, 'NE2': _HIS}, 'LYS': {'NZ': _AMINE}, 'ARG': {'NE': _NH, 'NH1': _NH, 'NH2': _NH},
    'TRP': {'NE1': _NH},
}
# Charged groups for salt bridges (protein only)
CATIONS = {'LYS': ('NZ',), 'ARG': ('NE', 'NH1', 'NH2'), 'HIS': ('ND1', 'NE2')}
ANIONS = {'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2')}
# The atom standing for the cation in cation-pi
PI_CATIONS = {'LYS': 'NZ', 'ARG': 'CZ'}
# The other pi-systems of Brandl et al. 2001 (J Mol Biol 307:357; Table 2 and Methods p. 374: the amide of
#  Asn/Gln, the carboxylate of Asp/Glu, the guanidinium of Arg), as C-H...pi acceptors (kind ch_pi). The paper
#  doesn't name the atoms of these planes; these are the conjugated atoms (this project's choice, 2026-12-21)
PI_GROUPS = {'ASN': ('AMIDE', ('CG', 'OD1', 'ND2')), 'GLN': ('AMIDE', ('CD', 'OE1', 'NE2')),
             'ASP': ('CARBOXYLATE', ('CG', 'OD1', 'OD2')), 'GLU': ('CARBOXYLATE', ('CD', 'OE1', 'OE2')),
             'ARG': ('GUANIDINIUM', ('NE', 'CZ', 'NH1', 'NH2'))}

_SIDE = [
    ('label_asym_id', S, 'label_asym_id.'),
    ('label_seq_id', I, 'label_seq_id; null for non-polymer residues.'),
    ('auth_asym_id', S, 'Author chain ID.'),
    ('auth_seq_id', I, 'Author residue number (with label_asym_id, it identifies a water or ligand).'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue, ligand or ion code (HOH for water).'),
    ('atom', S, 'Atom name: the heavy atom (the donor N/O/S, not its H; for X-H...pi, the X). For the ring of '
                'xh_pi and cation_pi rows, the ring instead, as rings.ring_name (PHE, TYR, TRP5, TRP6, HIS); '
                'for the pi-system of ch_pi rows, AMIDE (Asn, Gln), CARBOXYLATE (Asp, Glu) or GUANIDINIUM (Arg).'),
    ('element', S, 'Element ("N", "O", "S", "Zn", ...); null for a ring.'),
    ('kind', S, '"protein", "polymer" (another polymer: nucleic acid), "branched" (oligosaccharide), "ligand", '
                '"metal" (an ion: a residue of one metal atom; a heme iron is in a "ligand") or "water".'),
    ('operator', S, 'Assembly operator of this copy, as named in the mmCIF.'),
    ('role', S, 'hbond: "donor" or "acceptor"; salt_bridge: "cation" or "anion"; metal: "ligand" (the '
                'coordinating atom) or "metal"; covalent and disulfide: "bonded"; xh_pi, ch_pi: "xh" or "ring"; '
                'cation_pi: "cation" or "ring".'),
    ('h_atom', S, 'The hydrogen of this side, if it has one in the structure: for a donor, its H nearest the '
                  'acceptor (so for an NH2, which of the two); for X-H...pi, its H nearest the centroid; for a '
                  'metal ligand, an H on that atom. Null for heavy-atom-only rows (waters, ligands, and '
                  'O-H/S-H/NH3+ without Reduce).'),
    ('ambiguity', S, 'Null, or why this side is uncertain: "rotor" (a donor whose H rotates freely: Ser/Thr/Tyr '
                     'OH, Cys SH, Lys and N-terminal NH3+; its H, if any, is Reduce\'s choice); "amide_flip" (Asn/'
                     'Gln: the amide O and N may be swapped); "his_tautomer" (His: which ring N carries the H is '
                     'uncertain); "his_neutral" (salt bridges: Reduce made this His neutral). With Reduce, '
                     'amide_flip and his_tautomer mark only the residues whose flip it called uncertain (X) or '
                     'clashing (C), or made no decision on; without it, every Asn/Gln/His.'),
]

_INTERACTION_COLUMNS = (
    [('pdb_id', S, 'PDB ID.'),
     ('assembly_id', S, 'The assembly (chains.assembly_id of side a\'s chain).'),
     ('kind', S, 'hbond, salt_bridge, metal, covalent, disulfide, xh_pi, ch_pi, cation_pi.')]
    + prefixed('a_', _SIDE, 'Side a (a protein atom, in its chain\'s reference copy)')
    + prefixed('b_', _SIDE, 'Side b (any atom of the assembly)')
    + [('distance', F, 'Å. hbond: donor to acceptor (heavy atoms); salt_bridge: the closest N...O of the two '
                       'groups; metal, covalent, disulfide: between the two atoms; xh_pi: X to the ring centroid; '
                       'cation_pi: Lys NZ or Arg CZ to the ring centroid.'),
       ('h_distance', F, 'H to the acceptor (hbond) or to the ring centroid (xh_pi), Å; null without an H.'),
       ('angle', F, 'D-H...A (hbond) or X-H...centroid (xh_pi) angle at the H, degrees (180 = straight); null '
                    'without an H.'),
       ('donor_angle', F, 'hbond: the angle at the donor between its bonded heavy neighbour(s) and the acceptor '
                          '(the midpoint, for two neighbours), degrees; null for water.'),
       ('acceptor_angle', F, 'hbond: the angle at the acceptor between the donor and the acceptor\'s bonded heavy '
                             'neighbour(s), degrees; null for water.'),
       ('group_distance', F, 'salt_bridge: between the centres of the two charged groups (the mean of the group\'s '
                             'N or O atoms), Å.'),
       ('height', F, 'xh_pi, cation_pi: distance of X (or the cation atom) from the ring plane, Å.'),
       ('offset', F, 'xh_pi, cation_pi: in-plane distance from the centroid to the point under X (or the cation), '
                     'Å (0 = over the centre).'),
       ('theta', F, 'xh_pi, cation_pi: angle between centroid->X (or cation) and the ring normal, degrees (0 = '
                    'straight over the centroid).'),
       ('h_offset', F, 'xh_pi, ch_pi: in-plane distance from the centre of the pi-system to the point under the '
                       'H, Å; null without an H. Brandl et al. 2001 (J Mol Biol 307:357, Methods p. 374) require it '
                       '< 1.2 Å for PHE, TYR, TRP6 and GUANIDINIUM and < 1.0 Å for HIS, TRP5, AMIDE and CARBOXYLATE, '
                       'with their hydrogens at C-H 1.00 Å (Reduce\'s are at nuclear positions, about 1.09 Å).'),
       ('interchain', B, 'Side b is in another polymer chain, or another copy of the same chain; null when b is '
                         'not a polymer.'),
       ('seq_sep', I, 'b_label_seq_id - a_label_seq_id when both are in the same chain copy; else null.'),
       ('mirror', B, 'True when the row repeats, from the other side, an interaction between two protein atoms '
                     'that is also listed the other way round (rows are listed from each protein side); '
                     'WHERE NOT mirror counts each once.'),
       ('recorded', B, 'covalent, disulfide, metal: whether the file\'s _struct_conn records this atom pair '
                       '(covalent_links); null for other kinds.')])

_PARTNER = [
    ('label_asym_id', S, 'label_asym_id.'),
    ('label_seq_id', I, 'label_seq_id; null for non-polymer residues.'),
    ('auth_asym_id', S, 'Author chain ID.'),
    ('auth_seq_id', I, 'Author residue number.'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue, ligand or ion code.'),
    ('atom', S, 'Atom name.'),
    ('element', S, 'Element.'),
    ('kind', S, '"protein", "polymer", "branched", "ligand", "metal" or "water".'),
    ('operator', S, 'Assembly operator of this copy.'),
]

TABLES = {
    'interactions': {
        'description': (
            'One row per interaction found by geometry in model 1, between an atom of a protein chain in its '
            'reference copy (side a) and any atom of the chain\'s assembly (side b): protein, other polymer, '
            'ligand, ion or water, in any copy. An interaction between two protein atoms is listed from each side '
            '(mirror marks the second listing), so the rows of one residue are WHERE a_label_asym_id = ... AND '
            'a_label_seq_id = .... Kinds: hbond (one row per donor heavy atom and acceptor, directed; a pair '
            'that could be either way round, such as two hydroxyls or a hydroxyl and a water, has a row each '
            'way), salt_bridge (Lys, Arg, His and the N-terminus with Asp, Glu and the C-terminus; protein only), '
            'metal (a protein N, O or S near a metal atom; see metal_coordination for all the partners of a '
            'metal), covalent and disulfide (bonds between residues found by distance, other than the peptide '
            'bond: crosslinks, covalent ligands, glycosylation; recorded says whether the file records them), '
            'xh_pi (N-H, O-H, S-H, C-H to a protein aromatic ring), ch_pi (C-H to the other pi-systems of Brandl '
            'et al. 2001: the Asn/Gln amide, Asp/Glu carboxylate and Arg guanidinium planes, centre and plane of '
            'their conjugated atoms), cation_pi (Lys NZ or Arg CZ to a ring). '
            'Pairs within one residue are left out. Ligand rings are not included (only protein rings). '
            'Rows are stored generously: %s. Tighten in WHERE. Usual definitions, from the sources checked: '
            'H-bond, Baker & Hubbard (1984) Prog Biophys Mol Biol 44:97: h_distance < 2.5 and angle > 120 '
            '(as MDTraj\'s baker_hubbard implements it); PLIP (Schake et al. 2025 Nucleic Acids Res; its '
            'config.py cites the sources): hbond distance <= 4.1 (Hubbard & Haider 2001, 3.5 Å, + 0.6), water '
            'bridges 2.5-4.1 (Jiang et al. 2005, widened), salt bridges between charge centres (group_distance) '
            '<= 5.5 (Barlow & Thornton 1983, 4.0 Å, + 1.5), cation-pi <= 6.0 (Gallivan & Dougherty 1999), metal '
            'coordination <= 3.0 (Harding 2001); C-H...pi, Brandl et al. 2001 (J Mol Biol 307:357, Methods p. '
            '374): C-H donors (a_role = \'xh\' AND a_element = \'C\') with distance (C to the pi centre) <= 4.5, '
            'angle (C-H...centre) >= 120, and h_offset < 1.2 (PHE, TYR, TRP6, GUANIDINIUM) or < 1.0 (HIS, TRP5, '
            'AMIDE, CARBOXYLATE), over kinds xh_pi and ch_pi; they also required occupancy 1.0 and B < 80 Å² '
            'for every atom, which these rows cannot apply (first alternate conformation, no B). Hydrogens: Reduce\'s, or without Reduce (entries.hydrogens = '
            '"built") only N-H and aromatic C-H: then O-H, S-H, NH3+ rows are heavy-atom rows (h_atom null) and '
            'aliphatic C-H...pi rows are missing. Waters and ligands have no hydrogens: their H-bonds are judged '
            'by the heavy atoms, each water both donor and acceptor. A water-mediated H-bond is two rows sharing '
            'b_label_asym_id, b_auth_seq_id, b_ins_code and b_operator. Very short "hbond" rows (under about '
            '2.5 Å) are usually covalently linked atoms or clashes.'),
        'order': 'pdb_id, a_label_asym_id, a_label_seq_id, a_atom, kind',
        'columns': _INTERACTION_COLUMNS,
    },
    'metal_coordination': {
        'description': 'One row per metal atom and each atom near it in model 1: every non-polymer atom whose '
                       'element is a metal (ions such as Zn, and the metals of ligands such as the heme iron), '
                       'with every non-carbon atom within %g Å and every carbon within %g Å, of any residue '
                       '(protein, other polymer, ligand, including the metal\'s own residue, water), in any copy '
                       'of its assembly. The metal is in its reference copy: the first assembly that lists its '
                       'subchain and holds a protein chain (else the asymmetric unit), identity operator if '
                       'there is one. A coordination number is COUNT(*) ... WHERE distance <= x GROUP BY the '
                       'metal (usual bound 3.0 Å for first-shell ligands: Harding 2001, as PLIP uses it). Metals '
                       'with nothing within reach have no rows.'
                       % (PARAMETERS['metal_max'], PARAMETERS['metal_carbon_max']),
        'order': 'pdb_id, metal_label_asym_id, metal_auth_seq_id, metal_atom, distance',
        'columns': [('pdb_id', S, 'PDB ID.'), ('assembly_id', S, 'The assembly (or "asym").')]
        + prefixed('metal_', [c for c in _PARTNER if c[0] not in ('label_seq_id',)], 'The metal atom')
        + prefixed('partner_', _PARTNER, 'The atom near it')
        + [('distance', F, 'Metal to partner, Å.'),
           ('same_residue', B, 'The partner is in the metal\'s own residue (such as the porphyrin N of a heme).'),
           ('recorded', B, 'The file\'s _struct_conn records this pair (covalent_links).')],
    },
}
TABLES['interactions']['description'] = TABLES['interactions']['description'] % (
    'hbond: distance <= %(hbond_max_da)g Å, and for donors with a fixed H also h_distance <= %(hbond_max_ha)g Å '
    'and angle >= %(hbond_min_dha)g; salt_bridge: distance or group_distance <= %(salt_bridge_max)g Å; metal: '
    'distance <= %(metal_max)g Å; covalent: distance <= the two covalent radii (gemmi, from Cordero et al. 2008 '
    'Dalton Trans 2832) + %(covalent_tolerance)g Å; xh_pi: X to centroid <= %(xh_pi_max)g Å (fixed N-H also angle '
    '>= %(xh_pi_min_angle)g), C-H: <= %(ch_pi_max)g Å and angle >= %(ch_pi_min_angle)g (Brandl\'s own two); ch_pi '
    'as C-H xh_pi; cation_pi: distance <= '
    '%(cation_pi_max)g Å' % PARAMETERS)


# ----------------------------------------------------------------------------------------------------------
# Atom blocks
# ----------------------------------------------------------------------------------------------------------

@dataclass
class Block:
    """ The atoms of one polymer chain or non-polymer subchain, asymmetric unit frame, heavy atoms only. """
    subchain: str
    residues: list  # structure.Residue or _hetero.HetResidue
    coords: np.ndarray
    names: list
    elements: list
    res: np.ndarray  # residue index of each atom
    kinds: list  # kind of each atom's residue
    is_protein: bool
    donor: np.ndarray = None
    acceptor: np.ndarray = None
    fixed: np.ndarray = None  # a donor whose H is fixed by the heavy atoms
    rotor: np.ndarray = None
    ambiguity: list = None
    hydrogens: dict = None  # atom index -> [(H name, coordinates)]
    antecedent: np.ndarray = None  # (n, 3), NaN where none
    cov_radius: np.ndarray = None
    metal: np.ndarray = None
    disulfide: set = field(default_factory=set)  # atom indices of Cys SG in a disulfide
    groups: list = field(default_factory=list)  # (role, residue index, atom indices, ambiguity)
    rings: list = field(default_factory=list)  # (residue index, ring name, centroid, normal)
    pi_groups: list = field(default_factory=list)  # the same for PI_GROUPS (C-H donors only)
    xh: list = field(default_factory=list)  # atom indices of X-H sites for X-H...pi
    pi_cations: list = field(default_factory=list)  # atom indices
    center: np.ndarray = None
    radius: float = 0.0
    _trees: dict = field(default_factory=dict)

    def tree(self, name: str, points_and_index):
        if name not in self._trees:
            points, index = points_and_index()
            self._trees[name] = (cKDTree(points) if len(points) else None, np.asarray(index, dtype=int))
        return self._trees[name]

    def subset(self, name: str, mask: np.ndarray):
        """ (tree, atom indices) of the atoms in mask. """
        return self.tree(name, lambda: (self.coords[mask], np.nonzero(mask)[0]))


def _covalent_radii(elements: list) -> np.ndarray:
    cache = {}
    return np.array([cache.setdefault(e, gemmi.Element(e).covalent_r) for e in elements], dtype=float)


def _bonded_antecedents(block: Block, polar: np.ndarray, tolerance: float) -> np.ndarray:
    """ For each polar atom, the midpoint of its bonded heavy neighbours in its residue. """

    antecedent = np.full((len(block.coords), 3), np.nan)
    order = np.argsort(block.res, kind='stable')
    bounds = np.flatnonzero(np.diff(block.res[order])) + 1
    for members in np.split(order, bounds):
        if len(members) < 2 or not polar[members].any():
            continue
        coords = block.coords[members]
        distances = np.linalg.norm(coords[:, None] - coords[None], axis=-1)
        limit = block.cov_radius[members][:, None] + block.cov_radius[members][None] + tolerance
        bonded = (distances <= limit) & ~np.eye(len(members), dtype=bool)
        for row, atom in enumerate(members):
            if polar[atom] and bonded[row].any():
                antecedent[atom] = coords[bonded[row]].mean(axis=0)
    return antecedent


def _finish(block: Block) -> Block:
    block.cov_radius = _covalent_radii(block.elements)
    block.metal = np.array([gemmi.Element(e).is_metal for e in block.elements], dtype=bool)
    polar = block.donor | block.acceptor
    block.antecedent = _bonded_antecedents(block, polar, PARAMETERS['covalent_tolerance'])
    block.center = block.coords.mean(axis=0) if len(block.coords) else np.zeros(3)
    block.radius = float(np.linalg.norm(block.coords - block.center, axis=1).max()) if len(block.coords) else 0.0
    return block


def _polymer_elements(structure: gemmi.Structure) -> dict:
    """ label_asym_id -> elements of the heavy atoms, in collect_chains' order (Chain.atom_names). """

    found = {}
    for chain in structure[0]:
        for span in chain.subchains():
            found[span.subchain_id()] = [atom.element.name for residue in span for atom in residue
                                         if not atom.is_hydrogen()]
    return found


def _attached_hydrogens(residue, heavy_names: list, heavy_coords: np.ndarray, built: bool) -> dict:
    """ heavy atom name -> [(H name, coordinates)] """

    found = {}
    if built:
        for donor in residue_donors(residue, True, None):
            found.setdefault(donor['donor_atom'], []).append((donor['h_atom'], donor['h']))
        for proton in ring_hydrogens(residue, True):
            found.setdefault(proton['carbon'], []).append((proton['atom'], proton['h']))
        return found
    heavy = set(heavy_names)
    for name, position in residue.atoms.items():
        if name in heavy:
            continue
        distances = np.linalg.norm(heavy_coords - position, axis=1)
        nearest = int(np.argmin(distances))
        if distances[nearest] <= PARAMETERS['h_bond_length_max']:
            found.setdefault(heavy_names[nearest], []).append((name, position))
    return found


def _uncertain(data, residue) -> bool:
    """ Whether Reduce's Asn/Gln/His decision is missing or uncertain (always, without Reduce). """

    if data.built:
        return True
    flip = data.flips.get((residue.auth_chain, residue.auth_seq, residue.ins_code))
    return flip is None or flip.category in ('X', 'C')


def polymer_block(data, chain, elements: list) -> Block:
    n = len(chain.atom_names)
    kind = PROTEIN_KIND if chain.is_protein else POLYMER_KIND
    block = Block(subchain=chain.subchain, residues=chain.residues, coords=chain.coords, names=list(chain.atom_names),
                  elements=elements, res=chain.atom_residue, kinds=[kind] * n, is_protein=chain.is_protein,
                  donor=np.zeros(n, bool), acceptor=np.zeros(n, bool), fixed=np.zeros(n, bool),
                  rotor=np.zeros(n, bool), ambiguity=[None] * n, hydrogens={})
    starts = {}
    for atom, residue_index in enumerate(chain.atom_residue):
        starts.setdefault(int(residue_index), []).append(atom)
    for residue_index, residue in enumerate(chain.residues):
        atoms = starts.get(residue_index, [])
        if not atoms:
            continue
        names = [block.names[a] for a in atoms]
        index = dict(zip(names, atoms))
        hydrogens = _attached_hydrogens(residue, names, chain.coords[atoms], data.built)
        for name, hs in hydrogens.items():
            block.hydrogens[index[name]] = hs
        if not chain.is_protein:
            for atom in atoms:
                if block.elements[atom] in ('N', 'O'):
                    block.donor[atom] = block.acceptor[atom] = True
            continue
        standard = residue.name in HEAVY_ATOMS
        n_terminus = residue.previous is None and residue.label_seq == 1
        uncertain = _uncertain(data, residue) if residue.name in ('ASN', 'GLN', 'HIS') else False
        polar = SIDE_CHAIN_POLAR.get(residue.name, {}) if standard else {}
        for name, atom in index.items():
            element = block.elements[atom]
            if name == 'N':
                if residue.name == 'PRO' and not n_terminus:
                    continue
                block.donor[atom] = True
                if n_terminus:
                    block.rotor[atom] = True
                else:
                    block.fixed[atom] = True
            elif name in ('O', 'OXT'):
                block.acceptor[atom] = True
            elif standard:
                kind = polar.get(name)
                if kind in (_HYDROXYL, _THIOL):
                    block.donor[atom] = block.acceptor[atom] = block.rotor[atom] = True
                elif kind == _ACCEPTOR:
                    block.acceptor[atom] = True
                elif kind == _AMIDE_O:
                    block.acceptor[atom] = True
                    block.ambiguity[atom] = AMIDE_FLIP if uncertain else None
                elif kind == _AMIDE_N:
                    block.donor[atom] = block.fixed[atom] = True
                    block.ambiguity[atom] = AMIDE_FLIP if uncertain else None
                elif kind == _AMINE:
                    block.donor[atom] = block.rotor[atom] = True
                elif kind == _NH:
                    block.donor[atom] = block.fixed[atom] = True
                elif kind == _HIS:
                    block.fixed[atom] = True
                    if uncertain:
                        block.donor[atom] = block.acceptor[atom] = True
                        block.ambiguity[atom] = HIS_TAUTOMER
                    elif name in hydrogens:
                        block.donor[atom] = True
                    else:
                        block.acceptor[atom] = True
            elif element in ('N', 'O'):  # non-standard residue: by element
                block.donor[atom] = block.acceptor[atom] = True
        # Salt bridge groups
        if standard:
            if residue.name in CATIONS and all(n in index for n in CATIONS[residue.name]):
                ambiguity = None
                if residue.name == 'HIS':
                    if uncertain:
                        ambiguity = HIS_TAUTOMER
                    elif not all(n in hydrogens for n in CATIONS['HIS']):
                        ambiguity = HIS_NEUTRAL
                block.groups.append(('cation', residue_index, [index[n] for n in CATIONS[residue.name]], ambiguity))
            if residue.name in ANIONS and all(n in index for n in ANIONS[residue.name]):
                block.groups.append(('anion', residue_index, [index[n] for n in ANIONS[residue.name]], None))
            if n_terminus and 'N' in index:
                block.groups.append(('cation', residue_index, [index['N']], None))
            if 'OXT' in index and 'O' in index:
                block.groups.append(('anion', residue_index, [index['O'], index['OXT']], None))
            if residue.name in PI_CATIONS and PI_CATIONS[residue.name] in index:
                block.pi_cations.append(index[PI_CATIONS[residue.name]])
        if residue.name in RINGS:
            for ring in residue_rings(residue):
                block.rings.append((residue_index, ring['ring_name'], ring['centroid'], ring['normal']))
        if residue.name in PI_GROUPS and all(n in index for n in PI_GROUPS[residue.name][1]):
            group_name, names = PI_GROUPS[residue.name]
            centroid, normal, _ = ring_plane(np.array([residue.atoms[n] for n in names]))
            block.pi_groups.append((residue_index, group_name, centroid, normal))
        # X-H sites: every heavy atom with an H (N, O, S, C), and hydroxyls and thiols without one
        for name, atom in index.items():
            element = block.elements[atom]
            if element in ('N', 'O', 'S', 'C') and (name in hydrogens or (block.rotor[atom] and element in ('O', 'S'))):
                block.xh.append(atom)
    return _finish(block)


def hetero_block(subchain: str, residues: list) -> Block:
    coords = np.concatenate([r.coords for r in residues]) if residues else np.zeros((0, 3))
    names = [name for r in residues for name in r.atom_names]
    elements = [e for r in residues for e in r.elements]
    res = np.array([i for i, r in enumerate(residues) for _ in r.atom_names], dtype=int)
    kinds = [r.kind for r in residues for _ in r.atom_names]
    polar = np.array([e in ('N', 'O') for e in elements], dtype=bool)
    n = len(names)
    block = Block(subchain=subchain, residues=residues, coords=coords, names=names, elements=elements, res=res,
                  kinds=kinds, is_protein=False, donor=polar.copy(), acceptor=polar.copy(), fixed=np.zeros(n, bool),
                  rotor=np.zeros(n, bool), ambiguity=[None] * n, hydrogens={})
    return _finish(block)


# ----------------------------------------------------------------------------------------------------------
# Geometry helpers
# ----------------------------------------------------------------------------------------------------------

def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> Optional[float]:
    """ The angle a-b-c at b, degrees; None if a point is missing. """

    if a is None or c is None:
        return None
    (ax, ay, az), (bx, by, bz), (cx, cy, cz) = a.tolist(), b.tolist(), c.tolist()
    ux, uy, uz, vx, vy, vz = ax - bx, ay - by, az - bz, cx - bx, cy - by, cz - bz
    norm = math.sqrt((ux * ux + uy * uy + uz * uz) * (vx * vx + vy * vy + vz * vz))
    if not norm > 0:  # zero, or NaN (no antecedent)
        return None
    return math.degrees(math.acos(max(-1.0, min(1.0, (ux * vx + uy * vy + uz * vz) / norm))))


def _ring_measures(point: np.ndarray, centroid: np.ndarray, normal: np.ndarray) -> dict:
    to_point = point - centroid
    distance = float(np.linalg.norm(to_point))
    height = float(abs(np.dot(to_point, normal)))
    offset = float(np.sqrt(max(distance ** 2 - height ** 2, 0.0)))
    theta = float(np.degrees(np.arccos(np.clip(height / max(distance, 1e-9), 0.0, 1.0))))
    return {'distance': distance, 'height': height, 'offset': offset, 'theta': theta}


class _Placed:
    """ A block's copy, possibly moved into another copy's frame by (rotation, translation). """

    def __init__(self, block: Block, copy: Copy, rotation: np.ndarray = None, translation: np.ndarray = None):
        self.block, self.copy = block, copy
        self.rotation = np.eye(3) if rotation is None else rotation
        self.translation = np.zeros(3) if translation is None else translation
        self._coords = None

    def move(self, points: np.ndarray) -> np.ndarray:
        return points @ self.rotation.T + self.translation

    @property
    def coords(self) -> np.ndarray:
        if self._coords is None:
            self._coords = self.move(self.block.coords)
        return self._coords

    def h(self, atom: int) -> list:
        return [(name, self.move(position)) for name, position in self.block.hydrogens.get(atom, [])]

    def antecedent(self, atom: int) -> np.ndarray:
        return self.move(self.block.antecedent[atom])


def _relative(home: Copy, other: Copy) -> tuple:
    """ The transform from home's asymmetric-unit frame into other's. """

    rotation = other.rotation.T @ home.rotation
    translation = other.rotation.T @ (home.translation - other.translation)
    return rotation, translation


# ----------------------------------------------------------------------------------------------------------
# Rows
# ----------------------------------------------------------------------------------------------------------

class _Rows:
    def __init__(self, data, assembly_id: str, recorded: dict):
        self.pdb_id, self.assembly_id, self.recorded = data.pdb_id, assembly_id, recorded
        self.rows = []

    @staticmethod
    def side(prefix: str, block: Block, atom: Optional[int], copy: Copy, role: str, residue_index: int = None,
             atom_name: str = None, h_atom: str = None, ambiguity: str = None) -> dict:
        residue = block.residues[block.res[atom] if atom is not None else residue_index]
        values = residue.key(prefix)
        values.update({prefix + 'atom': atom_name if atom is None else block.names[atom],
                       prefix + 'element': None if atom is None else block.elements[atom],
                       prefix + 'kind': block.kinds[atom] if atom is not None else
                       (PROTEIN_KIND if block.is_protein else POLYMER_KIND),
                       prefix + 'operator': copy.operator, prefix + 'role': role, prefix + 'h_atom': h_atom,
                       prefix + 'ambiguity': ambiguity})
        return values

    def add(self, kind: str, a: dict, b: dict, same_copy: bool, mirror: bool, **measures):
        row = {'pdb_id': self.pdb_id, 'assembly_id': self.assembly_id, 'kind': kind}
        row.update(a)
        row.update(b)
        for name in ('distance', 'h_distance', 'angle', 'donor_angle', 'acceptor_angle', 'group_distance', 'height',
                     'offset', 'theta', 'h_offset'):
            value = measures.get(name)
            row[name] = None if value is None else float(value)
        polymer = b['b_kind'] in (PROTEIN_KIND, POLYMER_KIND)
        row['interchain'] = (not same_copy) if polymer else None
        row['seq_sep'] = b['b_label_seq_id'] - a['a_label_seq_id'] \
            if same_copy and b['b_label_seq_id'] is not None and a['a_label_seq_id'] is not None else None
        row['mirror'] = mirror
        row['recorded'] = None
        if kind in ('covalent', 'disulfide', 'metal'):
            keys = frozenset((link_key(a['a_label_asym_id'], a['a_auth_seq_id'], a['a_ins_code'], a['a_atom']),
                              link_key(b['b_label_asym_id'], b['b_auth_seq_id'], b['b_ins_code'], b['b_atom'])))
            row['recorded'] = keys in self.recorded
        self.rows.append(row)


def _key(block: Block, atom: int) -> tuple:
    residue = block.residues[block.res[atom]]
    return (residue.subchain, residue.label_seq if residue.label_seq is not None else -1, residue.auth_seq,
            block.names[atom])


def _same_residue(home: _Placed, other: _Placed, same_copy: bool, i: int, j: int) -> bool:
    return same_copy and home.block.res[i] == other.block.res[j]


def _peptide_neighbours(home: _Placed, other: _Placed, same_copy: bool, i: int, j: int) -> bool:
    """ Atoms of two residues joined by a peptide bond that are within two bonds: C-N, O...N. """

    if not same_copy or not home.block.is_protein:
        return False
    ri, rj = home.block.residues[home.block.res[i]], other.block.residues[other.block.res[j]]
    ni, nj = home.block.names[i], other.block.names[j]
    if ri.next is rj:
        return ni in ('C', 'O') and nj == 'N'
    if rj.next is ri:
        return nj in ('C', 'O') and ni == 'N'
    return False


_BACKBONE = ('N', 'CA', 'C', 'O')


def _linked_backbone(home: _Placed, other: _Placed, same_copy: bool, i: int, j: int) -> bool:
    """ A backbone atom of one of two residues joined by a peptide bond, with any atom of the other: such
    pairs are never crosslinks (short ones are poor geometry, as C(i)-CA(i+1) at 1.6 Å in 4HHB). """

    if not same_copy or not home.block.is_protein:
        return False
    ri, rj = home.block.residues[home.block.res[i]], other.block.residues[other.block.res[j]]
    if ri.next is not rj and rj.next is not ri:
        return False
    return home.block.names[i] in _BACKBONE or other.block.names[j] in _BACKBONE


def _pairs(tree_and_index, points: np.ndarray, radius: float) -> list:
    """ [(index into points, atom index of the tree's block)] within radius. """

    tree, index = tree_and_index
    if tree is None or len(points) == 0:
        return []
    found = []
    for i, hits in enumerate(tree.query_ball_point(points, radius)):
        found.extend((i, int(index[j])) for j in hits)
    return found


def _covalent(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool, disulfide_only: bool = False):
    hb, ob = home.block, other.block
    tolerance = PARAMETERS['covalent_tolerance']
    reach = 2 * max(hb.cov_radius.max(initial=0), ob.cov_radius.max(initial=0)) + tolerance
    home_mask = ~hb.metal
    if disulfide_only:
        home_mask = np.array([n == 'SG' for n in hb.names]) & home_mask
    home_atoms = np.nonzero(home_mask)[0]
    other_tree = ob.subset('heavy', ~ob.metal)
    found = []
    for k, j in _pairs(other_tree, home.coords[home_atoms], reach):
        i = int(home_atoms[k])
        if _same_residue(home, other, same_copy, i, j) or _linked_backbone(home, other, same_copy, i, j):
            continue
        distance = float(np.linalg.norm(home.coords[i] - ob.coords[j]))
        if distance > hb.cov_radius[i] + ob.cov_radius[j] + tolerance:
            continue
        disulfide = hb.names[i] == 'SG' and ob.names[j] == 'SG' and \
            hb.residues[hb.res[i]].name == 'CYS' and ob.residues[ob.res[j]].name == 'CYS'
        if disulfide_only:
            if disulfide:
                found.append((i, j))
            continue
        mirror = ob.is_protein and _key(hb, i) > _key(ob, j)
        rows.add('disulfide' if disulfide else 'covalent', rows.side('a_', hb, i, home.copy, 'bonded'),
                 rows.side('b_', ob, j, other.copy, 'bonded'), same_copy, mirror, distance=distance)
    return found


def _is_donor(block: Block, atom: int) -> bool:
    return bool(block.donor[atom]) and atom not in block.disulfide


def _hbond(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool):
    hb, ob = home.block, other.block
    p = PARAMETERS
    home_atoms = np.nonzero(hb.donor | hb.acceptor)[0]
    other_tree = ob.subset('polar', ob.donor | ob.acceptor)
    for k, j in _pairs(other_tree, home.coords[home_atoms], p['hbond_max_da']):
        i = int(home_atoms[k])
        if _same_residue(home, other, same_copy, i, j) or _peptide_neighbours(home, other, same_copy, i, j):
            continue
        distance = float(np.linalg.norm(home.coords[i] - ob.coords[j]))
        if distance <= hb.cov_radius[i] + ob.cov_radius[j] + p['covalent_tolerance']:
            continue  # bonded
        for a_is_donor in (True, False):
            if a_is_donor and not (_is_donor(hb, i) and ob.acceptor[j]):
                continue
            if not a_is_donor and not (hb.acceptor[i] and _is_donor(ob, j)):
                continue
            if a_is_donor:
                d_block, d_atom, d_xyz, d_h = hb, i, home.coords[i], home.h(i)
                d_ante = home.antecedent(i)
                a_block, a_atom, a_xyz, a_ante = ob, j, ob.coords[j], ob.antecedent[j]
            else:
                d_block, d_atom, d_xyz, d_h = ob, j, ob.coords[j], [(n, x) for n, x in ob.hydrogens.get(j, [])]
                d_ante = ob.antecedent[j]
                a_block, a_atom, a_xyz, a_ante = hb, i, home.coords[i], home.antecedent(i)
            h_name = h_distance = angle = None
            if d_h:
                distances = [np.linalg.norm(x - a_xyz) for _, x in d_h]
                best = int(np.argmin(distances))
                h_name, h_distance = d_h[best][0], float(distances[best])
                angle = _angle(d_xyz, d_h[best][1], a_xyz)
                if d_block.fixed[d_atom] and (h_distance > p['hbond_max_ha'] or angle < p['hbond_min_dha']):
                    continue
            donor_ambiguity = ROTOR if d_block.rotor[d_atom] else d_block.ambiguity[d_atom]
            acceptor_ambiguity = a_block.ambiguity[a_atom]
            if a_is_donor:
                a = rows.side('a_', hb, i, home.copy, 'donor', h_atom=h_name, ambiguity=donor_ambiguity)
                b = rows.side('b_', ob, j, other.copy, 'acceptor', ambiguity=acceptor_ambiguity)
            else:
                a = rows.side('a_', hb, i, home.copy, 'acceptor', ambiguity=acceptor_ambiguity)
                b = rows.side('b_', ob, j, other.copy, 'donor', h_atom=h_name, ambiguity=donor_ambiguity)
            rows.add('hbond', a, b, same_copy, mirror=(not a_is_donor) and ob.is_protein, distance=distance,
                     h_distance=h_distance, angle=angle, donor_angle=_angle(d_ante, d_xyz, a_xyz),
                     acceptor_angle=_angle(d_xyz, a_xyz, a_ante))


def _metal(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool):
    hb, ob = home.block, other.block
    if not ob.metal.any():
        return
    home_atoms = np.array([k for k, e in enumerate(hb.elements) if e not in ('C', 'H') and not hb.metal[k]], dtype=int)
    for k, j in _pairs(ob.subset('metal', ob.metal), home.coords[home_atoms], PARAMETERS['metal_max']):
        i = int(home_atoms[k])
        hs = hb.hydrogens.get(i, [])
        distance = float(np.linalg.norm(home.coords[i] - ob.coords[j]))
        rows.add('metal', rows.side('a_', hb, i, home.copy, 'ligand', h_atom=hs[0][0] if hs else None,
                                    ambiguity=hb.ambiguity[i]),
                 rows.side('b_', ob, j, other.copy, 'metal'), same_copy, False, distance=distance)


def _salt_bridges(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool):
    hb, ob = home.block, other.block
    if not hb.groups or not ob.groups:
        return
    limit = PARAMETERS['salt_bridge_max']
    centers = ob.tree('groups', lambda: (np.array([ob.coords[g[2]].mean(axis=0) for g in ob.groups]),
                                         np.arange(len(ob.groups))))
    home_centers = np.array([home.coords[g[2]].mean(axis=0) for g in hb.groups])
    # Atoms of a group are within 2 Å of its centre, so closest N...O <= limit means centres <= limit + 4 Å
    for g, o in _pairs(centers, home_centers, limit + 4.0):
        role, h_res, h_atoms, h_ambiguity = hb.groups[g]
        o_role, o_res, o_atoms, o_ambiguity = ob.groups[o]
        if o_role == role or (same_copy and o_res == h_res):
            continue
        h_xyz, o_xyz = home.coords[h_atoms], ob.coords[o_atoms]
        center = float(np.linalg.norm(home_centers[g] - o_xyz.mean(axis=0)))
        distances = np.linalg.norm(h_xyz[:, None] - o_xyz[None], axis=-1)
        k, m = np.unravel_index(int(np.argmin(distances)), distances.shape)
        closest = float(distances[k, m])
        if closest > limit and center > limit:
            continue
        rows.add('salt_bridge', rows.side('a_', hb, h_atoms[k], home.copy, role, ambiguity=h_ambiguity),
                 rows.side('b_', ob, o_atoms[m], other.copy, o_role, ambiguity=o_ambiguity), same_copy,
                 mirror=role == 'anion', distance=closest, group_distance=center)


def _xh_ring(rows, x_block, x_atom, x_xyz, hs, x_copy, ring, ring_block, ring_xyz, normal, ring_copy, same_copy,
             x_is_a, kind='xh_pi'):
    """ One X-H...pi row (or ch_pi, to a PI_GROUPS plane), if it meets the criteria. """

    p = PARAMETERS
    if x_atom in x_block.disulfide:
        return
    residue_index, ring_name = ring[0], ring[1]
    measures = _ring_measures(x_xyz, ring_xyz, normal)
    carbon = x_block.elements[x_atom] == 'C'
    if measures['distance'] > (p['ch_pi_max'] if carbon else p['xh_pi_max']):
        return
    h_name = h_distance = angle = h_offset = None
    if hs:
        distances = [np.linalg.norm(x - ring_xyz) for _, x in hs]
        best = int(np.argmin(distances))
        h_name, h_distance = hs[best][0], float(distances[best])
        angle = _angle(x_xyz, hs[best][1], ring_xyz)
        h_offset = _ring_measures(hs[best][1], ring_xyz, normal)['offset']
    if carbon and (angle is None or angle < p['ch_pi_min_angle']):
        return
    if not carbon and x_block.fixed[x_atom] and angle is not None and angle < p['xh_pi_min_angle']:
        return
    ambiguity = ROTOR if x_block.rotor[x_atom] else x_block.ambiguity[x_atom]
    x_side = rows.side('a_' if x_is_a else 'b_', x_block, x_atom, x_copy, 'xh', h_atom=h_name, ambiguity=ambiguity)
    ring_side = rows.side('b_' if x_is_a else 'a_', ring_block, None, ring_copy, 'ring', residue_index=residue_index,
                          atom_name=ring_name)
    a, b = (x_side, ring_side) if x_is_a else (ring_side, x_side)
    rows.add(kind, a, b, same_copy, mirror=not x_is_a, h_distance=h_distance, angle=angle, h_offset=h_offset,
             **measures)


def _cation_ring(rows, c_block, c_atom, c_xyz, c_copy, ring, ring_block, ring_xyz, normal, ring_copy, same_copy,
                 cation_is_a):
    measures = _ring_measures(c_xyz, ring_xyz, normal)
    if measures['distance'] > PARAMETERS['cation_pi_max']:
        return
    cation = rows.side('a_' if cation_is_a else 'b_', c_block, c_atom, c_copy, 'cation')
    ring_side = rows.side('b_' if cation_is_a else 'a_', ring_block, None, ring_copy, 'ring', residue_index=ring[0],
                          atom_name=ring[1])
    a, b = (cation, ring_side) if cation_is_a else (ring_side, cation)
    rows.add('cation_pi', a, b, same_copy, mirror=not cation_is_a, **measures)


def _pi(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool):
    hb, ob = home.block, other.block
    if not hb.is_protein or not ob.is_protein:
        return
    reach = max(PARAMETERS['xh_pi_max'], PARAMETERS['ch_pi_max'])
    # Home X-H (and cations) to the other copy's rings
    if ob.rings:
        tree = ob.tree('rings', lambda: (np.array([r[2] for r in ob.rings]), np.arange(len(ob.rings))))
        for k, r in _pairs(tree, home.coords[hb.xh] if hb.xh else np.zeros((0, 3)), reach):
            i, ring = hb.xh[k], ob.rings[r]
            if same_copy and hb.res[i] == ring[0]:
                continue
            _xh_ring(rows, hb, i, home.coords[i], home.h(i), home.copy, ring, ob, ring[2], ring[3], other.copy,
                     same_copy, True)
        for k, r in _pairs(tree, home.coords[hb.pi_cations] if hb.pi_cations else np.zeros((0, 3)),
                           PARAMETERS['cation_pi_max']):
            i, ring = hb.pi_cations[k], ob.rings[r]
            if same_copy and hb.res[i] == ring[0]:
                continue
            _cation_ring(rows, hb, i, home.coords[i], home.copy, ring, ob, ring[2], ring[3], other.copy, same_copy,
                         True)
    # Home rings to the other copy's X-H (and cations)
    if hb.rings:
        centroids = home.move(np.array([r[2] for r in hb.rings]))
        normals = np.array([r[3] for r in hb.rings]) @ home.rotation.T
        if ob.xh:
            xh_tree = ob.tree('xh', lambda: (ob.coords[ob.xh], ob.xh))
            for r, j in _pairs(xh_tree, centroids, reach):
                ring = hb.rings[r]
                if same_copy and ob.res[j] == ring[0]:
                    continue
                _xh_ring(rows, ob, j, ob.coords[j], ob.hydrogens.get(j, []), other.copy, ring, hb, centroids[r],
                         normals[r], home.copy, same_copy, False)
        if ob.pi_cations:
            cation_tree = ob.tree('cations', lambda: (ob.coords[ob.pi_cations], ob.pi_cations))
            for r, j in _pairs(cation_tree, centroids, PARAMETERS['cation_pi_max']):
                ring = hb.rings[r]
                if same_copy and ob.res[j] == ring[0]:
                    continue
                _cation_ring(rows, ob, j, ob.coords[j], other.copy, ring, hb, centroids[r], normals[r], home.copy,
                             same_copy, False)
    _ch_groups(rows, home, other, same_copy)


def _ch_groups(rows: _Rows, home: _Placed, other: _Placed, same_copy: bool):
    """ C-H...pi to the amide, carboxylate and guanidinium planes (kind ch_pi), both ways round. """

    hb, ob = home.block, other.block
    reach = PARAMETERS['ch_pi_max']
    home_ch = [i for i in hb.xh if hb.elements[i] == 'C']
    if ob.pi_groups and home_ch:
        tree = ob.tree('pi_groups', lambda: (np.array([g[2] for g in ob.pi_groups]), np.arange(len(ob.pi_groups))))
        for k, g in _pairs(tree, home.coords[home_ch], reach):
            i, group = home_ch[k], ob.pi_groups[g]
            if same_copy and hb.res[i] == group[0]:
                continue
            _xh_ring(rows, hb, i, home.coords[i], home.h(i), home.copy, group, ob, group[2], group[3], other.copy,
                     same_copy, True, kind='ch_pi')
    other_ch = [j for j in ob.xh if ob.elements[j] == 'C']
    if hb.pi_groups and other_ch:
        centroids = home.move(np.array([g[2] for g in hb.pi_groups]))
        normals = np.array([g[3] for g in hb.pi_groups]) @ home.rotation.T
        ch_tree = ob.tree('ch', lambda: (ob.coords[other_ch], np.array(other_ch)))
        for r, j in _pairs(ch_tree, centroids, reach):
            group = hb.pi_groups[r]
            if same_copy and ob.res[j] == group[0]:
                continue
            _xh_ring(rows, ob, j, ob.coords[j], ob.hydrogens.get(j, []), other.copy, group, hb, centroids[r],
                     normals[r], home.copy, same_copy, False, kind='ch_pi')


# ----------------------------------------------------------------------------------------------------------
# The entry
# ----------------------------------------------------------------------------------------------------------

_REACH = 8.0  # Å beyond two blocks' bounding spheres, enough for every criterion above


def _context_pairs(context, blocks: dict, het_copies: list):
    """ (home _Placed, other _Placed moved into home's frame... ) for every home chain and every copy
    near it. Both are expressed in the other copy's asymmetric-unit frame: home is moved. """

    copies = [c for c in context.copies if c.subchain in blocks] + het_copies
    for subchain, home_copy in context.home.items():
        hb = blocks[subchain]
        for other_copy in copies:
            ob = blocks[other_copy.subchain]
            if not len(ob.coords):
                continue
            rotation, translation = _relative(home_copy, other_copy)
            center = hb.center @ rotation.T + translation
            if np.linalg.norm(center - ob.center) > hb.radius + ob.radius + _REACH:
                continue
            same_copy = other_copy.subchain == subchain and other_copy.operator == home_copy.operator
            yield _Placed(hb, home_copy, rotation, translation), _Placed(ob, other_copy), same_copy


def build_blocks(data) -> tuple[dict, dict]:
    """ ({label_asym_id: Block} for every polymer chain and non-polymer subchain, {subchain: [HetResidue]}). """

    elements = _polymer_elements(data.structure)
    blocks = {}
    for chain in data.chains:
        chain_elements = elements.get(chain.subchain, [])
        if len(chain_elements) != len(chain.atom_names):  # should not happen; fall back on the names
            chain_elements = [n[:2].capitalize() if n[:2] in ('SE', 'ZN', 'FE') else n[0] for n in chain.atom_names]
        blocks[chain.subchain] = polymer_block(data, chain, chain_elements)
    hetero = hetero_residues(data)
    for subchain, residues in hetero.items():
        blocks[subchain] = hetero_block(subchain, residues)
    return blocks, hetero


def run(data) -> dict:
    blocks, hetero = build_blocks(data)
    recorded = recorded_pairs(struct_conn(data.file.block))
    contexts = [(context, hetero_copies(data.structure, context.assembly_id, hetero)) for context in data.contexts]

    # First: the disulfides, so that a Cys SG in one is not taken as an H-bond donor
    for context, het_copies in contexts:
        for home, other, same_copy in _context_pairs(context, blocks, het_copies):
            for i, j in _covalent(None, home, other, same_copy, disulfide_only=True):
                home.block.disulfide.add(i)
                other.block.disulfide.add(j)

    interactions = []
    for context, het_copies in contexts:
        rows = _Rows(data, context.assembly_id, recorded)
        for home, other, same_copy in _context_pairs(context, blocks, het_copies):
            _covalent(rows, home, other, same_copy)
            _hbond(rows, home, other, same_copy)
            _metal(rows, home, other, same_copy)
            _salt_bridges(rows, home, other, same_copy)
            _pi(rows, home, other, same_copy)
        interactions.extend(rows.rows)
    return {'interactions': interactions, 'metal_coordination': metal_coordination(data, blocks, hetero, recorded)}


# ----------------------------------------------------------------------------------------------------------
# Metal coordination
# ----------------------------------------------------------------------------------------------------------

def _metal_contexts(data, blocks: dict, hetero: dict) -> list:
    """ [(assembly_id, [Copy] of every block, {metal subchain: its reference Copy})]. """

    metal_subchains = [s for s in hetero if blocks[s].metal.any()]
    placed, result = set(), []
    # The nucleic acids' assemblies after the proteins': for metals only they have, and entries without protein
    for context in data.contexts + data.nucleic_contexts:
        listed = assembly_subchains(data.structure, context.assembly_id)
        mine = [s for s in metal_subchains if s not in placed and (listed is None or s in listed)]
        if not mine:
            continue
        copies = [c for c in context.copies if c.subchain in blocks] + \
            hetero_copies(data.structure, context.assembly_id, hetero)
        homes = {}
        for subchain in mine:
            candidates = [c for c in copies if c.subchain == subchain]
            if candidates:
                homes[subchain] = next((c for c in candidates if c.is_identity), candidates[0])
                placed.add(subchain)
        if homes:
            result.append((context.assembly_id, copies, homes))
    remaining = [s for s in metal_subchains if s not in placed]
    if remaining:
        identity = [Copy(s, '1', np.eye(3), np.zeros(3)) for s in blocks]
        result.append(('asym', identity, {c.subchain: c for c in identity if c.subchain in remaining}))
    return result


def metal_coordination(data, blocks: dict, hetero: dict, recorded: dict) -> list[dict]:
    rows = []
    reach = max(PARAMETERS['metal_max'], PARAMETERS['metal_carbon_max'])
    for assembly_id, copies, homes in _metal_contexts(data, blocks, hetero):
        for subchain, home_copy in homes.items():
            mb = blocks[subchain]
            metals = np.nonzero(mb.metal)[0]
            for other_copy in copies:
                ob = blocks[other_copy.subchain]
                if not len(ob.coords):
                    continue
                rotation, translation = _relative(home_copy, other_copy)
                points = mb.coords[metals] @ rotation.T + translation
                same_copy = other_copy.subchain == subchain and other_copy.operator == home_copy.operator
                for k, j in _pairs(ob.subset('all', np.ones(len(ob.coords), bool)), points, reach):
                    m = int(metals[k])
                    if same_copy and m == j:
                        continue
                    distance = float(np.linalg.norm(points[k] - ob.coords[j]))
                    if ob.elements[j] == 'C' and distance > PARAMETERS['metal_carbon_max']:
                        continue
                    if ob.elements[j] != 'C' and distance > PARAMETERS['metal_max']:
                        continue
                    metal_residue, partner = mb.residues[mb.res[m]], ob.residues[ob.res[j]]
                    row = {'pdb_id': data.pdb_id, 'assembly_id': assembly_id}
                    key = metal_residue.key('metal_')
                    del key['metal_label_seq_id']
                    row.update(key)
                    row.update({'metal_atom': mb.names[m], 'metal_element': mb.elements[m],
                                'metal_kind': mb.kinds[m], 'metal_operator': home_copy.operator})
                    row.update(partner.key('partner_'))
                    row.update({'partner_atom': ob.names[j], 'partner_element': ob.elements[j],
                                'partner_kind': ob.kinds[j], 'partner_operator': other_copy.operator,
                                'distance': distance,
                                'same_residue': same_copy and mb.res[m] == ob.res[j],
                                'recorded': frozenset((
                                    link_key(metal_residue.subchain, metal_residue.auth_seq, metal_residue.ins_code,
                                             mb.names[m]),
                                    link_key(partner.subchain, partner.auth_seq, partner.ins_code, ob.names[j])))
                                in recorded})
                    rows.append(row)
    return rows


STAGE = EntryStage(name='interactions', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
