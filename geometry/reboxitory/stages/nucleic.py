""" Nucleic acids: the RNA and DNA chains of an entry, and, in every model, what stacks on their bases
and what hydrogen bonds to them (protein or nucleic acid). TODO.md: L.

The protein tables (interactions, rings, contacts) are about protein chains, and for model 1. An NMR
structure of a protein-RNA complex is read the other way round: which side chains stack on which
bases, and which hydrogen bonds are there, in how many of the models. So these tables are for the
nucleic acid chains, and have every model.

Coordinates are the deposited heavy atoms (sidechains.deposited_structure), as in ensembles.py: Reduce
decides its Asn/Gln/His flips model by model, which would show up here as contacts that come and go.
The hydrogens of donors whose heavy atoms fix them (base N-H and NH2; protein backbone N-H, Trp, Arg,
Asn, Gln) are placed on the heavy atoms in each model, so the rows don't depend on Reduce either.

Each nucleic acid chain is at home in one assembly (structure.build_contexts), and its atoms are
compared with those of every polymer chain copy in that assembly, a pair of chain copies at a time in
the other copy's asymmetric-unit frame (as interactions.py does): no tree of a whole assembly is built.

Which atoms of a base are donors and acceptors follows from the usual keto/amino forms: A N6-H2; N1, N3,
N7. G N1-H, N2-H2; O6, N3, N7. C N4-H2; O2, N3. U and T N3-H; O2, O4. A protonated A (N1) or C (N3) is a
donor there only if the file has that hydrogen in the model. H61, H41 and H21 are the amino hydrogens
on the Watson-Crick side (as 180 of 190 amino groups checked in 12 deposited NMR entries have it).
"""

from dataclasses import dataclass, field
from typing import Optional

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from reboxitory.chemistry import (AMBIGUITY_AMIDE_FLIP, AMBIGUITY_HIS, AMBIGUITY_ROTOR, HEAVY_ATOMS, NH_BOND_LENGTH,
                                   NUCLEIC_RING_CYCLES, PEPTIDE_BOND_MAX)
from reboxitory.columns import B, F, I, LS, RESIDUE_KEY, S, prefixed
from reboxitory.geometry import place_bisector, place_dihedral, ring_plane
from reboxitory.stages import EntryStage
from reboxitory.stages.interactions import (_ACCEPTOR, _AMIDE_N, _AMIDE_O, _AMINE, _HIS, _HYDROXYL, _NH, _THIOL,
                                            PI_GROUPS, SIDE_CHAIN_POLAR)

ENABLED = True

# Geometric criteria for storing a row (generous: queries tighten them); part of the work cache key.
PARAMETERS = {
    # Stacking: between the two centroids, Å, and the smaller of the two offsets, Å (leaves out coplanar
    #  neighbours, such as the two bases of a pair)
    'stack_max_distance': 6.0,
    'stack_max_offset': 4.0,
    # Hydrogen bonds: donor heavy atom to acceptor, Å; and, for donors with a fixed H, H to acceptor (Å)
    #  and the D-H...A angle (degrees). The same values as interactions
    'hbond_max_da': 4.1,
    'hbond_max_ha': 3.0,
    'hbond_min_dha': 90.0,
    # Closer than this, Å, two polar atoms are bonded (or clash)
    'hbond_min_da': 1.8,
    # A modified nucleotide's ring counts as aromatic when its atoms are this close to a plane, RMS, Å
    #  (dihydrouridine's is not)
    'modified_planarity_max': 0.1,
    # A ring N or O with this many heavy atoms within bond_max (Å) can't donate or accept (N9 of a purine)
    'modified_full_valence': 3,
    'bond_max': 1.75,
}

PROTEIN_KIND, NUCLEIC_KIND = 'protein', 'nucleic'
BY_ELEMENT = 'by_element'
GUANIDINIUM, GUANIDINIUM_ATOMS = PI_GROUPS['ARG']

_PURINE_ATOMS = ('N1', 'C2', 'N3', 'C4', 'C5', 'C6', 'N7', 'C8', 'N9')
_PYRIMIDINE_ATOMS = ('N1', 'C2', 'N3', 'C4', 'C5', 'C6')
# Base donors: name -> [(H, placement)], placement as chemistry.SIDECHAIN_NH's; and base acceptors
_IMINO_PURINE = [('H1', ('bisector', ('C2', 'C6')))]
_IMINO_PYRIMIDINE = [('H3', ('bisector', ('C2', 'C4')))]


def _amino(first: str, second: str, a: str, b: str) -> list:
    """ An NH2 on carbon b: `first` on the side of b's neighbour a. """

    return [(first, ('dihedral', (a, b), 120.0, 0.0)), (second, ('dihedral', (a, b), 120.0, 180.0))]


BASE_DONORS = {
    'A': {'N6': _amino('H61', 'H62', 'N1', 'C6')},
    'G': {'N1': _IMINO_PURINE, 'N2': _amino('H21', 'H22', 'N1', 'C2')},
    'C': {'N4': _amino('H41', 'H42', 'N3', 'C4')},
    'U': {'N3': _IMINO_PYRIMIDINE},
}
BASE_ACCEPTORS = {'A': ('N1', 'N3', 'N7'), 'G': ('O6', 'N3', 'N7'), 'C': ('O2', 'N3'), 'U': ('O2', 'O4')}
# Donors only when the file has the hydrogen
PROTONATED = {'A': ('N1', _IMINO_PURINE), 'C': ('N3', _IMINO_PYRIMIDINE)}
STANDARD = {'A': 'A', 'DA': 'A', 'G': 'G', 'DG': 'G', 'C': 'C', 'DC': 'C', 'U': 'U', 'DU': 'U', 'DT': 'U'}
PHOSPHATE = frozenset(('OP1', 'OP2', 'OP3'))
SUGAR = frozenset(("O2'", "O3'", "O4'", "O5'"))
_RING_NAMES = {'A': ('ADE6', 'ADE5'), 'G': ('GUA6', 'GUA5'), 'C': ('CYT',), 'U': ('URA',), 'T': ('THY',)}

_KEY = RESIDUE_KEY[1:]
_MODEL = [
    ('pdb_id', S, 'PDB ID.'),
    ('model', I, 'Model number, from 1, in file order (as ring_protons.model). entries.n_models_used is how many the '
                 'entry has.'),
    ('assembly_id', S, 'The assembly that side a\'s chain is in (or "asym"); nucleic_chains.assembly_id.'),
]
_B_KIND = ('b_kind', S, '"protein" or "nucleic".')
_B_OPERATOR = ('b_operator', S, 'Assembly operator of side b\'s copy (side a is the chain\'s reference copy).')
_INTERCHAIN = ('interchain', B, 'Side b is in another chain, or another copy of the same chain.')
_SEQ_SEP = ('seq_sep', I, 'b_label_seq_id - a_label_seq_id within one chain copy; null otherwise.')
_MIRROR = ('mirror', B, 'Side b is a nucleic acid too, and the same pair is also listed the other way round: '
                        'add NOT mirror to count each pair once. Always false for protein partners.')
_SOURCE = ('Every model. Deposited heavy atoms (first alternate conformation, before any Reduce flip). Side a is '
           'always a nucleotide; side b is a nucleotide or an amino acid of any chain copy in the assembly. Ligands, '
           'ions and water are not included.')
_PER_MODEL = ('To ask in how many models something is there, GROUP BY the two residues and compare count(DISTINCT '
              'model) with entries.n_models_used. The models show the spread of the calculation, not measured '
              'occupancies.')

TABLES = {
    'nucleic_chains': {
        'per_entry': True,
        'description': 'One row per RNA or DNA chain with coordinates (model 1). The tables chains and entities have '
                       'the protein chains only. An entry with nucleic acid and no protein is one with '
                       'entries.n_protein_chains = 0.',
        'order': 'pdb_id, label_asym_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('label_asym_id', S, 'mmCIF label_asym_id.'),
            ('auth_asym_id', S, 'Author chain ID.'),
            ('entity_id', S, 'mmCIF entity ID.'),
            ('polymer_type', S, '"RNA", "DNA" or "DNA/RNA hybrid" (_entity_poly.type).'),
            ('description', S, 'The entity\'s name (_entity.pdbx_description).'),
            ('n_residues', I, 'Residues modeled (with coordinates).'),
            ('length', I, 'Residues in the full sequence.'),
            ('sequence', S, 'One-letter full sequence, modeled or not (A, C, G, U, T; modified nucleotides as their '
                            'parent, or X); the character at position label_seq_id (from 1) is that residue.'),
            ('comp_ids', LS, 'The full sequence as residue codes.'),
            ('assembly_id', S, 'The biological assembly used for the chain (the first that contains it), or "asym".'),
            ('assembly_copies', I, 'Polymer chains in that assembly, counting symmetry copies.'),
        ],
    },
    'base_stacking': {
        'description': 'One row per pair of planar groups near each other, one of them a ring of a nucleotide base: '
                       'base-base, base-aromatic side chain (Phe, Tyr, Trp, His), and base-Arg guanidinium. ' + _SOURCE +
                       ' Stored for centroids within %(stack_max_distance)g Å and a smaller offset of at most '
                       '%(stack_max_offset)g Å, whatever the angle, so a row is a candidate, not a stack: edge-to-face '
                       'pairs are here too. A strict filter for face-to-face stacking is distance <= 5.0 AND angle <= '
                       '30 AND "offset" <= 2.5; PLIP (its config.py, github.com/pharmai/plip) uses distance < 5.5, '
                       'angle < 30, offset < 2.0. Purines are two rings and Trp too, so one pair of residues can have up to four '
                       'rows: count residues with DISTINCT. ' % PARAMETERS + _PER_MODEL,
        'order': 'pdb_id, a_label_asym_id, a_label_seq_id, model',
        'columns': _MODEL + prefixed('a_', _KEY, 'The nucleotide') + [
            ('a_ring', S, 'Its ring: ADE6, ADE5, GUA6, GUA5 (6- and 5-membered), CYT, URA, THY; for a modified '
                          'nucleotide its parent\'s, or PUR6, PUR5, PYR.'),
        ] + prefixed('b_', _KEY, 'The partner') + [
            _B_KIND,
            ('b_ring', S, 'Its ring: as a_ring for a nucleotide; PHE, TYR, HIS, TRP5, TRP6, or GUANIDINIUM (the plane '
                          'of Arg NE, CZ, NH1, NH2) for an amino acid.'),
            _B_OPERATOR,
            ('distance', F, 'Between the two centroids, Å.'),
            ('angle', F, 'Between the two planes, 0 (parallel) to 90 degrees.'),
            ('height', F, 'Distance of a centroid from the other ring\'s plane, Å, for the choice of the two that '
                          'gives the smaller offset (about 3.4 for a stack).'),
            ('offset', F, 'Sideways displacement, Å: distance from a ring\'s centroid to the projection of the other '
                          'centroid on its plane, the smaller of the two choices. OFFSET is an SQL keyword: write '
                          '"offset" with double quotes.'),
            ('offset_max', F, 'The larger of the two.'),
            _INTERCHAIN, _SEQ_SEP, _MIRROR,
        ],
    },
    'nucleic_hbonds': {
        'description': 'One row per possible hydrogen bond of a nucleotide with a protein or nucleic acid residue: base '
                       'pairs, bases, sugars and phosphates with side chains and backbone. ' + _SOURCE + ' Stored '
                       'for donor to acceptor from %(hbond_min_da)g to %(hbond_max_da)g Å, and for donors whose H '
                       'the heavy atoms fix also h_distance <= %(hbond_max_ha)g Å and angle >= %(hbond_min_dha)g; '
                       'these are loose: a usual filter is distance <= 3.5 AND (angle IS NULL OR angle >= 120). '
                       'Salt bridges of Arg and Lys with phosphates are here as hydrogen bonds to OP1/OP2. A pair of '
                       'atoms that can each donate has a row for each direction. ' % PARAMETERS + _PER_MODEL +
                       ' For what was restrained in an NMR calculation, as opposed to what the models show, see '
                       'the restraints tables.',
        'order': 'pdb_id, a_label_asym_id, a_label_seq_id, model',
        'columns': _MODEL + prefixed('a_', _KEY, 'The nucleotide') + [
            ('a_atom', S, 'Its atom (N or O; the donor\'s heavy atom, not its H).'),
            ('a_part', S, '"base", "sugar" or "phosphate".'),
            ('a_role', S, '"donor" or "acceptor"; side b has the other.'),
        ] + prefixed('b_', _KEY, 'The partner') + [
            _B_KIND,
            ('b_atom', S, 'Its atom (N, O or S).'),
            ('b_part', S, '"base", "sugar", "phosphate"; or "backbone", "sidechain" for an amino acid.'),
            _B_OPERATOR,
            ('distance', F, 'Donor heavy atom to acceptor, Å.'),
            ('h_atom', S, 'The donor\'s H nearest the acceptor, where the heavy atoms fix it (placed on them, not '
                          'the deposited one); null otherwise.'),
            ('h_distance', F, 'That H to the acceptor, Å.'),
            ('angle', F, 'Donor-H...acceptor, degrees (180 is straight).'),
            ('ambiguity', S, 'Why the pair is less certain than it looks, or null: "rotor" (the donor\'s H can turn: OH, '
                             'SH, Lys NH3+), "amide_flip" (Asn/Gln N and O may be swapped in the model; '
                             'residues.reduce_flipped has Reduce\'s opinion for model 1), "his_tautomer" (which ring '
                             'N has the H isn\'t known), "by_element" (an atom of a modified residue: any N or O is '
                             'taken as both donor and acceptor). The first that applies, the donor\'s first.'),
            _INTERCHAIN, _SEQ_SEP, _MIRROR,
        ],
    },
}


# ----------------------------------------------------------------------------------------------------------
# The atoms and rings of a chain
# ----------------------------------------------------------------------------------------------------------

@dataclass
class Site:
    """ A polar atom. """
    residue: object  # structure.Residue
    atom: str
    part: str
    donor: bool
    acceptor: bool
    hs: list = field(default_factory=list)  # [(name, coordinates)]: only where the heavy atoms fix them
    ambiguity: Optional[str] = None


@dataclass
class ChainSites:
    """ One chain of one model, asymmetric unit frame. """
    subchain: str
    kind: str
    sites: list
    xyz: np.ndarray
    rings: list  # [(Residue, ring name)]
    centroids: np.ndarray
    normals: np.ndarray
    center: np.ndarray
    radius: float

    def __post_init__(self):
        self.site_tree = cKDTree(self.xyz) if len(self.xyz) else None
        self.ring_tree = cKDTree(self.centroids) if len(self.centroids) else None


def _place(residue, atom: str, placements: list) -> list:
    """ [(H name, coordinates)] for the placements whose atoms are modeled. """

    hs = []
    for h_name, placement in placements:
        a, b = placement[1]
        if not residue.has(atom, a, b):
            continue
        if placement[0] == 'bisector':
            h = place_bisector(residue.atoms[atom], residue.atoms[a], residue.atoms[b], NH_BOND_LENGTH)
        else:
            h = place_dihedral(residue.atoms[a], residue.atoms[b], residue.atoms[atom], NH_BOND_LENGTH, *placement[2:])
        hs.append((h_name, h))
    return hs


def _parent(name: str) -> str:
    """ A, C, G, U or T for a nucleotide, modified ones as their parent; empty if not known. """

    info = gemmi.find_tabulated_residue(name)
    code = info.one_letter_code.upper().strip() if info is not None and info.found() else ''
    return code if code in ('A', 'C', 'G', 'U', 'T') else ''


def nucleotide_rings(residue) -> list:
    """ [(ring name, atom names)] of a nucleotide's base. Modified ones by the atom names of a purine or
    pyrimidine, if the ring is flat. """

    if residue.name in NUCLEIC_RING_CYCLES:
        return [(name, atoms) for name, atoms in NUCLEIC_RING_CYCLES[residue.name].items() if residue.has(*atoms)]
    purine = residue.has(*_PURINE_ATOMS)
    if not purine and not residue.has(*_PYRIMIDINE_ATOMS):
        return []
    names = _RING_NAMES.get(_parent(residue.name), ())
    if len(names) != (2 if purine else 1):
        names = ('PUR6', 'PUR5') if purine else ('PYR',)
    cycles = tuple(NUCLEIC_RING_CYCLES['A'].values()) if purine else (_PYRIMIDINE_ATOMS,)
    return [(name, atoms) for name, atoms in zip(names, cycles)
            if ring_plane(np.array([residue.atoms[a] for a in atoms]))[2] <= PARAMETERS['modified_planarity_max']]


def _nucleotide_sites(residue, following, protonated: frozenset) -> list:
    """ The polar atoms of a nucleotide. following: the next residue of the chain, or None. """

    sites = []
    base = STANDARD.get(residue.name)
    for name, xyz in residue.atoms.items():
        if name in PHOSPHATE:
            sites.append(Site(residue, name, 'phosphate', False, True))
        elif name in SUGAR:
            hydroxyl = name == "O2'"
            if name == "O3'":  # free at the 3' end
                hydroxyl = following is None or not following.has('P') or \
                    np.linalg.norm(following.atoms['P'] - xyz) > PARAMETERS['bond_max']
            elif name == "O5'":
                hydroxyl = not residue.has('P')
            if base is None and hydroxyl:  # a modified one may be methylated or cyclic
                hydroxyl = _heavy_neighbours(residue, name) < 2
            sites.append(Site(residue, name, 'sugar', hydroxyl, True, ambiguity=AMBIGUITY_ROTOR if hydroxyl else None))
        elif base is not None:
            donor = BASE_DONORS[base].get(name)
            acceptor = name in BASE_ACCEPTORS[base]
            if donor is None and base in PROTONATED and PROTONATED[base][0] == name and \
                    PROTONATED[base][1][0][0] in protonated:
                donor, acceptor = PROTONATED[base][1], False
            if donor or acceptor:
                sites.append(Site(residue, name, 'base', bool(donor), acceptor,
                                  hs=_place(residue, name, donor) if donor else []))
        elif name[:1] in ('N', 'O') and _heavy_neighbours(residue, name) < PARAMETERS['modified_full_valence']:
            part = 'sugar' if name.endswith("'") else 'phosphate' if name.startswith(('OP', 'O1P', 'O2P', 'O3P')) \
                else 'base'
            sites.append(Site(residue, name, part, True, True, ambiguity=BY_ELEMENT))
    return sites


def _heavy_neighbours(residue, name: str) -> int:
    xyz = residue.atoms[name]
    return sum(1 for other, position in residue.atoms.items()
               if other != name and np.linalg.norm(position - xyz) <= PARAMETERS['bond_max'])


def _amino_acid_sites(residue) -> list:
    """ The polar atoms of an amino acid, as interactions.polymer_block classes them, with the hydrogens
    the heavy atoms fix. """

    from reboxitory.structure import residue_donors

    placed = {}
    for donor in residue_donors(residue, built=True):
        placed.setdefault(donor['donor_atom'], []).append((donor['h_atom'], donor['h']))
    standard = residue.name in HEAVY_ATOMS
    polar = SIDE_CHAIN_POLAR.get(residue.name, {})
    n_terminus = residue.previous is None and residue.label_seq == 1
    sites = []
    for name in residue.atoms:
        if name == 'N':
            if residue.name != 'PRO' or n_terminus:
                sites.append(Site(residue, name, 'backbone', True, False, hs=[] if n_terminus else placed.get(name, []),
                                  ambiguity=AMBIGUITY_ROTOR if n_terminus else None))
        elif name in ('O', 'OXT'):
            sites.append(Site(residue, name, 'backbone', False, True))
        elif standard:
            kind = polar.get(name)
            if kind in (_HYDROXYL, _THIOL):
                sites.append(Site(residue, name, 'sidechain', True, True, ambiguity=AMBIGUITY_ROTOR))
            elif kind == _ACCEPTOR:
                sites.append(Site(residue, name, 'sidechain', False, True))
            elif kind == _AMIDE_O:
                sites.append(Site(residue, name, 'sidechain', False, True, ambiguity=AMBIGUITY_AMIDE_FLIP))
            elif kind == _AMIDE_N:
                sites.append(Site(residue, name, 'sidechain', True, False, hs=placed.get(name, []),
                                  ambiguity=AMBIGUITY_AMIDE_FLIP))
            elif kind == _AMINE:
                sites.append(Site(residue, name, 'sidechain', True, False, ambiguity=AMBIGUITY_ROTOR))
            elif kind == _NH:
                sites.append(Site(residue, name, 'sidechain', True, False, hs=placed.get(name, [])))
            elif kind == _HIS:
                sites.append(Site(residue, name, 'sidechain', True, True, hs=placed.get(name, []),
                                  ambiguity=AMBIGUITY_HIS))
        elif name[:1] in ('N', 'O') and _heavy_neighbours(residue, name) < PARAMETERS['modified_full_valence']:
            sites.append(Site(residue, name, 'sidechain', True, True, ambiguity=BY_ELEMENT))
    return sites


def _residues(span, auth_chain: str) -> list:
    from reboxitory.structure import Residue

    residues = []
    for res in span:
        atoms = {}
        for atom in res:
            if not atom.is_hydrogen():
                atoms.setdefault(atom.name, np.array(atom.pos.tolist()))
        residues.append(Residue(subchain=res.subchain, label_seq=res.label_seq, auth_chain=auth_chain,
                                auth_seq=res.seqid.num, ins_code=res.seqid.icode.strip(), name=res.name, atoms=atoms,
                                mean_b=None))
    return residues


def chain_sites(subchain: str, kind: str, residues: list, hydrogens: dict) -> ChainSites:
    """ hydrogens: label_seq_id -> the names of the hydrogens the file has on that residue. """

    from reboxitory.structure import residue_rings

    sites, rings, centroids, normals = [], [], [], []

    def add_plane(residue, name, centroid, normal):
        rings.append((residue, name))
        centroids.append(centroid)
        normals.append(normal)

    if kind == PROTEIN_KIND:
        for before, after in zip(residues, residues[1:]):
            if before.has('C') and after.has('N') and \
                    np.linalg.norm(before.atoms['C'] - after.atoms['N']) <= PEPTIDE_BOND_MAX:
                before.next, after.previous = after, before
        for residue in residues:
            sites.extend(_amino_acid_sites(residue))
            for ring in residue_rings(residue):
                add_plane(residue, ring['ring_name'], ring['centroid'], ring['normal'])
            if residue.name == 'ARG' and residue.has(*GUANIDINIUM_ATOMS):
                add_plane(residue, GUANIDINIUM, *ring_plane(np.array([residue.atoms[a] for a in GUANIDINIUM_ATOMS]))[:2])
    else:
        for residue, following in zip(residues, residues[1:] + [None]):
            sites.extend(_nucleotide_sites(residue, following, frozenset(hydrogens.get(residue.label_seq, ()))))
            for name, atoms in nucleotide_rings(residue):
                add_plane(residue, name, *ring_plane(np.array([residue.atoms[a] for a in atoms]))[:2])

    xyz = np.array([s.residue.atoms[s.atom] for s in sites], dtype=float).reshape(-1, 3)
    centroids = np.array(centroids, dtype=float).reshape(-1, 3)
    points = np.concatenate([xyz, centroids])
    center = points.mean(axis=0) if len(points) else np.zeros(3)
    radius = float(np.linalg.norm(points - center, axis=1).max()) if len(points) else 0.0
    return ChainSites(subchain, kind, sites, xyz, rings, centroids, np.array(normals, dtype=float).reshape(-1, 3),
                      center, radius)


def model_sites(data, structure: gemmi.Structure, model: int) -> dict:
    """ {label_asym_id: ChainSites} of the protein and nucleic acid chains of a model (from 1). """

    kinds = {chain.subchain: PROTEIN_KIND if chain.is_protein else NUCLEIC_KIND for chain in data.chains
             if chain.is_protein or chain.is_nucleic}
    found = {}
    for gemmi_chain in structure[model - 1]:
        for span in gemmi_chain.subchains():
            subchain = span.subchain_id()
            kind = kinds.get(subchain)
            if kind is None or subchain in found:
                continue
            residues = _residues(span, gemmi_chain.name)
            hydrogens = {r.label_seq: data.file.deposited_hydrogens.get((model, subchain, r.label_seq), ())
                         for r in residues} if kind == NUCLEIC_KIND else {}
            found[subchain] = chain_sites(subchain, kind, residues, hydrogens)
    return found


# ----------------------------------------------------------------------------------------------------------
# Rows
# ----------------------------------------------------------------------------------------------------------

def _angle(d: np.ndarray, h: np.ndarray, a: np.ndarray) -> float:
    u, v = d - h, a - h
    return float(np.degrees(np.arccos(np.clip(u @ v / np.sqrt((u @ u) * (v @ v)), -1.0, 1.0))))


def _pair(base: dict, a, b, other: ChainSites, copy, same_copy: bool, mirror: bool) -> dict:
    return dict(base, **a.key('a_'), **b.key('b_'), b_kind=other.kind, b_operator=copy.operator,
                interchain=not same_copy, seq_sep=b.label_seq - a.label_seq if same_copy else None, mirror=mirror)


def _stacking(base: dict, home: ChainSites, other: ChainSites, copy, move, same_copy: bool) -> list:
    if home.ring_tree is None or other.ring_tree is None:
        return []
    rows = []
    rotation, translation = move
    centroids, normals = home.centroids @ rotation.T + translation, home.normals @ rotation.T
    for i, hits in enumerate(other.ring_tree.query_ball_point(centroids, PARAMETERS['stack_max_distance'])):
        a, a_ring = home.rings[i]
        for j in hits:
            b, b_ring = other.rings[j]
            if same_copy and a.label_seq == b.label_seq:
                continue
            to_b = other.centroids[j] - centroids[i]
            squared = float(to_b @ to_b)
            heights = [abs(float(to_b @ normals[i])), abs(float(to_b @ other.normals[j]))]
            offsets = [max(squared - h * h, 0.0) ** 0.5 for h in heights]
            smaller = 0 if offsets[0] <= offsets[1] else 1
            if offsets[smaller] > PARAMETERS['stack_max_offset']:
                continue
            mirror = other.kind == NUCLEIC_KIND and (a.subchain, a.label_seq, a_ring) > (b.subchain, b.label_seq, b_ring)
            row = _pair(base, a, b, other, copy, same_copy, mirror)
            row.update(a_ring=a_ring, b_ring=b_ring, distance=squared ** 0.5,
                       angle=float(np.degrees(np.arccos(min(1.0, abs(float(normals[i] @ other.normals[j])))))),
                       height=heights[smaller], offset=offsets[smaller], offset_max=offsets[1 - smaller])
            rows.append(row)
    return rows


def _hbonds(base: dict, home: ChainSites, other: ChainSites, copy, move, same_copy: bool) -> list:
    if home.site_tree is None or other.site_tree is None:
        return []
    rows = []
    rotation, translation = move
    xyz = home.xyz @ rotation.T + translation
    for i, hits in enumerate(other.site_tree.query_ball_point(xyz, PARAMETERS['hbond_max_da'])):
        a = home.sites[i]
        for j in hits:
            b = other.sites[j]
            if same_copy and a.residue.label_seq == b.residue.label_seq:
                continue
            distance = float(np.linalg.norm(xyz[i] - other.xyz[j]))
            if distance < PARAMETERS['hbond_min_da']:
                continue
            for a_is_donor in (True, False):
                donor, acceptor = (a, b) if a_is_donor else (b, a)
                if not donor.donor or not acceptor.acceptor:
                    continue
                d_xyz, a_xyz = (xyz[i], other.xyz[j]) if a_is_donor else (other.xyz[j], xyz[i])
                h_atom = h_distance = angle = None
                if donor.hs:
                    hs = [(name, h @ rotation.T + translation if a_is_donor else h) for name, h in donor.hs]
                    h_atom, h = min(hs, key=lambda item: float(np.linalg.norm(item[1] - a_xyz)))
                    h_distance, angle = float(np.linalg.norm(h - a_xyz)), _angle(d_xyz, h, a_xyz)
                    if h_distance > PARAMETERS['hbond_max_ha'] or angle < PARAMETERS['hbond_min_dha']:
                        continue
                row = _pair(base, a.residue, b.residue, other, copy, same_copy,
                            mirror=other.kind == NUCLEIC_KIND and not a_is_donor)
                # An acceptor that can turn says nothing about the bond; the donor's rotor does
                uncertain = acceptor.ambiguity if acceptor.ambiguity != AMBIGUITY_ROTOR else None
                row.update(a_atom=a.atom, a_part=a.part, a_role='donor' if a_is_donor else 'acceptor', b_atom=b.atom,
                           b_part=b.part, distance=distance, h_atom=h_atom, h_distance=h_distance, angle=angle,
                           ambiguity=donor.ambiguity or uncertain)
                rows.append(row)
    return rows


def chain_rows(data) -> list[dict]:
    from reboxitory.structure import _one_letter

    names = {gemmi.PolymerType.Rna: 'RNA', gemmi.PolymerType.Dna: 'DNA', gemmi.PolymerType.DnaRnaHybrid: 'DNA/RNA hybrid'}
    entities = {entity.name: entity for entity in data.structure.entities}
    descriptions = data.file.meta.get('entity_descriptions') or {}
    context_of = {subchain: context for context in data.nucleic_contexts for subchain in context.home}
    rows = []
    for chain in data.chains:
        if not chain.is_nucleic:
            continue
        entity, context = entities[chain.entity_id], context_of[chain.subchain]
        # Microheterogeneity: several residues deposited at one position, as "A,G"
        comp_ids = [name.split(',')[0] for name in entity.full_sequence]
        rows.append({'pdb_id': data.pdb_id, 'label_asym_id': chain.subchain, 'auth_asym_id': chain.auth_chain,
                     'entity_id': chain.entity_id, 'polymer_type': names[entity.polymer_type],
                     'description': descriptions.get(chain.entity_id), 'n_residues': len(chain.residues),
                     'length': len(comp_ids), 'sequence': ''.join(_one_letter(name) for name in comp_ids),
                     'comp_ids': comp_ids, 'assembly_id': context.assembly_id, 'assembly_copies': len(context.copies)})
    return rows


def run(data) -> dict:
    """ data: structure.EntryData. """

    from reboxitory.stages.interactions import _relative
    from reboxitory.stages.sidechains import deposited_structure

    rows = {'nucleic_chains': chain_rows(data), 'base_stacking': [], 'nucleic_hbonds': []}
    if not rows['nucleic_chains']:
        return rows
    structure = deposited_structure(data)
    reach = max(PARAMETERS['stack_max_distance'], PARAMETERS['hbond_max_da'])
    for model in range(1, len(structure) + 1):
        chains = model_sites(data, structure, model)
        for context in data.nucleic_contexts:
            base = {'pdb_id': data.pdb_id, 'model': model, 'assembly_id': context.assembly_id}
            for subchain, home_copy in context.home.items():
                home = chains.get(subchain)
                if home is None:
                    continue
                for copy in context.copies:
                    other = chains.get(copy.subchain)
                    if other is None:
                        continue
                    move = _relative(home_copy, copy)
                    if np.linalg.norm(home.center @ move[0].T + move[1] - other.center) > home.radius + other.radius + reach:
                        continue
                    same_copy = copy.subchain == subchain and copy.operator == home_copy.operator
                    rows['base_stacking'].extend(_stacking(base, home, other, copy, move, same_copy))
                    rows['nucleic_hbonds'].extend(_hbonds(base, home, other, copy, move, same_copy))
    return rows


STAGE = EntryStage(name='nucleic', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
