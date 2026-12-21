""" The structural terms of chemical shift for every proton of every protein residue: ring-current
factors from every aromatic ring (as ring_protons has them for aromatic protons), the electric field
of the protein's partial charges along the X-H bond (Buckingham's term), and the geometry of the
nearest hydrogen-bond acceptor. TODO.md: E.

These are geometric factors, not shifts. A shift is calibration constants times them, applied at
query time with the constants in ring_current_calibrations and electric_field_calibrations
(stages/calibrations.py, which also has the SQL that turns them into ppm).

Which protons. With Reduce (production), every hydrogen Reduce placed on a protein residue; its
heavy atom is the nearest non-hydrogen atom of the residue. Without Reduce (--no-reduce), only the
hydrogens the core places: N-H (structure.residue_donors) and aromatic C-H
(structure.ring_hydrogens); there are no HA, CH2 or methyl protons then.

Methyl and NH3+ groups (three hydrogens on one heavy atom: Ala CB, Val CG1/CG2, Leu CD1/CD2, Ile
CG2/CD1, Thr CG2, Met CE, Lys NZ, the N-terminal N). They rotate fast, so the shift is the average
over the three positions, and BMRB lists the three protons as three rows with one value (HB1, HB2,
HB3). So each of the three rows here carries the group's average (the terms are linear in the
positions' contributions, so this is the fast-rotation value; e_sq is averaged too), flagged
group_averaged; the hydrogen-bond columns are those of the group's proton nearest an acceptor.
Rows join BMRB's atom by atom; keep one per group with
  WHERE NOT group_averaged OR right(atom, 1) = '1'   (or '2' for N-terminal Pro H2/H3)

Models and volume: every model of every entry, as ring_protons (NMR questions are about ensembles;
X-ray and EM entries have one model). With Reduce, a protein residue has about 8 hydrogens, so the
whole PDB is about 10^9 rows: measured on the test entries in TODO.md E. The coordinates of the
protons are not stored (ring_protons has the aromatic ones).

Ring currents: hydrogens.haigh_mallion_g, summed by ring type over the rings whose centroid is within
RING_CURRENT_CUTOFF of the proton, in two scopes (the proton's own chain copy; every chain copy of
its assembly), leaving out the proton's own residue's rings, exactly as structure._ring_protons does
for ring_protons (a test checks the aromatic protons match).

Rings that aren't protein side chains (user, 2026-12-21), in the assembly scope only (they are never
in the proton's own chain), as separate columns so that the protein-ring columns and calibrations
keep their meaning:
  - Nucleic-acid bases of DNA and RNA chains (chemistry.NUCLEIC_RING_CYCLES; purines as two rings),
    g_<base ring>_assembly, with Case 1995's intensities (calibrations.py).
  - Ligand rings, perceived from the coordinates (ligand_rings): 5- and 6-membered rings of C, N, O
    and S atoms bonded by distance, planar (RMSD <= LIGAND_RING_MAX_RMSD), every substituent in
    the ring plane (within LIGAND_SUBSTITUENT_MAX_OFFSET: sp2 ring atoms), no ring atom with more
    than three heavy neighbours, and bonds no longer than conjugated ones on average
    (LIGAND_RING_MAX_MEAN_BOND, bonds to S left out): aromatic rings and other flat conjugated
    ones (heme pyrroles, flavins, nucleotide bases, ...), not sugars or saturated rings. In ligands, and in
    non-standard residues of nucleic-acid chains. g_ligand5_assembly and g_ligand6_assembly; there
    is no published intensity for them, so the calibration gives them their size relative to
    benzene (the user's choice, 2026-12-10), an approximation. Porphyrins (hemes, ...) are found
    from those rings (_porphyrins: four pyrroles bridged by four meso atoms) and get their own
    columns, calibrated by Cross & Wright 1985 (calibrations.py, crosswright1985):
    g_porphyrin_assembly for the 16-atom macrocycle loop, g_pyrrole_assembly for the pyrroles
    (then not in g_ligand5_assembly). A porphyrin with a reduced pyrrole (chlorins: chlorophyll)
    isn't one by this test: its flat pyrroles stay LIGAND5. n_ligand_rings and
    d_nearest_ligand_ring flag protons near them. Ligand coordinates are the file's (before Reduce),
    of the same model where the file has one per model.

Electric field: Coulomb's law in vacuum (no dielectric, no cutoff function) from point charges on
every protein atom of every chain copy of the assembly within FIELD_CUTOFF of the proton, except
the atoms of the proton's own residue.

The proton's own residue, apart (g_<ring>_own, e_bond_own), since the calibrations and the
random-coil values were made without it: the Haigh-Mallion factor of its own rings (for the ring's
own protons this is the in-plane, deshielding part of the aromatic shift itself), and the field of
its own charges except those within two bonds of the proton (the proton, its heavy atom and that
atom's other neighbours: point charges mean nothing at covalent distances). Bonds within the
residue are taken from distances (OWN_BOND_HEAVY, XH_MAX); 1-4 neighbours count fully (AMBER's
force field scales them, which is about energies, not this field). The field is rotation invariant
along the bond, so it is computed once per chain, in the asymmetric unit frame. The charges are AMBER ff14SB's (data/ff14sb_charges.json,
from OpenMM's protein.ff14SB.xml; Maier et al. 2015, J Chem Theory Comput 11:3696; licence and
attribution in data/ff14sb_charges.LICENSE). The template for each residue: its name; His by the
hydrogens Reduce gave it (HD1 and HE2: HIP, HD1: HID, otherwise HIE, AMBER's default, which is also
what built hydrogens get); Cys is CYX when its SG is within DISULFIDE_MAX of another SG; the
N-terminal template (NXXX) for label_seq_id 1 with no preceding residue, the C-terminal one (CXXX)
when the residue has OXT or is the last of its entity with nothing after it, unless that N or C is
bonded to another residue (a head-to-tail cyclic peptide: structure.Residue.linked); Asp, Glu, Lys
and Arg charged, except when the charged group is bonded to another residue (a Lys NZ in an
isopeptide: LYN, its one hydrogen HZ1 taking HZ2's charge; an Asp CG or Glu CD in a lasso peptide's
ring: ASH, GLH). A template hydrogen missing from the structure gives its charge to the heavy atom it is
bonded to, so the residue's net charge is kept; without Reduce this makes every residue
united-atom. Residues without a template (non-standard residues such as MSE, nucleic acids) and
everything that isn't polymer (ligands, metal ions, water) carry no charge.

Units: the field is in esu (statvolt/cm), in which Buckingham-type coefficients are given:
shielding sigma = A * E_bond, shift delta(ppm) = -1e6 * A * E_bond. E_bond is the component along
the X->H direction. 1 e/Å^2 = ESU_PER_E_A2 statvolt/cm; 1 statvolt/cm = 29979.2458 V/m.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from reboxitory.chemistry import NUCLEIC_RING_CYCLES, NUCLEIC_RING_NAMES, RING_NAMES
from reboxitory.columns import B, F, I, RESIDUE_KEY, S
from reboxitory.config import RING_CURRENT_CUTOFF
from reboxitory.hydrogens import haigh_mallion_g
from reboxitory.stages import EntryStage

ENABLED = True

CHARGES_FILE = Path(__file__).resolve().parent.parent / 'data' / 'ff14sb_charges.json'
# Charges within this distance of a proton count towards its field, Å. A unit charge at 15 Å gives
#  about 2e4 statvolt/cm, 0.05 ppm with Case's A for C-H.
FIELD_CUTOFF = 15.0
# Charges closer than this to a proton are left out of its field: only overlapping atoms (clashes,
#  coincident copies) come this close, and a charge on top of a proton would give an infinite field
FIELD_MIN_DISTANCE = 0.5
# Hydrogen bonds: the nearest acceptor with H...A at most this far, Å, and the X-H...A angle at least this, degrees
HBOND_MAX_DISTANCE = 3.5
HBOND_MIN_ANGLE = 90.0
# SG-SG distance for a disulfide, Å (bonded SG-SG is about 2.05 Å)
DISULFIDE_MAX = 2.5
# The heavy atom a hydrogen is bonded to is the nearest within this distance, Å
XH_MAX = 1.3
# Two heavy atoms of one residue closer than this are bonded (the longest, C-S, is about 1.82 Å), Å
OWN_BOND_HEAVY = 2.0
# The elementary charge in esu (statcoulomb): 1.602176634e-19 C (exact, SI 2019) times
#  2997924580 statC/C (10 * c in m/s, exact); and a field of 1 e/Å^2 (1 Å = 1e-8 cm) in statvolt/cm
E_ESU = 1.602176634e-19 * 2997924580
ESU_PER_E_A2 = E_ESU / 1e-16

# Oxygen acceptors of the standard residues, and the heavy atom each is bonded to (for the angle at the acceptor)
ACCEPTOR_BASE = {'O': 'C', 'OXT': 'C', 'OD1': 'CG', 'OD2': 'CG', 'OE1': 'CD', 'OE2': 'CD', 'OG': 'CB', 'OG1': 'CB',
                 'OH': 'CZ'}
ALPHA = ('HA', 'HA2', 'HA3')

_SCOPES = ('chain', 'assembly')
G_COLUMNS = ['g_%s_%s' % (kind.lower(), scope) for kind in RING_NAMES for scope in _SCOPES]
OWN_G_COLUMNS = ['g_%s_own' % kind.lower() for kind in RING_NAMES]
# Ligand rings perceived from coordinates (ligand_rings), named by size
LIGAND_RING_NAMES = ('LIGAND5', 'LIGAND6')
LIGAND_RING_ELEMENTS = ('C', 'N', 'O', 'S')
LIGAND_BOND_TOLERANCE = 0.4  # bonded: distance <= the sum of covalent radii + this, Å
LIGAND_RING_MAX_RMSD = 0.1  # Å from the best plane
# sp2 ring atoms keep their substituents in the ring plane (heme: 0.07-0.41 Å in 4HHB), sp3 about 1.2 Å out
LIGAND_SUBSTITUENT_MAX_OFFSET = 0.6  # Å
# A guard for unsubstituted flat rings: aromatic C-C 1.39, C-N 1.34; saturated C-C 1.53 (4HHB's hemes, an old
#  structure, have pyrrole means up to 1.45)
LIGAND_RING_MAX_MEAN_BOND = 1.50  # Å
# A porphyrin: four of those rings, pyrroles (one N each), whose N-bonded alpha carbons are bridged by four
#  single (meso) atoms. Its rings are PYRROLE, not LIGAND5, and its PORPHYRIN ring is the 16-atom inner loop
#  N, C-alpha, C-meso (Cross & Wright 1985, J Magn Reson 64:220, Table 1: 16 ring atoms, radius 2.874 Å)
PORPHYRIN_RING_NAMES = ('PORPHYRIN', 'PYRROLE')
OTHER_RING_NAMES = NUCLEIC_RING_NAMES + LIGAND_RING_NAMES + PORPHYRIN_RING_NAMES
# Counted in n_ligand_rings and d_nearest_ligand_ring: the 5- and 6-membered rings, not the macrocycle
COUNTED_LIGAND_RINGS = LIGAND_RING_NAMES + ('PYRROLE',)
OTHER_G_COLUMNS = ['g_%s_assembly' % kind.lower() for kind in OTHER_RING_NAMES]

TABLES = {
    'proton_terms': {
        'description': 'One row per hydrogen of every protein residue, in every model, with the structural terms of '
                       'its chemical shift: Haigh-Mallion ring-current factors (as ring_protons, for every proton), '
                       'the electric field of the protein\'s partial charges along its X-H bond, and its nearest '
                       'hydrogen-bond acceptor. Factors, not shifts: ring_current_calibrations and '
                       'electric_field_calibrations hold published constants and the SQL that makes ppm of them. '
                       'Which protons: with Reduce (entries.hydrogens = "reduce") every hydrogen of the residue; '
                       'with built hydrogens ("built") only N-H and aromatic C-H. Methyl and NH3+ protons '
                       '(three H on one heavy atom) each carry their group\'s average (group_averaged), so they '
                       'join BMRB\'s HB1/HB2/HB3 rows one to one. Field: Coulomb\'s law in vacuum, AMBER ff14SB '
                       'charges (Maier et al. 2015 J Chem Theory Comput 11:3696, via OpenMM), protein atoms of the '
                       'assembly within %g Å, the proton\'s own residue left out; missing hydrogens\' charges sit on '
                       'their heavy atoms; ligands, ions, water, nucleic acids and non-standard residues carry no '
                       'charge. Rings within %g Å (centroid) count, except the proton\'s own residue\'s: protein '
                       'side chains by chain and assembly, nucleic-acid bases and flat conjugated ligand rings '
                       '(heme pyrroles, ...; perceived from the coordinates) in their own columns. '
                       'Join BMRB shifts through bmrb_shifts_mapped and chains (pdb_id, entity_id) on '
                       '(pdb_id, label_asym_id, label_seq_id) and atom = atom_id.'
                       % (FIELD_CUTOFF, RING_CURRENT_CUTOFF),
        'order': 'pdb_id, model, label_asym_id, label_seq_id, atom',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number (1 for X-ray and EM entries).')] + RESIDUE_KEY[1:] + [
            ('atom', S, 'The hydrogen, such as "H", "HA", "HB2", "HD11" (PDB/IUPAC names, as BMRB\'s atom_id).'),
            ('heavy_atom', S, 'The atom it is bonded to, such as "N", "CA", "CD1".'),
            ('bond', S, 'The bond: "C-H", "N-H", "O-H" or "S-H" (electric_field_calibrations is per bond).'),
            ('proton_kind', S, '"amide" (backbone H on N), "alpha" (HA, HA2, HA3) or "other" (side chains, the '
                               'N-terminal NH3+). Calibrations are given per kind.'),
            ('group_averaged', B, 'A methyl or NH3+ proton: every term is the average over the group\'s three '
                                  'protons (all three rows are the same); the hydrogen-bond columns are those of '
                                  'the group\'s proton nearest an acceptor.'),
            ('assembly_id', S, 'The biological assembly of the chain (chains.assembly_id).'),
            ('n_rings', I, 'Aromatic rings within the cutoff, in the assembly (own residue\'s left out).'),
            ('d_nearest_ring', F, 'Proton to the nearest of them (centroid), Å; null if none.'),
            ('n_ligand_rings', I, 'Ligand rings (flat conjugated 5- and 6-membered rings perceived in ligands and '
                                  'non-standard nucleotides, porphyrin pyrroles included, the porphyrin macrocycle '
                                  'not) within the cutoff, in the assembly. Not in n_rings.'),
            ('d_nearest_ligand_ring', F, 'Proton to the nearest of them (centroid), Å; null if none.'),
        ] + [('g_%s_%s' % (kind.lower(), scope), F,
              'Haigh-Mallion G (Å^-1, positive over a ring face: shielded) summed over the %s rings %s.'
              % (kind, 'of the proton\'s own chain copy' if scope == 'chain' else 'of every chain copy in the assembly'))
             for kind in RING_NAMES for scope in _SCOPES] + [
            ('g_%s_own' % kind.lower(), F, 'Haigh-Mallion G of the %s rings of the proton\'s own residue, left out of '
                                           'the other columns and of every calibration (for a ring\'s own protons, '
                                           'the in-plane part of its aromatic shift, already in random-coil and '
                                           'reference values). 0 for other residues.' % kind)
            for kind in RING_NAMES] + [
            ('g_%s_assembly' % kind.lower(), F, 'Haigh-Mallion G summed over the %s rings of the DNA and RNA chains '
                                                'of the assembly (Case 1995 gives their intensity).' % kind)
            for kind in NUCLEIC_RING_NAMES] + [
            ('g_ligand5_assembly', F, 'Haigh-Mallion G summed over the five-membered ligand rings of the assembly '
                                      '(see n_ligand_rings).'),
            ('g_ligand6_assembly', F, 'The same for the six-membered ligand rings.'),
            ('g_porphyrin_assembly', F, 'Haigh-Mallion G summed over the porphyrin macrocycles of the assembly '
                                        '(hemes and other porphyrins whose four pyrroles are flat: the 16-atom '
                                        'inner loop of N, C-alpha and C-meso atoms, as Cross & Wright 1985 model '
                                        'it).'),
            ('g_pyrrole_assembly', F, 'The same for the four pyrroles of those porphyrins (not in '
                                      'g_ligand5_assembly).'),
            ('e_bond', F, 'Electric field at the proton along its bond (component on the X->H unit vector), from '
                          'every charge except those of its own residue and of the residues covalently before and '
                          'after it in the chain, charges closer than 0.5 Å (overlapping atoms) left out, in '
                          'statvolt/cm (esu; 1 e/Å^2 = 4.8032e6). Positive: the field '
                          'points from X to H, pulling electron density towards X (deshielding).'),
            ('e_bond_neighbors', F, 'The same from the residues covalently before and after it (i-1, i+1; for an '
                                    'amide H this includes the preceding carbonyl). Add it to e_bond for the field of '
                                    'everything but the own residue.'),
            ('e_bond_own', F, 'The field along the bond from the proton\'s own residue, statvolt/cm, leaving out '
                              'the charges within two bonds of the proton (its heavy atom and that atom\'s other '
                              'neighbours: point charges mean nothing at covalent distances); 1-4 neighbours count. '
                              'Not in e_bond or e_bond_neighbors, nor in any calibration\'s fit.'),
            ('e_sq', F, 'Squared magnitude of the field behind e_bond (not only its bond component), '
                        '(statvolt/cm)^2.'),
            ('e_sq_with_neighbors', F, 'Squared magnitude of the field behind e_bond + e_bond_neighbors (everything '
                                       'but the own residue), (statvolt/cm)^2: the E^2 term that goes with the '
                                       'linear term of e_bond + e_bond_neighbors (proton_field_shifts).'),
            ('hb_acceptor', S, 'Nearest oxygen acceptor with H...O <= %g Å and X-H...O >= %g degrees, outside the '
                               'proton\'s own residue: label_asym_id:label_seq_id:atom:operator (operator of its '
                               'assembly copy). Null if none. Oxygens of protein residues only (backbone O, OXT, '
                               'Asp, Glu, Ser, Thr, Tyr): no water, ligand or His N acceptors (see interactions).'
                               % (HBOND_MAX_DISTANCE, HBOND_MIN_ANGLE)),
            ('hb_comp_id', S, 'The acceptor\'s residue code.'),
            ('hb_seq_sep', I, 'Acceptor label_seq_id minus the proton\'s, when both are in the same chain copy; '
                              'null otherwise.'),
            ('hb_interchain', B, 'The acceptor is in another chain copy of the assembly.'),
            ('d_hb', F, 'H...O distance, Å.'),
            ('angle_xha', F, 'X-H...O angle at H, degrees (180 = linear).'),
            ('angle_hab', F, 'H...O-C angle at the acceptor (C: the heavy atom the O is bonded to), degrees.'),
        ],
    },
}

# Part of the work cache key: changing a cutoff or the charges file reprocesses every entry
PARAMETERS = {'ring_current_cutoff': RING_CURRENT_CUTOFF, 'field_cutoff': FIELD_CUTOFF,
              'hbond_max_distance': HBOND_MAX_DISTANCE, 'hbond_min_angle': HBOND_MIN_ANGLE,
              'charges': 'ff14SB via OpenMM protein.ff14SB.xml',
              'field_columns': 'e_bond, e_bond_neighbors, e_bond_own, e_sq, e_sq_with_neighbors',
              'own_residue': 'g_<ring>_own; e_bond_own beyond 2 bonds (heavy bonds < %g Å)' % OWN_BOND_HEAVY,
              'other_rings': 'nucleic-acid bases; ligand rings of %s, bonds +%g Å, RMSD <= %g Å, substituents <= %g '
                             'Å, mean bond <= %g Å; porphyrin macrocycle and pyrroles' % (''.join(LIGAND_RING_ELEMENTS), LIGAND_BOND_TOLERANCE,
                                                       LIGAND_RING_MAX_RMSD, LIGAND_SUBSTITUENT_MAX_OFFSET,
                                                       LIGAND_RING_MAX_MEAN_BOND),
              'charges_sha256': hashlib.sha256(CHARGES_FILE.read_bytes()).hexdigest()}

_TEMPLATES = None


def templates() -> dict:
    """ {template name: {'charges': {atom: e}, 'bonded': {hydrogen: heavy atom}}}, from data/ff14sb_charges.json. """
    global _TEMPLATES
    if _TEMPLATES is None:
        _TEMPLATES = json.loads(CHARGES_FILE.read_text())['residues']
    return _TEMPLATES


# ----------------------------------------------------------------------------------------------------------
# Protons and charges of a chain
# ----------------------------------------------------------------------------------------------------------

def residue_protons(residue, built: bool) -> list[tuple[str, str, np.ndarray, np.ndarray]]:
    """ (hydrogen name, heavy atom name, H position, heavy atom position) of a residue's hydrogens. """

    from reboxitory.structure import residue_donors, ring_hydrogens

    if built:
        protons = [(d['h_atom'], d['donor_atom'], d['h'], d['n']) for d in residue_donors(residue, True)]
        protons += [(p['atom'], p['carbon'], p['h'], residue.atoms[p['carbon']]) for p in ring_hydrogens(residue, True)]
        return protons
    heavy = [(name, xyz) for name, xyz in residue.atoms.items() if not name.startswith('H')]
    if not heavy:
        return []
    heavy_xyz = np.array([xyz for _, xyz in heavy])
    protons = []
    for name, xyz in residue.atoms.items():
        if not name.startswith('H'):
            continue
        distances = np.linalg.norm(heavy_xyz - xyz, axis=1)
        nearest = int(np.argmin(distances))
        if distances[nearest] <= XH_MAX:
            protons.append((name, heavy[nearest][0], xyz, heavy_xyz[nearest]))
    return protons


# A residue whose charged group is bonded to another residue (Residue.linked: an isopeptide, a lasso
#  peptide's ring) is neutral: the template of its neutral form
LINKED_NEUTRAL = {('LYS', 'NZ'): 'LYN', ('ASP', 'CG'): 'ASH', ('GLU', 'CD'): 'GLH'}
# A linked Lys keeps one hydrogen, HZ1 (hydrogens.fix_linked_nitrogens); LYN names its two HZ2 and HZ3
LINKED_ALIASES = {'LYN': {'HZ1': 'HZ2'}}


def residue_template(residue, n_terminal: bool, c_terminal: bool, disulfide: bool) -> str:
    """ The ff14SB template of the residue. A terminus bonded to another residue (a cyclic peptide's
    first N or last C) is not a terminus. """

    name = residue.name
    linked = getattr(residue, 'linked', frozenset())
    n_terminal = n_terminal and 'N' not in linked
    c_terminal = c_terminal and 'C' not in linked
    for (residue_name, atom), neutral in LINKED_NEUTRAL.items():
        if name == residue_name and atom in linked:
            return neutral
    if name == 'HIS':
        name = 'HIP' if residue.has('HD1', 'HE2') else 'HID' if residue.has('HD1') else 'HIE'
    elif name == 'CYS' and disulfide:
        name = 'CYX'
    known = templates()
    if n_terminal and 'N' + name in known:
        return 'N' + name
    if c_terminal and 'C' + name in known:
        return 'C' + name
    return name


def residue_charge_map(residue, template: str) -> dict:
    """ {atom name: charge} of the residue's atoms: the template's charges, a missing hydrogen's moved
    onto its heavy atom. Atoms the template doesn't have carry none. """

    entry = templates().get(template)
    if entry is None:
        return {}
    # {template atom: the residue's atom that takes its charge}
    aliases = {template_name: name for name, template_name in LINKED_ALIASES.get(template, {}).items()
               if name in residue.atoms and template_name not in residue.atoms}
    present = {name: aliases.get(name, name) for name in entry['charges'] if aliases.get(name, name) in residue.atoms}
    charges = {atom: entry['charges'][name] for name, atom in present.items()}
    for hydrogen, heavy in entry['bonded'].items():
        if hydrogen not in present and heavy in charges:
            charges[heavy] += entry['charges'][hydrogen]
    return {name: q for name, q in charges.items() if q != 0.0}


def own_field(residue, charges: dict, protons: list) -> list[float]:
    """ For each (name, heavy atom name, H position, heavy position) of the residue's protons, the
    field along X->H from the residue's own charges (statvolt/cm), leaving out the proton, its heavy
    atom and that atom's other bonded neighbours. Bonds by distance: heavy-heavy < OWN_BOND_HEAVY,
    H-heavy <= XH_MAX. """

    if not protons:
        return []
    names = list(residue.atoms)
    xyz = np.array([residue.atoms[n] for n in names], dtype=float)
    hydrogen = np.array([n.startswith('H') for n in names])
    distance = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    limit = np.where(hydrogen[:, None] | hydrogen[None, :], XH_MAX, OWN_BOND_HEAVY)
    limit[hydrogen[:, None] & hydrogen[None, :]] = 0.0
    bonded = (distance <= limit) & ~np.eye(len(names), dtype=bool)
    position = {n: i for i, n in enumerate(names)}
    q_names = [n for n in charges]
    q_xyz = np.array([residue.atoms[n] for n in q_names], dtype=float).reshape(-1, 3)
    q = np.array([charges[n] for n in q_names], dtype=float)
    values = []
    for name, heavy, h, x in protons:
        excluded = {name, heavy}
        if heavy in position:
            excluded.update(names[j] for j in np.flatnonzero(bonded[position[heavy]]))
        keep = np.array([n not in excluded for n in q_names], dtype=bool)
        if not keep.any():
            values.append(0.0)
            continue
        vector = np.asarray(h, dtype=float) - q_xyz[keep]
        distance_q = np.linalg.norm(vector, axis=1)
        field = np.sum(q[keep, None] * vector / (distance_q ** 3)[:, None], axis=0)
        bond = np.asarray(h, dtype=float) - np.asarray(x, dtype=float)
        values.append(float(field @ (bond / np.linalg.norm(bond))) * ESU_PER_E_A2)
    return values


class ChainData:
    """ One chain of one model, in the asymmetric unit frame: its protons, charges and acceptors. """

    def __init__(self, chain, built: bool, entity_length: int, sg: np.ndarray):
        residues = chain.residues
        index = {id(r): i for i, r in enumerate(residues)}
        self.chain = chain
        self.residue_prev = np.array([index.get(id(r.previous), -1) if r.previous is not None else -1 for r in residues])
        self.residue_next = np.array([index.get(id(r.next), -1) if r.next is not None else -1 for r in residues])

        protons, charges, acceptors, own = [], [], [], []
        for i, residue in enumerate(residues):
            if chain.is_protein:
                residue_h = residue_protons(residue, built)
                for name, heavy, h, x in residue_h:
                    protons.append((i, name, heavy, h, x))
                disulfide = residue.name == 'CYS' and residue.has('SG') and len(sg) > 0 and \
                    np.sum(np.linalg.norm(sg - residue.atoms['SG'], axis=1) <= DISULFIDE_MAX) > 1
                template = residue_template(residue, residue.previous is None and residue.label_seq == 1,
                                            residue.next is None and (residue.has('OXT') or
                                                                      residue.label_seq == entity_length), disulfide)
                charge_map = residue_charge_map(residue, template)
                charges.extend((i, residue.atoms[name], q) for name, q in charge_map.items())
                own.extend(own_field(residue, charge_map, residue_h))
            for name, base in ACCEPTOR_BASE.items():
                if chain.is_protein and residue.has(name, base):
                    acceptors.append((i, name, residue.atoms[name], residue.atoms[base]))

        self.p_res = np.array([p[0] for p in protons], dtype=int)
        self.p_name = [p[1] for p in protons]
        self.p_heavy = [p[2] for p in protons]
        self.p_h = np.array([p[3] for p in protons], dtype=float).reshape(-1, 3)
        self.p_x = np.array([p[4] for p in protons], dtype=float).reshape(-1, 3)
        self.p_e_own = np.array(own, dtype=float)
        self.q_res = np.array([c[0] for c in charges], dtype=int)
        self.q_xyz = np.array([c[1] for c in charges], dtype=float).reshape(-1, 3)
        self.q = np.array([c[2] for c in charges], dtype=float)
        self.a_res = np.array([a[0] for a in acceptors], dtype=int)
        self.a_name = [a[1] for a in acceptors]
        self.a_xyz = np.array([a[2] for a in acceptors], dtype=float).reshape(-1, 3)
        self.a_base = np.array([a[3] for a in acceptors], dtype=float).reshape(-1, 3)


# ----------------------------------------------------------------------------------------------------------
# The terms
# ----------------------------------------------------------------------------------------------------------

def _pairs(tree: cKDTree, points: np.ndarray, radius: float, chunk: int = 4000):
    """ (point index, tree index) arrays of every pair within radius, in chunks of points (the pairs
    are found in C: sparse_distance_matrix). """

    for start in range(0, len(points), chunk):
        found = cKDTree(points[start:start + chunk]).sparse_distance_matrix(tree, radius, output_type='ndarray')
        if len(found):
            yield found['i'].astype(int) + start, found['j'].astype(int)


def _angle(u: np.ndarray, v: np.ndarray) -> np.ndarray:
    cos = np.sum(u * v, axis=-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
    return np.degrees(np.arccos(np.clip(cos, -1.0, 1.0)))


def context_terms(context, data: dict, rings: list) -> dict:
    """ The terms of every proton of the context's home chains. data: subchain -> ChainData; rings:
    (Copy, residue index, ring name, cycle coordinates in the assembly frame). Returns arrays, one
    entry per proton, in the order of the home chains' protons, and 'owners': (subchain, proton
    index) per entry. """

    copies = list(context.copies)
    copy_index = {(c.subchain, c.operator): k for k, c in enumerate(copies)}
    owners, points, x_points, p_copy, p_res, p_prev, p_next, p_e_own = [], [], [], [], [], [], [], []
    for subchain, home in context.home.items():
        chain = data[subchain]
        if not len(chain.p_res):
            continue
        k = copy_index[(home.subchain, home.operator)]
        owners.extend((subchain, i) for i in range(len(chain.p_res)))
        points.append(home.apply(chain.p_h))
        x_points.append(home.apply(chain.p_x))
        p_copy.append(np.full(len(chain.p_res), k))
        p_res.append(chain.p_res)
        p_prev.append(chain.residue_prev[chain.p_res])
        p_next.append(chain.residue_next[chain.p_res])
        p_e_own.append(chain.p_e_own)
    if not owners:
        return {'owners': []}
    points, x_points = np.concatenate(points), np.concatenate(x_points)
    p_copy, p_res = np.concatenate(p_copy), np.concatenate(p_res)
    p_prev, p_next = np.concatenate(p_prev), np.concatenate(p_next)
    n = len(points)
    bond = points - x_points
    bond /= np.linalg.norm(bond, axis=1, keepdims=True)
    tree = cKDTree(points)
    result = {'owners': owners, 'e_bond_own': np.concatenate(p_e_own)}

    # Ring currents, as structure._ring_protons
    sums = {(kind, scope): np.zeros(n) for kind in RING_NAMES for scope in _SCOPES + ('own',)}
    sums.update({(kind, 'assembly'): np.zeros(n) for kind in OTHER_RING_NAMES})
    count = np.zeros(n, dtype=int)
    nearest = np.full(n, np.inf)
    ligand_count = np.zeros(n, dtype=int)
    ligand_nearest = np.full(n, np.inf)
    for ring_copy, ring_res, ring_name, cycle in rings:
        centroid = cycle.mean(axis=0)
        indices = np.array(tree.query_ball_point(centroid, RING_CURRENT_CUTOFF), dtype=int)
        if not len(indices):
            continue
        if ring_name not in RING_NAMES:
            # A base or a ligand ring: never in a protein chain, so never the proton's own
            sums[(ring_name, 'assembly')][indices] += haigh_mallion_g(points[indices], cycle)
            if ring_name in COUNTED_LIGAND_RINGS:
                ligand_count[indices] += 1
                ligand_nearest[indices] = np.minimum(ligand_nearest[indices],
                                                     np.linalg.norm(points[indices] - centroid, axis=1))
            continue
        same_copy = p_copy[indices] == copy_index[(ring_copy.subchain, ring_copy.operator)]
        own = same_copy & (p_res[indices] == ring_res)
        if own.any():
            sums[(ring_name, 'own')][indices[own]] += haigh_mallion_g(points[indices[own]], cycle)
        indices, same_copy = indices[~own], same_copy[~own]
        if not len(indices):
            continue
        g = haigh_mallion_g(points[indices], cycle)
        sums[(ring_name, 'assembly')][indices] += g
        sums[(ring_name, 'chain')][indices[same_copy]] += g[same_copy]
        count[indices] += 1
        nearest[indices] = np.minimum(nearest[indices], np.linalg.norm(points[indices] - centroid, axis=1))
    for (kind, scope), values in sums.items():
        result['g_%s_%s' % (kind.lower(), scope)] = values
    result['n_rings'] = count
    result['d_nearest_ring'] = np.where(np.isfinite(nearest), nearest, np.nan)
    result['n_ligand_rings'] = ligand_count
    result['d_nearest_ligand_ring'] = np.where(np.isfinite(ligand_nearest), ligand_nearest, np.nan)

    # Charges and acceptors of every copy near the home protons
    q_xyz, q, q_copy, q_res = [], [], [], []
    a_xyz, a_base, a_copy, a_res, a_label = [], [], [], [], []
    reach = max(FIELD_CUTOFF, HBOND_MAX_DISTANCE)
    for k, copy in enumerate(copies):
        chain = data.get(copy.subchain)
        if chain is None:
            continue
        if len(chain.q):
            xyz = copy.apply(chain.q_xyz)
            near = np.isfinite(tree.query(xyz, distance_upper_bound=reach)[0])
            if near.any():
                q_xyz.append(xyz[near]), q.append(chain.q[near]), q_res.append(chain.q_res[near])
                q_copy.append(np.full(int(near.sum()), k))
        if len(chain.a_res):
            xyz = copy.apply(chain.a_xyz)
            near = np.isfinite(tree.query(xyz, distance_upper_bound=HBOND_MAX_DISTANCE)[0])
            for i in np.flatnonzero(near):
                residue = chain.chain.residues[chain.a_res[i]]
                a_label.append(('%s:%d:%s:%s' % (residue.subchain, residue.label_seq, chain.a_name[i], copy.operator),
                                residue.name, residue.label_seq))
            if near.any():
                a_xyz.append(xyz[near]), a_base.append(copy.apply(chain.a_base[near])), a_res.append(chain.a_res[near])
                a_copy.append(np.full(int(near.sum()), k))

    # Electric field, e/Å^2 until the end
    far, near_field = np.zeros((n, 3)), np.zeros((n, 3))
    if q:
        q_xyz, q, q_copy, q_res = np.concatenate(q_xyz), np.concatenate(q), np.concatenate(q_copy), np.concatenate(q_res)
        for pi, qj in _pairs(cKDTree(q_xyz), points, FIELD_CUTOFF):
            same = q_copy[qj] == p_copy[pi]
            vector = points[pi] - q_xyz[qj]
            distance = np.linalg.norm(vector, axis=1)
            keep = ~(same & (q_res[qj] == p_res[pi])) & (distance >= FIELD_MIN_DISTANCE)
            pi, qj, same, vector, distance = pi[keep], qj[keep], same[keep], vector[keep], distance[keep]
            field = q[qj, None] * vector / (distance ** 3)[:, None]
            neighbour = same & ((q_res[qj] == p_prev[pi]) | (q_res[qj] == p_next[pi]))
            for axis in range(3):
                far[:, axis] += np.bincount(pi[~neighbour], weights=field[~neighbour, axis], minlength=n)
                near_field[:, axis] += np.bincount(pi[neighbour], weights=field[neighbour, axis], minlength=n)
    result['e_bond'] = np.sum(far * bond, axis=1) * ESU_PER_E_A2
    result['e_bond_neighbors'] = np.sum(near_field * bond, axis=1) * ESU_PER_E_A2
    result['e_sq'] = np.sum(far * far, axis=1) * ESU_PER_E_A2 ** 2
    result['e_sq_with_neighbors'] = np.sum((far + near_field) ** 2, axis=1) * ESU_PER_E_A2 ** 2

    # Nearest acceptor
    hb = np.full(n, -1)
    d_hb, angle_xha, angle_hab = np.full(n, np.nan), np.full(n, np.nan), np.full(n, np.nan)
    if a_xyz:
        a_xyz, a_base = np.concatenate(a_xyz), np.concatenate(a_base)
        a_copy, a_res = np.concatenate(a_copy), np.concatenate(a_res)
        for pi, aj in _pairs(cKDTree(a_xyz), points, HBOND_MAX_DISTANCE):
            keep = ~((a_copy[aj] == p_copy[pi]) & (a_res[aj] == p_res[pi]))
            pi, aj = pi[keep], aj[keep]
            xha = _angle(x_points[pi] - points[pi], a_xyz[aj] - points[pi])
            keep = xha >= HBOND_MIN_ANGLE
            pi, aj, xha = pi[keep], aj[keep], xha[keep]
            distance = np.linalg.norm(a_xyz[aj] - points[pi], axis=1)
            # Nearest per proton: sort by distance, keep each proton's first
            order = np.lexsort((distance, pi))
            first = order[np.r_[True, pi[order][1:] != pi[order][:-1]]] if len(order) else order
            for row in first:
                i = pi[row]
                if np.isnan(d_hb[i]) or distance[row] < d_hb[i]:
                    hb[i], d_hb[i], angle_xha[i] = aj[row], distance[row], xha[row]
        found = hb >= 0
        angle_hab[found] = _angle(points[found] - a_xyz[hb[found]], a_base[hb[found]] - a_xyz[hb[found]])
        result['hb_copy'] = np.where(found, a_copy[hb] if len(a_copy) else -1, -1)
    else:
        result['hb_copy'] = np.full(n, -1)
    result['hb_label'] = [a_label[j] if j >= 0 else None for j in hb]
    result['p_copy'] = p_copy
    result['d_hb'], result['angle_xha'], result['angle_hab'] = d_hb, angle_xha, angle_hab
    return result


def ligand_rings(elements: list, coords: np.ndarray) -> list[tuple[str, np.ndarray]]:
    """ The flat, conjugated 5- and 6-membered rings of one residue's heavy atoms, perceived from the
    coordinates: [(LIGAND5 or LIGAND6, ring atom coordinates in cyclic order)]. See the module
    docstring for the criteria. A porphyrin's pyrroles come as PYRROLE instead, with its macrocycle
    (PORPHYRIN, 16 atoms: _porphyrins). """

    import gemmi

    keep = [i for i, element in enumerate(elements) if element.upper() in LIGAND_RING_ELEMENTS]
    if len(keep) < 5:
        return []
    points = np.asarray(coords, dtype=float)[keep]
    names = [elements[i].upper() for i in keep]
    radii = np.array([gemmi.Element(name).covalent_r for name in names])
    distance = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=-1)
    bonded = (distance <= radii[:, None] + radii[None, :] + LIGAND_BOND_TOLERANCE) & (distance > 0.5)
    neighbours = [set(np.flatnonzero(row).tolist()) for row in bonded]

    cycles = {}

    def extend(path: list) -> None:
        for k in neighbours[path[-1]]:
            if k == path[0] and len(path) >= 5:
                cycles.setdefault(frozenset(path), list(path))
            elif k > path[0] and k not in path and len(path) < 6:
                extend(path + [k])

    for start in range(len(points)):
        extend([start])

    accepted = []
    for members, cycle in cycles.items():
        # Chordless (a ring, not a path around two fused rings), every atom at most three heavy neighbours
        if any(len(neighbours[a] & members) != 2 or len(neighbours[a]) > 3 for a in cycle):
            continue
        ring = points[cycle]
        centred = ring - ring.mean(axis=0)
        rmsd = float(np.linalg.svd(centred, compute_uv=False)[2] / np.sqrt(len(ring)))
        if rmsd > LIGAND_RING_MAX_RMSD:
            continue
        centroid, normal = ring.mean(axis=0), np.linalg.svd(centred)[2][2]
        substituents = [k for a in cycle for k in neighbours[a] - members]
        if substituents and np.abs((points[substituents] - centroid) @ normal).max() > LIGAND_SUBSTITUENT_MAX_OFFSET:
            continue
        bonds = [distance[a, b] for a, b in zip(cycle, cycle[1:] + cycle[:1]) if 'S' not in (names[a], names[b])]
        if not bonds or np.mean(bonds) > LIGAND_RING_MAX_MEAN_BOND:
            continue
        accepted.append(cycle)
    pyrroles, macrocycles = _porphyrins(accepted, neighbours, names)
    return [('PYRROLE' if k in pyrroles else 'LIGAND%d' % len(cycle), points[cycle])
            for k, cycle in enumerate(accepted)] + [('PORPHYRIN', points[cycle]) for cycle in macrocycles]


def _porphyrins(cycles: list, neighbours: list, names: list) -> tuple[set, list]:
    """ (indices into cycles of the pyrroles of porphyrins, [16-atom macrocycle in cyclic order]).
    A pyrrole: a five-membered ring with one N, whose two ring neighbours are its alpha atoms. A meso
    atom: outside every ring, bonded to alpha atoms of two different pyrroles. A porphyrin: four
    pyrroles joined in a cycle by four meso atoms. """

    alpha = {}  # cycle index -> (N, its two alpha atoms)
    for k, cycle in enumerate(cycles):
        nitrogens = [a for a in cycle if names[a] == 'N']
        if len(cycle) == 5 and len(nitrogens) == 1:
            n = nitrogens[0]
            alpha[k] = (n, [a for a in cycle if a in neighbours[n]])
    in_rings = {a for cycle in cycles for a in cycle}
    owner = {a: k for k, (_, alphas) in alpha.items() for a in alphas}
    # meso atom -> the two (pyrrole, alpha atom) it bridges
    meso = {}
    for m in range(len(names)):
        if m in in_rings:
            continue
        bridged = [(owner[a], a) for a in neighbours[m] if a in owner]
        if len(bridged) == 2 and bridged[0][0] != bridged[1][0]:
            meso[m] = bridged
    pyrroles, macrocycles = set(), []
    used = set()
    for start in alpha:
        if start in used:
            continue
        # Walk pyrrole -> meso -> pyrrole from one alpha of the start pyrrole, round the other alpha
        n, (first, last) = alpha[start]
        loop, k, entry, members = [], start, first, []
        for _ in range(4):
            n, alphas = alpha[k]
            exit_ = alphas[1] if entry == alphas[0] else alphas[0]
            loop += [entry, n, exit_]
            members.append(k)
            bridge = [(m, b) for m, b in meso.items() if (k, exit_) in b]
            if len(bridge) != 1:
                break
            m, pair = bridge[0]
            loop.append(m)
            k, entry = next(p for p in pair if p != (k, exit_))
            if k == start:
                break
        if len(loop) == 16 and k == start and entry == first and len(set(members)) == 4:
            pyrroles.update(members)
            used.update(members)
            macrocycles.append(loop)
    return pyrroles, macrocycles


def other_ring_sources(structure, chains: list, hetero=None, model: int = 1) -> dict:
    """ The rings that aren't protein side chains, in the asymmetric unit frame: {'nucleic':
    {subchain: [(residue index, ring name, cycle)]}, 'ligand': {subchain: [cycle-bearing tuples]}}.
    Bases and non-standard nucleotides from the polymer chains; ligand rings from `hetero`
    (EntryFile.hetero: every model, no hydrogens), its model `model` where it has one. """

    from reboxitory.stages._hetero import LIGAND_KIND, residue_kind

    nucleic, ligand = {}, {}
    for chain in chains:
        if chain.is_protein:
            continue
        for index, residue in enumerate(chain.residues):
            cycles = NUCLEIC_RING_CYCLES.get(residue.name)
            if cycles is not None:
                for ring_name, atom_names in cycles.items():
                    if residue.has(*atom_names):
                        nucleic.setdefault(chain.subchain, []).append(
                            (index, ring_name, np.array([residue.atoms[a] for a in atom_names])))
                continue
            heavy = [(name, xyz) for name, xyz in residue.atoms.items() if not name.startswith('H')]
            elements = [_element_of(name) for name, _ in heavy]
            for ring_name, cycle in ligand_rings(elements, np.array([xyz for _, xyz in heavy]).reshape(-1, 3)):
                nucleic.setdefault(chain.subchain, []).append((index, ring_name, cycle))
    if hetero is not None and len(hetero):
        for gemmi_chain in hetero[min(model, len(hetero)) - 1]:
            for residue in gemmi_chain:
                if residue_kind(residue) != LIGAND_KIND:
                    continue
                atoms = [atom for atom in residue if not atom.is_hydrogen()]
                found = ligand_rings([atom.element.name for atom in atoms],
                                     np.array([atom.pos.tolist() for atom in atoms]).reshape(-1, 3))
                for ring_name, cycle in found:
                    ligand.setdefault(residue.subchain, []).append((ring_name, cycle))
    return {'nucleic': nucleic, 'ligand': ligand}


def _element_of(atom_name: str) -> str:
    """ The element of a polymer atom from its name (the core keeps names, not elements): the first
    letter, which is right for C, N, O, S, P in nucleotides; anything else isn't a ring atom here. """

    return atom_name.lstrip('0123456789')[:1]


def _ring_list(context, polymer: dict, others: dict = None, structure=None) -> list:
    from reboxitory.structure import residue_rings

    rings = []
    for copy in context.copies:
        chain = polymer.get(copy.subchain)
        if chain is None:
            continue
        if not chain.is_protein:
            for index, ring_name, cycle in (others or {}).get('nucleic', {}).get(copy.subchain, []):
                rings.append((copy, index, ring_name, copy.apply(cycle)))
            continue
        for index, residue in enumerate(chain.residues):
            for ring in residue_rings(residue):
                rings.append((copy, index, ring['ring_name'], copy.apply(ring['cycle'])))
    ligand = (others or {}).get('ligand', {})
    if ligand and structure is not None:
        from reboxitory.stages._hetero import hetero_copies

        for copy in hetero_copies(structure, context.assembly_id, ligand):
            for ring_name, cycle in ligand[copy.subchain]:
                rings.append((copy, -1, ring_name, copy.apply(cycle)))
    return rings


def _proton_kind(name: str, heavy: str) -> str:
    if name == 'H' and heavy == 'N':
        return 'amide'
    if name in ALPHA and heavy == 'CA':
        return 'alpha'
    return 'other'


def model_rows(pdb_id: str, model: int, structure, chains: list, built: bool, hetero=None) -> list[dict]:
    """ hetero: EntryFile.hetero (ligands, every model), for the ligand rings; None for none. """

    from reboxitory.structure import build_contexts

    polymer = {chain.subchain: chain for chain in chains}
    lengths = {entity.name: len(entity.full_sequence) for entity in structure.entities}
    sg = np.array([r.atoms['SG'] for c in chains if c.is_protein for r in c.residues if r.name == 'CYS' and r.has('SG')],
                  dtype=float).reshape(-1, 3)
    data = {c.subchain: ChainData(c, built, lengths.get(c.entity_id, -1), sg) for c in chains}
    others = other_ring_sources(structure, chains, hetero, model)
    rows = []
    for context in build_contexts(structure, chains):
        terms = context_terms(context, data, _ring_list(context, polymer, others, structure))
        owners = terms['owners']
        if not owners:
            continue
        # Methyl and NH3+ groups: three hydrogens on one heavy atom of one residue
        groups = {}
        for row, (subchain, i) in enumerate(owners):
            groups.setdefault((subchain, data[subchain].p_res[i], data[subchain].p_heavy[i]), []).append(row)
        averaged = np.zeros(len(owners), dtype=bool)
        numeric = G_COLUMNS + OWN_G_COLUMNS + OTHER_G_COLUMNS + ['e_bond', 'e_bond_neighbors', 'e_bond_own', 'e_sq', 'e_sq_with_neighbors']
        for members in groups.values():
            if len(members) != 3:
                continue
            members = np.array(members)
            averaged[members] = True
            for column in numeric:
                terms[column][members] = terms[column][members].mean()
            terms['n_rings'][members] = terms['n_rings'][members].max()
            terms['n_ligand_rings'][members] = terms['n_ligand_rings'][members].max()
            for column in ('d_nearest_ring', 'd_nearest_ligand_ring'):
                terms[column][members] = np.nanmin(terms[column][members]) \
                    if np.isfinite(terms[column][members]).any() else np.nan
            d = terms['d_hb'][members]
            if np.isfinite(d).any():
                best = members[int(np.nanargmin(d))]
                for column in ('d_hb', 'angle_xha', 'angle_hab', 'hb_copy'):
                    terms[column][members] = terms[column][best]
                for m in members:
                    terms['hb_label'][m] = terms['hb_label'][best]

        for row, (subchain, i) in enumerate(owners):
            chain = data[subchain]
            residue = chain.chain.residues[chain.p_res[i]]
            label = terms['hb_label'][row]
            same_copy = label is not None and terms['hb_copy'][row] == terms['p_copy'][row]
            record = dict(pdb_id=pdb_id, model=model, **residue.key(), atom=chain.p_name[i],
                          heavy_atom=chain.p_heavy[i], bond='%s-H' % chain.p_heavy[i][0], proton_kind=_proton_kind(chain.p_name[i], chain.p_heavy[i]),
                          group_averaged=bool(averaged[row]), assembly_id=context.assembly_id,
                          n_rings=int(terms['n_rings'][row]),
                          d_nearest_ring=_float(terms['d_nearest_ring'][row]),
                          n_ligand_rings=int(terms['n_ligand_rings'][row]),
                          d_nearest_ligand_ring=_float(terms['d_nearest_ligand_ring'][row]))
            record.update({column: float(terms[column][row]) for column in G_COLUMNS + OWN_G_COLUMNS + OTHER_G_COLUMNS})
            record.update(e_bond=float(terms['e_bond'][row]), e_bond_neighbors=float(terms['e_bond_neighbors'][row]),
                          e_bond_own=float(terms['e_bond_own'][row]),
                          e_sq=float(terms['e_sq'][row]), e_sq_with_neighbors=float(terms['e_sq_with_neighbors'][row]),
                          hb_acceptor=label[0] if label else None, hb_comp_id=label[1] if label else None,
                          hb_seq_sep=label[2] - residue.label_seq if same_copy else None,
                          hb_interchain=(not same_copy) if label else None,
                          d_hb=_float(terms['d_hb'][row]), angle_xha=_float(terms['angle_xha'][row]),
                          angle_hab=_float(terms['angle_hab'][row]))
            rows.append(record)
    return rows


def _float(value) -> float | None:
    return None if value is None or not np.isfinite(value) else float(value)


def run(data) -> dict:
    """ data: structure.EntryData. """

    rows = []
    for model in range(1, data.n_models + 1):
        rows.extend(model_rows(data.pdb_id, model, data.structure, data.model_chains(model), data.built,
                               data.file.hetero))
    return {'proton_terms': rows}


STAGE = EntryStage(name='proton_terms', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
