""" Published constants for turning proton_terms' (and ring_protons') geometric factors into
shifts: Haigh-Mallion ring-current intensities and scale factor, and electric-field (Buckingham)
coefficients. TODO.md: E.

Every value carries its citation, where it was read, and how it was checked. None is typed in from
memory. The sets:

  case1995         Case DA (1995) Calibration of ring-current effects in proteins and nucleic acids.
                   J Biomol NMR 6:341-346, doi:10.1007/BF00197633. Table 3 (p. 344), Haigh-Mallion
                   column, intensity ± jackknife SD: Phe 1.46 ± 0.04, Tyr 1.24 ± 0.02, His 1.35 ± 0.08,
                   Trp-5 1.32 ± 0.08, Trp-6 1.24 ± 0.06; B = 5.455e-6 Å (p. 343), i.e. 5.455 ppm·Å with
                   G in Å^-1. Shielding sigma_rc = i·B·G (Eq. 1), positive above a ring as this
                   database's g is. Electric field (Eq. 6): sigma_el = A·E(C-H), the field from
                   Coulomb's law with Amber (Cornell et al. 1995) charges projected on the C-H bond,
                   A = -2.69 ± 0.19 × 10^-12 esu (Table 3, protein rings, fitted with the Haigh-Mallion
                   model). Fitted to DFT shieldings of methane near aromatic rings, so C-H protons;
                   Case quotes Buckingham 1960 (-2e-12) and Augspurger & Dykstra 1991 (-2.6e-12).
                   Checked against the paper by the user, 2026-12-09 (TODO.md, Open questions).
                   Nucleic-acid bases, same table and column (checked against the page image,
                   2026-12-21): Gua-5 1.00 ± 0.13, Gua-6 0.51 ± 0.07, Ade-5 1.14 ± 0.05, Ade-6 0.90 ±
                   0.04, Cyt 0.37 ± 0.07, Thy 0.35 ± 0.09, Ura 0.30 ± 0.07 (their field A, -3.11e-12,
                   is for C-H bonds near bases, and is not used: proton_terms gives bases no charges).
  ring_size        No publication: ligand rings perceived from coordinates (proton_terms.ligand_rings)
                   get their size relative to benzene, 5/6 and 1, with Case's B (the user's choice,
                   2026-12-10, TODO.md Decisions). An approximation, for flagging and for order of
                   magnitude. Porphyrins are not in it (crosswright1985).
  crosswright1985  Cross KJ, Wright PE (1985) Calibration of ring-current models for the heme ring.
                   J Magn Reson 64:220-231, doi:10.1016/0022-2364(85)90346-4. Table 4 (p. 228),
                   Haigh-Mallion row, intensity ± 1 SD: macrocycle 1.993 ± 0.054, pyrrole 0.55 ± 0.14
                   (checked against the page image, 2026-12-21). Fitted to heme ring-current shifts of
                   cytochromes c, c551 and b5 and of Zn-porphyrin complexes, after subtracting the
                   amino-acid rings' shifts, with the five-loop model: macrocycle (16 atoms, Table 1)
                   plus four pyrroles, Eq. 8. Their scale is Eq. 6 with the protein factor 4.06 ppm
                   (p. 223): delta = 4.06 * i * K / K(benzene proton), K being this database's g (Eq. 5).
                   With their Table 1 geometry (C-C 1.390 Å, C-H 1.084 Å) K(benzene proton) = -0.7443
                   Å^-1, so B = 4.06 / 0.7443 = 5.455 ppm·Å, Case's B (tests check it). Their amino-acid
                   intensities (Table 1: Phe 1.00, Tyr 0.94, His 0.53, Trp-6 1.20, Trp-5 1.70, from
                   earlier papers) are not loaded: the set is for porphyrins only.
  shiftx2003       SHIFTX: Neal S, Nip AM, Zhang H, Wishart DS (2003) Rapid and accurate calculation of
                   protein 1H, 13C and 15N chemical shifts. J Biomol NMR 26:215-240 (citation from the
                   program's README). Read in its source as shipped in SHIFTX2 v1.13
                   (www.shiftx2.ca/download/shiftx2-v113-linux-20180808.tgz), modules/shiftx/:
                   Rings.c lines 89 (Phe 1.05), 91 (Tyr 0.92), 120 (Trp 6-ring 1.04), 145 (Trp 5-ring
                   0.90), 172 (His 0.43); rings.h lines 27-29: HNRC 7.058954 (amide H), HARC 5.13048
                   (HA), HSRC 5.13048 (other H). Its pairwise_gfactor takes the sign so that its G is
                   negative over a ring face (the opposite of this database's g) and the shift is
                   rc_factor·I·G, so delta = -B·I·g here.
  christensen2010  Christensen AS (2010) MSc thesis, University of Copenhagen, arXiv:1508.00808,
                   Table 11 (PDF p. 55), Haigh-Mallion "This Work" column: intensities fitted to DFT
                   shieldings of the amide proton of N-methylacetamide near aromatic side chains, with
                   B fixed at 5.455 ppm·Å (p. 52): Phe 1.18, Tyr 0.93, His 1.22 (His+ 1.26), Trp-5 0.97,
                   Trp-6 1.18. A secondary source (a thesis); the same table's SHIFTX column agrees with
                   SHIFTX's code. Its published form (Christensen, Sauer & Jensen 2011, J Chem Theory
                   Comput 7:2078) was not read.

Electric-field sets besides case1995 (the user's choice, 2026-12-10: Buckingham and Musher):

  buckingham1960   Buckingham AD (1960) Can J Chem 38:300-307, doi:10.1139/v60-040. Eq. 13 and the
                   text after it (p. 303): "the change in sigma arising from the action of an electric
                   field on an XH bond is approximately -2 x 10^-12 E_z - 10^-18 E^2", from a model H
                   atom near a point charge (Marshall & Pople's E^2 result). An order-of-magnitude
                   estimate stated for any X-H bond, confirmed by the paper's measurements for C-H only
                   (p-nitrotoluene, -2.6e-12, p. 306). The only published coefficient read for N-H, O-H
                   and S-H, so the default for those bonds.
  musher1962       Musher JI (1962) J Chem Phys 37:34-39, doi:10.1063/1.1732970. Eq. 22 (p. 37):
                   delta sigma = -2.9 x 10^-12 E_z - 7.38 x 10^-19 E^2: the linear term is the mean of
                   his two theoretical C-H values (perturbation -3.1 sp3 / -3.08 sp2, variation -2.59;
                   Table I, which also lists experimental values from -2 to -3.4), the E^2 term the
                   exact hydrogen-atom value. Derived for C-H bonds; his footnote 12 calls his earlier
                   O-H model (J Chem Phys 35:1989, 1961) incorrect, so no O-H value is taken from it.

Kotowycz & Schaefer (1967, Can J Chem 45:1093) was read too: reaction-field values of k for C-H
from -0.3 to -3.4 x 10^-12 esu (about -3e-12 suggested), nothing for N-H or O-H; not a set here.

Not included: SHIFTX's electric-field coefficient (Es.c: EPSILON = -1.0E-12, linear term only; its
comment quotes Buckingham 1960 as 2E-12 and -1.0E-18 E^2), because it goes with SHIFTX's own crude
charges (backbone C, O, N and side-chain carboxyl O only), a 3 Å cutoff and the i±1 residues left
out, not with ff14SB charges.

How to use them (copy and adapt). The ring-current shift of a proton, in ppm, under a calibration:

    SELECT p.pdb_id, p.model, p.label_asym_id, p.label_seq_id, p.comp_id, p.atom,
           sum(c.sign * c.b * c.intensity * CASE c.ring_name
               WHEN 'PHE' THEN p.g_phe_assembly WHEN 'TYR' THEN p.g_tyr_assembly
               WHEN 'TRP5' THEN p.g_trp5_assembly WHEN 'TRP6' THEN p.g_trp6_assembly
               WHEN 'HIS' THEN p.g_his_assembly END) AS delta_rc
    FROM proton_terms AS p
    JOIN ring_current_calibrations AS c ON c.proton_kind = p.proton_kind
    WHERE p.pdb_id = '1L2Y' AND c.calibration = 'case1995'
    GROUP BY ALL

(the _chain columns for rings of the proton's own chain copy only; for ring_protons, which has no
proton_kind, join on c.proton_kind = 'other'). The electric-field shift:

    SELECT ..., -1e6 * (e.a * (p.e_bond + p.e_bond_neighbors)
                        + coalesce(e.b_sq, 0) * p.e_sq_with_neighbors) AS delta_el
    FROM proton_terms AS p JOIN electric_field_calibrations AS e ON e.bond = p.bond
    WHERE e.is_default

(sigma = a·E + b_sq·E^2 is a shielding, so the shift is its negative, times 1e6 for ppm; use e_bond
and e_sq to leave out the residues before and after). The view proton_shift_terms does both, the
ring current for every ring-current calibration and the field under the default set for each bond;
proton_field_shifts has the field under every set. To compare with BMRB, join bmrb_shifts_mapped to chains (pdb_id, entity_id =
pdb_entity_id), then to proton_terms on (pdb_id, label_asym_id, label_seq_id) and atom = atom_id;
subtract a random-coil or statistical reference (shift_random_coil, shift_statistics) from the
observed shift first.
"""

import pyarrow as pa

from reboxitory.columns import B, D, I, S
from reboxitory.stages import ReleaseStep
from reboxitory.stages import proton_terms

ENABLED = True

# The calibration views and tools use unless the user chooses another; one place to change it
DEFAULT_RING_CURRENT = 'case1995'
# Per bond: Case's fitted C-H value; Buckingham's X-H estimate, the only one, for the rest
DEFAULT_ELECTRIC_FIELD = {'C-H': 'case1995', 'N-H': 'buckingham1960', 'O-H': 'buckingham1960',
                          'S-H': 'buckingham1960'}

RINGS = ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS')
KINDS = ('amide', 'alpha', 'other')

CASE1995 = 'Case DA (1995) Calibration of ring-current effects in proteins and nucleic acids. J Biomol NMR 6:341-346. ' \
           'doi:10.1007/BF00197633'
SHIFTX = 'Neal S, Nip AM, Zhang H, Wishart DS (2003) Rapid and accurate calculation of protein 1H, 13C and 15N ' \
         'chemical shifts. J Biomol NMR 26:215-240'
CROSSWRIGHT = 'Cross KJ, Wright PE (1985) Calibration of ring-current models for the heme ring. J Magn Reson ' \
              '64:220-231. doi:10.1016/0022-2364(85)90346-4'
# Cross & Wright's Eq. 6 factor for protein protons, ppm, and the geometry of their Table 1, Å
CROSSWRIGHT_FACTOR = 4.06
CROSSWRIGHT_BENZENE = (1.390, 1.084)  # ring radius (= C-C), aromatic C-H
CHRISTENSEN = 'Christensen AS (2010) Inferential protein structure determination and refinement using fast, electronic ' \
              'structure based backbone amide chemical shift predictions. MSc thesis, University of Copenhagen. ' \
              'arXiv:1508.00808'
BUCKINGHAM = 'Buckingham AD (1960) Chemical shifts in the nuclear magnetic resonance spectra of molecules containing ' \
             'polar groups. Can J Chem 38:300-307. doi:10.1139/v60-040'
MUSHER = 'Musher JI (1962) Linear variation of proton magnetic shielding with electric field. J Chem Phys 37:34-39. ' \
         'doi:10.1063/1.1732970'

# (calibration, citation, source, verification, notes, {proton kind: b}, {ring: (intensity, sd)})
RING_SETS = [
    ('case1995', CASE1995,
     'Table 3 (p. 344), Haigh-Mallion column (intensity +/- jackknife SD); B = 5.455e-6 Angstrom (p. 343)',
     'publication',
     'Fitted to DFT (density functional) shieldings of methane placed near aromatic rings, together with an '
     'electric-field term (electric_field_calibrations, case1995): C-H protons. The same B for every proton kind.',
     {kind: 5.455 for kind in KINDS},
     {'PHE': (1.46, 0.04), 'TYR': (1.24, 0.02), 'HIS': (1.35, 0.08), 'TRP5': (1.32, 0.08), 'TRP6': (1.24, 0.06),
      'GUA5': (1.00, 0.13), 'GUA6': (0.51, 0.07), 'ADE5': (1.14, 0.05), 'ADE6': (0.90, 0.04), 'CYT': (0.37, 0.07),
      'THY': (0.35, 0.09), 'URA': (0.30, 0.07)}),
    ('shiftx2003', SHIFTX,
     'SHIFTX source in SHIFTX2 v1.13 (shiftx2-v113-linux-20180808.tgz), modules/shiftx/Rings.c lines 89, 91, 120, '
     '145, 172 (intensities) and rings.h lines 27-29 (HNRC, HARC, HSRC)',
     'source code',
     'SHIFTX also multiplies a negative total ring-current shift by 1.1 (Rings.c, RingCurrent) and includes the '
     'residue\'s own rings, which proton_terms leaves out. B is SHIFTX\'s empirical scale: 7.058954 for amide H, '
     '5.13048 for HA and other protons.',
     {'amide': 7.058954, 'alpha': 5.13048, 'other': 5.13048},
     {'PHE': (1.05, None), 'TYR': (0.92, None), 'HIS': (0.43, None), 'TRP5': (0.90, None), 'TRP6': (1.04, None)}),
    ('christensen2010', CHRISTENSEN,
     'Table 11 (PDF p. 55), Haigh-Mallion "This Work" column; B = 5.455 ppm Angstrom adopted on p. 52 (PDF p. 53)',
     'secondary',
     'Fitted to DFT shieldings of the amide proton of N-methylacetamide near aromatic side chains: amide protons. '
     'His is the neutral-ring value (protonated His+: 1.26). A thesis; the published version (Christensen, Sauer & '
     'Jensen 2011, J Chem Theory Comput 7:2078) was not checked.',
     {kind: 5.455 for kind in KINDS},
     {'PHE': (1.18, None), 'TYR': (0.93, None), 'HIS': (1.22, None), 'TRP5': (0.97, None), 'TRP6': (1.18, None)}),
    ('ring_size', 'None: an approximation (the user\'s choice, 2026-12-10)',
     'Intensity = ring size / 6 (benzene = 1); B from Case 1995 (p. 343)', 'approximation',
     'For ligand rings perceived from coordinates (proton_terms.ligand_rings), which have no published intensity: '
     'aromatic and other flat conjugated rings alike. Order of magnitude only. Porphyrins (their macrocycle and '
     'pyrroles) have their own calibration, crosswright1985.',
     {kind: 5.455 for kind in KINDS},
     {'LIGAND5': (5 / 6, None), 'LIGAND6': (1.0, None)}),
    ('crosswright1985', CROSSWRIGHT,
     'Table 4 (p. 228), Haigh-Mallion row (intensity +/- 1 SD); B from Eq. 6 with the protein factor 4.06 ppm (p. 223) '
     'and Table 1\'s benzene geometry: 4.06 / |K(benzene proton)| = 5.455 ppm Angstrom',
     'publication',
     'Fitted to the heme ring-current shifts of cytochromes c, c551 and b5 (crystal structures) and Zn-porphyrin '
     'complexes, after subtracting the amino-acid rings\' shifts, with the five-loop model: the 16-atom macrocycle '
     'plus four pyrrole rings (Eq. 8). Mostly protons of the heme ligands and the heme pocket, many of them methyl '
     'and methylene protons, 1-8 ppm upfield. For porphyrins only (PORPHYRIN, PYRROLE); their amino-acid intensities '
     '(Table 1, from earlier papers) are not loaded.',
     {kind: 5.455 for kind in KINDS},
     {'PORPHYRIN': (1.993, 0.054), 'PYRROLE': (0.55, 0.14)}),
]

# (calibration, bond, a (esu), a_sd, b_sq (esu), citation, source, verification, notes)
_BUCKINGHAM_NOTES = ('An order-of-magnitude estimate from a model hydrogen atom near a point charge, stated for any X-H '
                     'bond; the paper\'s measurements confirm it for C-H only (p-nitrotoluene in solvents, -2.6e-12, '
                     'p. 306). No other published coefficient was read for N-H, O-H or S-H.')
FIELD_SETS = [
    ('case1995', 'C-H', -2.69e-12, 0.19e-12, None, CASE1995, 'Eq. 6 and Table 3 (protein rings, Haigh-Mallion fit)',
     'publication',
     'sigma_el = A * E(C-H), the field from Coulomb\'s law with Amber (Cornell et al. 1995) charges, projected on the '
     'C-H bond. Fitted to methane near aromatic rings (C-H only). Case quotes Buckingham 1960 (-2e-12) and Augspurger '
     '& Dykstra 1991 (-2.6e-12); with the Johnson-Bovey model the fit gives -3.43 +/- 0.29e-12. Higher-order (E^2) '
     'terms are very small for these protons, per the paper.'),
] + [
    ('buckingham1960', bond, -2e-12, None, -1e-18, BUCKINGHAM,
     'Eq. 13 and the text after it (p. 303): "approximately -2 x 10^-12 E_z - 10^-18 E^2" for an XH bond',
     'publication', _BUCKINGHAM_NOTES) for bond in ('C-H', 'N-H', 'O-H', 'S-H')
] + [
    ('musher1962', 'C-H', -2.9e-12, None, -7.38e-19, MUSHER, 'Eq. 22 (p. 37)', 'publication',
     'Theory for C-H bonds: the linear term is the mean of his perturbation (-3.1e-12 sp3, -3.08e-12 sp2) and '
     'variation (-2.59e-12) values, the E^2 term the exact hydrogen-atom value. Table I lists experimental values '
     'from about -2e-12 to -3.4e-12.'),
]

TABLES = {
    'ring_current_calibrations': {
        'description': 'Published Haigh-Mallion ring-current calibrations, one row per calibration, proton kind and '
                       'ring type. The ring-current shift of a proton in ppm is sign * b * sum over ring types of '
                       'intensity * g_<ring>_<scope> (proton_terms or ring_protons; join proton_terms on '
                       'proton_kind, ring_protons on proton_kind = \'other\'). With this database\'s g (positive over '
                       'a ring face) sign is -1 for every set: shielded, upfield. Calibrations: "case1995" (Case 1995, '
                       'DFT on methane; the default), "shiftx2003" (SHIFTX\'s constants, from its source code), '
                       '"christensen2010" (DFT on amide protons; a thesis, secondary); nucleic-acid bases from '
                       'case1995 only; ligand rings perceived from coordinates from "ring_size" only (an '
                       'approximation: size relative to benzene); porphyrins (heme) from "crosswright1985" only. '
                       '"verification" says how each value was checked. '
                       'The view proton_shift_terms applies them.',
        'order': 'calibration, proton_kind, ring_name',
        'columns': [
            ('calibration', S, 'Short name: "case1995", "shiftx2003", "christensen2010", "ring_size", '
                               '"crosswright1985".'),
            ('is_default', B, 'The calibration used when the user names none (%s).' % DEFAULT_RING_CURRENT),
            ('model', S, 'The geometric model the constants are for: "haigh_mallion" (this database\'s g).'),
            ('proton_kind', S, 'proton_terms.proton_kind: "amide", "alpha" or "other".'),
            ('ring_name', S, 'PHE, TYR, TRP5, TRP6, HIS (protein); GUA5, GUA6, ADE5, ADE6, CYT, THY, URA (bases); '
                             'LIGAND5, LIGAND6 (ligand rings by size); PORPHYRIN, PYRROLE (porphyrin macrocycle '
                             'and its pyrroles).'),
            ('intensity', D, 'Ring-current intensity relative to benzene (dimensionless).'),
            ('intensity_sd', D, 'Its uncertainty as published (jackknife SD for case1995, 1 SD for crosswright1985), '
                                'or null.'),
            ('b', D, 'Scale factor B in ppm Å (g is in Å^-1).'),
            ('sign', I, '-1: delta(ppm) = sign * b * sum(intensity * g); g > 0 over a ring face, shielded.'),
            ('citation', S, 'The publication.'),
            ('source', S, 'Where exactly the values were read.'),
            ('verification', S, '"publication" (checked against the paper), "source code" (read in the program\'s '
                                'source), "secondary" (from another publication\'s table) or "approximation" (no '
                                'source).'),
            ('notes', S, 'What the constants were fitted to, and differences from how this database computes g.'),
        ],
    },
    'electric_field_calibrations': {
        'description': 'Published electric-field (Buckingham) shielding coefficients, one row per calibration and '
                       'bond type: sigma = a * E_bond, so the shift in ppm is -1e6 * a * E_bond with E_bond in '
                       'statvolt/cm along X->H (proton_terms.e_bond + e_bond_neighbors, or e_bond alone), plus '
                       '-1e6 * b_sq * E^2 (proton_terms.e_sq_with_neighbors) where the set has an E^2 term. Sets: '
                       '"case1995" (C-H, fitted to DFT with the Haigh-Mallion ring currents; no E^2 term), '
                       '"buckingham1960" (an estimate for any X-H bond from a model hydrogen atom, confirmed for C-H '
                       'only; the only published value for N-H, O-H and S-H), "musher1962" (theory for C-H). '
                       'is_default marks one set per bond: case1995 for C-H, buckingham1960 for the others. The '
                       'view proton_field_shifts applies every set.',
        'order': 'calibration, bond',
        'columns': [
            ('calibration', S, 'Short name, such as "case1995" (the same name as its ring-current set when they '
                               'were fitted together).'),
            ('is_default', B, 'The calibration used for this bond when the user names none (%s).'
                              % ', '.join('%s: %s' % item for item in DEFAULT_ELECTRIC_FIELD.items())),
            ('bond', S, 'proton_terms.bond: "C-H", "N-H", "O-H" or "S-H".'),
            ('a', D, 'Linear coefficient A, esu (statvolt^-1 cm): sigma = A * E_bond.'),
            ('a_sd', D, 'Its uncertainty as published, or null.'),
            ('b_sq', D, 'Coefficient of E^2 (sigma += b_sq * E^2), esu; null where none was checked.'),
            ('citation', S, 'The publication.'),
            ('source', S, 'Where exactly the values were read.'),
            ('verification', S, '"publication", "source code" or "secondary".'),
            ('notes', S, 'What it was fitted to, and with which charges.'),
        ],
    },
}

VIEWS = {
    'proton_shift_terms': {
        'view': True,
        'description': 'View: proton_terms with the ring-current and electric-field shifts in ppm under every '
                       'calibration, one row per proton and ring-current calibration (filter on calibration, or '
                       'is_default). delta_rc_chain and delta_rc_assembly: sign * b * sum(intensity * g) with the '
                       'chain or assembly g. delta_el: the electric-field shift under the default set for the '
                       'proton\'s bond (electric_field_calibrations.is_default: case1995 for C-H, buckingham1960 '
                       'for N-H, O-H, S-H), -1e6 * (a * (e_bond + e_bond_neighbors) + b_sq * e_sq_with_neighbors), '
                       'the field of everything but the proton\'s own residue; the same under every ring-current '
                       'calibration (proton_field_shifts has the other sets). Positive is downfield. delta_rc_own '
                       'and delta_el_own: the same for the proton\'s own residue (g_<ring>_own, linear term of '
                       'e_bond_own), outside the other columns and outside what the calibrations were fitted on; '
                       'add them only knowingly. delta_rc_nucleic: DNA and RNA bases (case1995\'s intensities, '
                       'whatever the calibration); delta_rc_ligand: ligand rings perceived from coordinates '
                       '("ring_size", an approximation; flagged by n_ligand_rings, d_nearest_ligand_ring); '
                       'delta_rc_porphyrin: porphyrin macrocycles and their pyrroles (hemes; Cross & Wright 1985). '
                       'None of the three is in delta_rc_assembly: add them for complexes.',
        'columns': [c for c in proton_terms.TABLES['proton_terms']['columns']
                    if c[0] in ('pdb_id', 'model', 'label_asym_id', 'label_seq_id', 'auth_asym_id', 'auth_seq_id',
                                'ins_code', 'comp_id', 'atom', 'heavy_atom', 'bond', 'proton_kind', 'group_averaged',
                                'assembly_id', 'n_rings', 'd_nearest_ring', 'n_ligand_rings',
                                'd_nearest_ligand_ring', 'd_hb')] + [
            ('calibration', S, 'ring_current_calibrations.calibration.'),
            ('is_default', B, 'The default ring-current calibration.'),
            ('delta_rc_chain', D, 'Ring-current shift from the rings of the proton\'s own chain copy, ppm.'),
            ('delta_rc_assembly', D, 'Ring-current shift from the rings of the whole assembly, ppm.'),
            ('delta_el', D, 'Electric-field shift under the default set for the bond, ppm.'),
            ('field_calibration', S, 'The electric-field set delta_el is from.'),
            ('delta_rc_own', D, 'Ring-current shift from the proton\'s own residue\'s rings, ppm, by the same '
                                'calibration (for a ring\'s own protons it is part of the aromatic shift itself, '
                                'already in random-coil values).'),
            ('delta_el_own', D, 'Linear electric-field shift from the own residue\'s charges beyond two bonds '
                                '(e_bond_own), default set for the bond, ppm.'),
            ('delta_rc_nucleic', D, 'Ring-current shift from the DNA and RNA bases of the assembly, ppm (Case 1995 '
                                    'intensities and B).'),
            ('delta_rc_ligand', D, 'Ring-current shift from the ligand rings of the assembly, ppm ("ring_size": an '
                                   'approximation).'),
            ('delta_rc_porphyrin', D, 'Ring-current shift from the porphyrins (hemes) of the assembly, ppm: '
                                      'macrocycle and pyrroles, Cross & Wright 1985\'s Haigh-Mallion intensities.'),
        ],
        'sql': """
WITH c AS (
  SELECT calibration, any_value(is_default) AS is_default, proton_kind, any_value(b) AS b, any_value(sign) AS sign,
         max(intensity) FILTER (WHERE ring_name = 'PHE') AS i_phe, max(intensity) FILTER (WHERE ring_name = 'TYR') AS i_tyr,
         max(intensity) FILTER (WHERE ring_name = 'TRP5') AS i_trp5, max(intensity) FILTER (WHERE ring_name = 'TRP6') AS i_trp6,
         max(intensity) FILTER (WHERE ring_name = 'HIS') AS i_his
  FROM ring_current_calibrations
  WHERE calibration IN (SELECT calibration FROM ring_current_calibrations WHERE ring_name = 'PHE')
  GROUP BY calibration, proton_kind
),
n AS (
  SELECT proton_kind, any_value(b) AS b, any_value(sign) AS sign,
         max(intensity) FILTER (WHERE ring_name = 'GUA5') AS i_gua5, max(intensity) FILTER (WHERE ring_name = 'GUA6') AS i_gua6,
         max(intensity) FILTER (WHERE ring_name = 'ADE5') AS i_ade5, max(intensity) FILTER (WHERE ring_name = 'ADE6') AS i_ade6,
         max(intensity) FILTER (WHERE ring_name = 'CYT') AS i_cyt, max(intensity) FILTER (WHERE ring_name = 'THY') AS i_thy,
         max(intensity) FILTER (WHERE ring_name = 'URA') AS i_ura
  FROM ring_current_calibrations WHERE calibration = 'case1995' AND ring_name IN ('GUA5', 'GUA6', 'ADE5', 'ADE6', 'CYT', 'THY', 'URA')
  GROUP BY proton_kind
),
l AS (
  SELECT proton_kind, any_value(b) AS b, any_value(sign) AS sign,
         max(intensity) FILTER (WHERE ring_name = 'LIGAND5') AS i_ligand5,
         max(intensity) FILTER (WHERE ring_name = 'LIGAND6') AS i_ligand6
  FROM ring_current_calibrations WHERE calibration = 'ring_size' GROUP BY proton_kind
),
h AS (
  SELECT proton_kind, any_value(b) AS b, any_value(sign) AS sign,
         max(intensity) FILTER (WHERE ring_name = 'PORPHYRIN') AS i_porphyrin,
         max(intensity) FILTER (WHERE ring_name = 'PYRROLE') AS i_pyrrole
  FROM ring_current_calibrations WHERE calibration = 'crosswright1985' GROUP BY proton_kind
)
SELECT p.pdb_id, p.model, p.label_asym_id, p.label_seq_id, p.auth_asym_id, p.auth_seq_id, p.ins_code, p.comp_id,
       p.atom, p.heavy_atom, p.bond, p.proton_kind, p.group_averaged, p.assembly_id, p.n_rings, p.d_nearest_ring,
       p.n_ligand_rings, p.d_nearest_ligand_ring, p.d_hb, c.calibration, c.is_default,
       c.sign * c.b * (c.i_phe * p.g_phe_chain + c.i_tyr * p.g_tyr_chain + c.i_trp5 * p.g_trp5_chain
                       + c.i_trp6 * p.g_trp6_chain + c.i_his * p.g_his_chain) AS delta_rc_chain,
       c.sign * c.b * (c.i_phe * p.g_phe_assembly + c.i_tyr * p.g_tyr_assembly + c.i_trp5 * p.g_trp5_assembly
                       + c.i_trp6 * p.g_trp6_assembly + c.i_his * p.g_his_assembly) AS delta_rc_assembly,
       -1e6 * (e.a * (p.e_bond + p.e_bond_neighbors) + coalesce(e.b_sq, 0) * p.e_sq_with_neighbors) AS delta_el,
       e.calibration AS field_calibration,
       c.sign * c.b * (c.i_phe * p.g_phe_own + c.i_tyr * p.g_tyr_own + c.i_trp5 * p.g_trp5_own
                       + c.i_trp6 * p.g_trp6_own + c.i_his * p.g_his_own) AS delta_rc_own,
       -1e6 * e.a * p.e_bond_own AS delta_el_own,
       n.sign * n.b * (n.i_gua5 * p.g_gua5_assembly + n.i_gua6 * p.g_gua6_assembly + n.i_ade5 * p.g_ade5_assembly
                       + n.i_ade6 * p.g_ade6_assembly + n.i_cyt * p.g_cyt_assembly + n.i_thy * p.g_thy_assembly
                       + n.i_ura * p.g_ura_assembly) AS delta_rc_nucleic,
       l.sign * l.b * (l.i_ligand5 * p.g_ligand5_assembly + l.i_ligand6 * p.g_ligand6_assembly) AS delta_rc_ligand,
       h.sign * h.b * (h.i_porphyrin * p.g_porphyrin_assembly + h.i_pyrrole * p.g_pyrrole_assembly) AS delta_rc_porphyrin
FROM proton_terms AS p
JOIN c ON c.proton_kind = p.proton_kind
LEFT JOIN n ON n.proton_kind = p.proton_kind
LEFT JOIN l ON l.proton_kind = p.proton_kind
LEFT JOIN h ON h.proton_kind = p.proton_kind
LEFT JOIN electric_field_calibrations AS e ON e.is_default AND e.bond = p.bond""",
    },
    'proton_field_shifts': {
        'view': True,
        'description': 'View: the electric-field shift of every proton in proton_terms under every electric-field '
                       'set for its bond (electric_field_calibrations), with the linear and E^2 parts apart: '
                       'delta_el_linear = -1e6 * a * (e_bond + e_bond_neighbors), delta_el_sq = -1e6 * b_sq * '
                       'e_sq_with_neighbors (null for a set without an E^2 term), delta_el their sum, all from the '
                       'field of everything but the proton\'s own residue. Positive is downfield.',
        'columns': [c for c in proton_terms.TABLES['proton_terms']['columns']
                    if c[0] in ('pdb_id', 'model', 'label_asym_id', 'label_seq_id', 'auth_asym_id', 'auth_seq_id',
                                'ins_code', 'comp_id', 'atom', 'heavy_atom', 'bond', 'proton_kind', 'group_averaged',
                                'assembly_id')] + [
            ('calibration', S, 'electric_field_calibrations.calibration.'),
            ('is_default', B, 'The default set for this bond.'),
            ('delta_el_linear', D, 'Shift from the linear term, ppm.'),
            ('delta_el_sq', D, 'Shift from the E^2 term, ppm; null if the set has none.'),
            ('delta_el', D, 'Their sum, ppm.'),
        ],
        'sql': """
SELECT p.pdb_id, p.model, p.label_asym_id, p.label_seq_id, p.auth_asym_id, p.auth_seq_id, p.ins_code, p.comp_id,
       p.atom, p.heavy_atom, p.bond, p.proton_kind, p.group_averaged, p.assembly_id, e.calibration, e.is_default,
       -1e6 * e.a * (p.e_bond + p.e_bond_neighbors) AS delta_el_linear,
       -1e6 * e.b_sq * p.e_sq_with_neighbors AS delta_el_sq,
       -1e6 * (e.a * (p.e_bond + p.e_bond_neighbors) + coalesce(e.b_sq, 0) * p.e_sq_with_neighbors) AS delta_el
FROM proton_terms AS p
JOIN electric_field_calibrations AS e ON e.bond = p.bond""",
    },
}

if proton_terms.ENABLED:
    TABLES.update({name: {k: v for k, v in view.items() if k != 'sql'} for name, view in VIEWS.items()})


def ring_rows() -> list[dict]:
    rows = []
    for calibration, citation, source, verification, notes, scales, intensities in RING_SETS:
        for kind in KINDS:
            for ring, (intensity, sd) in intensities.items():
                rows.append(dict(calibration=calibration, is_default=calibration == DEFAULT_RING_CURRENT,
                                 model='haigh_mallion', proton_kind=kind, ring_name=ring, intensity=intensity,
                                 intensity_sd=sd, b=scales[kind], sign=-1, citation=citation, source=source,
                                 verification=verification, notes=notes))
    return rows


def field_rows() -> list[dict]:
    return [dict(calibration=calibration, is_default=DEFAULT_ELECTRIC_FIELD.get(bond) == calibration, bond=bond, a=a,
                 a_sd=sd, b_sq=b_sq, citation=citation, source=source, verification=verification, notes=notes)
            for calibration, bond, a, sd, b_sq, citation, source, verification, notes in FIELD_SETS]


def _create(con, name: str, rows: list) -> None:
    schema = pa.schema([pa.field(c[0], c[1]) for c in TABLES[name]['columns']])
    con.register('rows_arrow', pa.Table.from_pylist(rows, schema=schema))
    con.execute('CREATE TABLE %s AS SELECT * FROM rows_arrow ORDER BY %s' % (name, TABLES[name]['order']))
    con.unregister('rows_arrow')


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    _create(context.con, 'ring_current_calibrations', ring_rows())
    _create(context.con, 'electric_field_calibrations', field_rows())
    if proton_terms.ENABLED:
        for name, view in VIEWS.items():
            context.con.execute('CREATE VIEW %s AS %s' % (name, view['sql']))
    context.info['calibrations'] = {'default_ring_current': DEFAULT_RING_CURRENT,
                                    'default_electric_field': DEFAULT_ELECTRIC_FIELD,
                                    'ring_current': sorted({s[0] for s in RING_SETS}),
                                    'electric_field': sorted({s[0] for s in FIELD_SETS})}


STEP = ReleaseStep(name='calibrations', tables=TABLES, run=run, enabled=ENABLED)
