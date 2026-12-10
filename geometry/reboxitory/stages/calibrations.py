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

Not included: SHIFTX's electric-field coefficient (Es.c: EPSILON = -1.0E-12, linear term only; its
comment quotes Buckingham 1960 as 2E-12 and -1.0E-18 E^2), because it goes with SHIFTX's own crude
charges (backbone C, O, N and side-chain carboxyl O only), a 3 Å cutoff and the i±1 residues left
out, not with ff14SB charges; no N-H, O-H or E^2 coefficient has been checked (TODO.md E, open
questions).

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
proton_kind, join on c.proton_kind = 'other'). The electric-field shift, where a coefficient exists:

    SELECT ..., -1e6 * e.a * (p.e_bond + p.e_bond_neighbors) AS delta_el
    FROM proton_terms AS p JOIN electric_field_calibrations AS e ON e.bond = p.bond
    WHERE e.calibration = 'case1995'

(sigma = a·E is a shielding, so the shift is its negative, times 1e6 for ppm; drop e_bond_neighbors
to leave out the residues before and after). The view proton_shift_terms does both for every
calibration. To compare with BMRB, join bmrb_shifts_mapped to chains (pdb_id, entity_id =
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
DEFAULT_ELECTRIC_FIELD = 'case1995'

RINGS = ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS')
KINDS = ('amide', 'alpha', 'other')

CASE1995 = 'Case DA (1995) Calibration of ring-current effects in proteins and nucleic acids. J Biomol NMR 6:341-346. ' \
           'doi:10.1007/BF00197633'
SHIFTX = 'Neal S, Nip AM, Zhang H, Wishart DS (2003) Rapid and accurate calculation of protein 1H, 13C and 15N ' \
         'chemical shifts. J Biomol NMR 26:215-240'
CHRISTENSEN = 'Christensen AS (2010) Inferential protein structure determination and refinement using fast, electronic ' \
              'structure based backbone amide chemical shift predictions. MSc thesis, University of Copenhagen. ' \
              'arXiv:1508.00808'

# (calibration, citation, source, verification, notes, {proton kind: b}, {ring: (intensity, sd)})
RING_SETS = [
    ('case1995', CASE1995,
     'Table 3 (p. 344), Haigh-Mallion column (intensity +/- jackknife SD); B = 5.455e-6 Angstrom (p. 343)',
     'publication',
     'Fitted to DFT (density functional) shieldings of methane placed near aromatic rings, together with an '
     'electric-field term (electric_field_calibrations, case1995): C-H protons. The same B for every proton kind.',
     {kind: 5.455 for kind in KINDS},
     {'PHE': (1.46, 0.04), 'TYR': (1.24, 0.02), 'HIS': (1.35, 0.08), 'TRP5': (1.32, 0.08), 'TRP6': (1.24, 0.06)}),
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
]

# (calibration, bond, a (esu), a_sd, citation, source, verification, notes)
FIELD_SETS = [
    ('case1995', 'C-H', -2.69e-12, 0.19e-12, CASE1995, 'Eq. 6 and Table 3 (protein rings, Haigh-Mallion fit)',
     'publication',
     'sigma_el = A * E(C-H), the field from Coulomb\'s law with Amber (Cornell et al. 1995) charges, projected on the '
     'C-H bond. Fitted to methane near aromatic rings (C-H only). Case quotes Buckingham 1960 (-2e-12) and Augspurger '
     '& Dykstra 1991 (-2.6e-12); with the Johnson-Bovey model the fit gives -3.43 +/- 0.29e-12. Higher-order (E^2) '
     'terms are very small for these protons, per the paper.'),
]

TABLES = {
    'ring_current_calibrations': {
        'description': 'Published Haigh-Mallion ring-current calibrations, one row per calibration, proton kind and '
                       'ring type. The ring-current shift of a proton in ppm is sign * b * sum over ring types of '
                       'intensity * g_<ring>_<scope> (proton_terms or ring_protons; join proton_terms on '
                       'proton_kind, ring_protons on proton_kind = \'other\'). With this database\'s g (positive over '
                       'a ring face) sign is -1 for every set: shielded, upfield. Calibrations: "case1995" (Case 1995, '
                       'DFT on methane; the default), "shiftx2003" (SHIFTX\'s constants, from its source code), '
                       '"christensen2010" (DFT on amide protons; a thesis, secondary). "verification" says how each '
                       'value was checked. The view proton_shift_terms applies them.',
        'order': 'calibration, proton_kind, ring_name',
        'columns': [
            ('calibration', S, 'Short name: "case1995", "shiftx2003", "christensen2010".'),
            ('is_default', B, 'The calibration used when the user names none (%s).' % DEFAULT_RING_CURRENT),
            ('model', S, 'The geometric model the constants are for: "haigh_mallion" (this database\'s g).'),
            ('proton_kind', S, 'proton_terms.proton_kind: "amide", "alpha" or "other".'),
            ('ring_name', S, 'PHE, TYR, TRP5, TRP6 or HIS.'),
            ('intensity', D, 'Ring-current intensity relative to benzene (dimensionless).'),
            ('intensity_sd', D, 'Its uncertainty as published (jackknife SD for case1995), or null.'),
            ('b', D, 'Scale factor B in ppm Å (g is in Å^-1).'),
            ('sign', I, '-1: delta(ppm) = sign * b * sum(intensity * g); g > 0 over a ring face, shielded.'),
            ('citation', S, 'The publication.'),
            ('source', S, 'Where exactly the values were read.'),
            ('verification', S, '"publication" (checked against the paper), "source code" (read in the program\'s '
                                'source) or "secondary" (from another publication\'s table).'),
            ('notes', S, 'What the constants were fitted to, and differences from how this database computes g.'),
        ],
    },
    'electric_field_calibrations': {
        'description': 'Published electric-field (Buckingham) shielding coefficients, one row per calibration and '
                       'bond type: sigma = a * E_bond, so the shift in ppm is -1e6 * a * E_bond with E_bond in '
                       'statvolt/cm along X->H (proton_terms.e_bond + e_bond_neighbors, or e_bond alone). Only '
                       'coefficients that were checked are here: Case 1995\'s for C-H. There is none for N-H, O-H or '
                       'S-H protons or for E^2 terms, so no electric-field shift for them (proton_terms still has '
                       'their fields).',
        'order': 'calibration, bond',
        'columns': [
            ('calibration', S, 'Short name, such as "case1995" (the same name as its ring-current set when they '
                               'were fitted together).'),
            ('is_default', B, 'The calibration used when the user names none (%s).' % DEFAULT_ELECTRIC_FIELD),
            ('bond', S, 'proton_terms.bond: "C-H".'),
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
                       'chain or assembly g. delta_el: -1e6 * a * (e_bond + e_bond_neighbors), the field of '
                       'everything but the proton\'s own residue, from the electric-field set of the same name '
                       'and bond; null where there is none (every N-H and O-H, and calibrations without one). '
                       'Positive is downfield.',
        'columns': [c for c in proton_terms.TABLES['proton_terms']['columns']
                    if c[0] in ('pdb_id', 'model', 'label_asym_id', 'label_seq_id', 'auth_asym_id', 'auth_seq_id',
                                'ins_code', 'comp_id', 'atom', 'heavy_atom', 'bond', 'proton_kind', 'group_averaged',
                                'assembly_id', 'n_rings', 'd_nearest_ring', 'd_hb')] + [
            ('calibration', S, 'ring_current_calibrations.calibration.'),
            ('is_default', B, 'The default ring-current calibration.'),
            ('delta_rc_chain', D, 'Ring-current shift from the rings of the proton\'s own chain copy, ppm.'),
            ('delta_rc_assembly', D, 'Ring-current shift from the rings of the whole assembly, ppm.'),
            ('delta_el', D, 'Electric-field shift, ppm, or null.'),
        ],
        'sql': """
WITH c AS (
  SELECT calibration, any_value(is_default) AS is_default, proton_kind, any_value(b) AS b, any_value(sign) AS sign,
         max(intensity) FILTER (WHERE ring_name = 'PHE') AS i_phe, max(intensity) FILTER (WHERE ring_name = 'TYR') AS i_tyr,
         max(intensity) FILTER (WHERE ring_name = 'TRP5') AS i_trp5, max(intensity) FILTER (WHERE ring_name = 'TRP6') AS i_trp6,
         max(intensity) FILTER (WHERE ring_name = 'HIS') AS i_his
  FROM ring_current_calibrations GROUP BY calibration, proton_kind
)
SELECT p.pdb_id, p.model, p.label_asym_id, p.label_seq_id, p.auth_asym_id, p.auth_seq_id, p.ins_code, p.comp_id,
       p.atom, p.heavy_atom, p.bond, p.proton_kind, p.group_averaged, p.assembly_id, p.n_rings, p.d_nearest_ring, p.d_hb,
       c.calibration, c.is_default,
       c.sign * c.b * (c.i_phe * p.g_phe_chain + c.i_tyr * p.g_tyr_chain + c.i_trp5 * p.g_trp5_chain
                       + c.i_trp6 * p.g_trp6_chain + c.i_his * p.g_his_chain) AS delta_rc_chain,
       c.sign * c.b * (c.i_phe * p.g_phe_assembly + c.i_tyr * p.g_tyr_assembly + c.i_trp5 * p.g_trp5_assembly
                       + c.i_trp6 * p.g_trp6_assembly + c.i_his * p.g_his_assembly) AS delta_rc_assembly,
       -1e6 * e.a * (p.e_bond + p.e_bond_neighbors) AS delta_el
FROM proton_terms AS p
JOIN c ON c.proton_kind = p.proton_kind
LEFT JOIN electric_field_calibrations AS e ON e.calibration = c.calibration AND e.bond = p.bond""",
    },
}

if proton_terms.ENABLED:
    TABLES.update({name: {k: v for k, v in view.items() if k != 'sql'} for name, view in VIEWS.items()})


def ring_rows() -> list[dict]:
    rows = []
    for calibration, citation, source, verification, notes, scales, intensities in RING_SETS:
        for kind in KINDS:
            for ring in RINGS:
                intensity, sd = intensities[ring]
                rows.append(dict(calibration=calibration, is_default=calibration == DEFAULT_RING_CURRENT,
                                 model='haigh_mallion', proton_kind=kind, ring_name=ring, intensity=intensity,
                                 intensity_sd=sd, b=scales[kind], sign=-1, citation=citation, source=source,
                                 verification=verification, notes=notes))
    return rows


def field_rows() -> list[dict]:
    return [dict(calibration=calibration, is_default=calibration == DEFAULT_ELECTRIC_FIELD, bond=bond, a=a, a_sd=sd,
                 b_sq=None, citation=citation, source=source, verification=verification, notes=notes)
            for calibration, bond, a, sd, citation, source, verification, notes in FIELD_SETS]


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
