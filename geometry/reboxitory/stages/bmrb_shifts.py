""" BMRB's assigned chemical shifts, the conditions they were measured under, and the sequences of
the protein entities, copied from BMRB's database at release time, so that shifts and structure
geometry can be joined in one SQL query (through bmrb_residue_map). TODO.md: F.

Read with reboxitory.bmrb_db (BMRB's own database, with the BMRB API's configuration file). Every
shift list keeps its identity (entry, list ID): shifts from different lists are never mixed
unless a query chooses to. Text is copied out of PostgreSQL as it is stored (dbloader loads every
NMR-STAR column as text) and converted here, in DuckDB, with TRY_CAST: values that aren't numbers
become null. Without a readable BMRB API configuration (tests, offline runs) the tables are made
empty, and release.json says why.

Conventions follow the BMRB API's MCP tools (server/wsgi/bmrbapi/mcp/semantics.py), whose SQL is
repeated here: temperatures in K, those deposited in °C converted, those recorded in K but below
150 K flagged and not changed; field strengths as the 1H frequency in MHz, parsed from free text.

pH (user, 2026-12-10): bmrb_shift_lists.ph is the H2O-equivalent pH. A value labelled pH* (in its
type or its unit), or labelled pH in a sample whose solvent is all D2O (at least D2O_ONLY_PERCENT
% D2O in every sample behind the list), is a pH-meter reading in D2O, converted with Krężel & Bal
(2004): pH = 0.929 pH* + 0.42 (PH_CONVERSIONS, checked against the paper's abstract, PMID
14659645). A value labelled pD (in its type or unit) is taken back to the pH-meter reading it was
made from, pH* = pD - 0.40 (Glasoe & Long 1960, checked against the paper), and converted the same
way. The value, its labels and the solvents are kept beside it. The API's tools apply the same rule
(semantics.shift_list_ph_sql, user 2026-12-21: pH converted everywhere): keep the two in step; the
API's test_ph.py checks that the constants agree.

Measured order parameters (user, 2026-12-21): Order_param with its list's units and sample
conditions, as deposited, for protein entities, in bmrb_order_parameters; `vector` names the
bond_order vector each one corresponds to (ORDER_PARAMETER_VECTORS), so the measured and the
ensemble S² join in one query.
"""

import logging
import os
import time
from pathlib import Path

import pyarrow as pa

from reboxitory.columns import B, D, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

LD = pa.list_(D)

# The conversions to the H2O-equivalent pH, each to_scale = slope * from_scale + intercept: a pH-meter
#  reading in D2O (pH*) by Krężel & Bal; a pD back to its pH* by Glasoe & Long, then by Krężel & Bal
PH_CONVERSIONS = [
    {'conversion': 'krezel_bal_2004', 'from_scale': 'pH*', 'to_scale': 'pH (H2O equivalent)', 'slope': 0.929,
     'intercept': 0.42,
     'citation': 'Krężel A, Bal W (2004) A formula for correlating pKa values determined in D2O and H2O. J Inorg '
                 'Biochem 98:161-166. doi:10.1016/j.jinorgbio.2003.10.001',
     'checked': 'Against the abstract (PubMed 14659645, 2026-12-10): "A linear correlation between pH-meter '
                'readings in equivalent D2O and H2O solutions ... pKH=0.929pKH*+0.42".'},
    {'conversion': 'glasoe_long_1960', 'from_scale': 'pD', 'to_scale': 'pH*', 'slope': 1.0, 'intercept': -0.40,
     'citation': 'Glasoe PK, Long FA (1960) Use of glass electrodes to measure acidities in deuterium oxide. J Phys '
                 'Chem 64:188-190. doi:10.1021/j100830a521',
     'checked': 'Against the paper (2026-12-10), Eq. 1: "pD = pH meter reading + 0.40", the meter standardized '
                'with H2O buffers; 25 °C, the same 0.40 with four glass electrodes, in acid and base (Tables I, II).'},
]
KREZEL_BAL = PH_CONVERSIONS[0]
GLASOE_LONG = PH_CONVERSIONS[1]
# A sample this much D2O or more counts as D2O (a "pH" measured in it is a pH* reading); our threshold
D2O_ONLY_PERCENT = 90

LIST_KEY = 'Assigned_chem_shift_list_ID: the shift list, measured under one set of sample conditions ' \
           '(bmrb_shift_lists). Don\'t mix shifts of different lists unless that is the intent.'

SHIFT_TABLES = {
    'bmrb_shifts': {
        'description': 'One row per assigned chemical shift of a protein entity (polypeptide(L) or (D)) in BMRB '
                       '(NMR-STAR Atom_chem_shift), every entry, whether or not it is linked to a PDB entry. '
                       'Rows are as deposited: methyl protons are three rows with one value (HG11, HG12, HG13); '
                       'a homo-oligomer can have rows for each copy (entity_assembly_id); the same atom can '
                       'occasionally appear twice in a list. Map to PDB residues with bmrb_residue_map on '
                       '(entry_id, entity_id, comp_index_id), or use the view bmrb_shifts_mapped; shift list '
                       'conditions are in bmrb_shift_lists. RNA and DNA shifts are in bmrb_nucleic_shifts.',
        'order': 'entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID, such as "15000".'),
            ('assigned_chem_shift_list_id', I, LIST_KEY),
            ('shift_id', I, 'Atom_chem_shift.ID: the row\'s number within its list.'),
            ('entity_assembly_id', I, 'Entity_assembly_ID: which copy of the entity in the molecular assembly '
                                      '(homo-oligomers have several).'),
            ('entity_id', S, 'BMRB entity ID (bmrb_residue_map.entity_id).'),
            ('comp_index_id', I, 'BMRB residue number (Comp_index_ID; bmrb_residue_map.comp_index_id, '
                                 'bmrb_sequences.comp_index_id).'),
            ('comp_id', S, 'Residue code, upper case, such as "PHE".'),
            ('atom_id', S, 'Atom name as deposited (IUPAC, as BMRB uses them): "H" is the amide proton, "C" the '
                           'carbonyl carbon, "HB2"/"HB3" geminal protons.'),
            ('atom_type', S, 'Element: H, C, N, ...'),
            ('isotope', I, 'Atom_isotope_number, such as 1, 13, 15 (2 for deuterium shifts).'),
            ('value', D, 'Chemical shift, ppm.'),
            ('value_error', D, 'Its error as deposited, ppm (often null or 0).'),
            ('ambiguity_code', I, 'Ambiguity code: 1 unique; 2 geminal atoms or methyl groups (stereo-assignment '
                                  'not made); 3 aromatic atoms on opposite sides of a ring; 4 within a residue; 5 '
                                  'between residues; 6 between molecules; 9 ambiguous, kind not given. Null if '
                                  'none was deposited.'),
            ('ambiguity_set_id', I, 'Ambiguity_set_ID: shifts with codes 4-6 that share it are assigned to one '
                                    'of the set\'s atoms, not necessarily this one.'),
        ],
    },
    'bmrb_shift_lists': {
        'description': 'One row per assigned chemical shift list in BMRB (every macromolecule entry): the sample '
                       'conditions it was measured under and the field strengths of the experiments behind it. '
                       'Join bmrb_shifts, or bmrb_nucleic_shifts for RNA and DNA, on (entry_id, '
                       'assigned_chem_shift_list_id).',
        'order': 'entry_id, assigned_chem_shift_list_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('assigned_chem_shift_list_id', I, 'Assigned_chem_shift_list_ID.'),
            ('sample_condition_list_id', I, 'The sample condition list the conditions come from.'),
            ('ph', D, 'pH, H2O equivalent: as deposited for a pH; for a pH* (a pH-meter reading in D2O, labelled '
                      'so or assumed: ph_scale) %s * pH* + %s (Krężel & Bal 2004); for a pD, first pH* = pD %s '
                      '(Glasoe & Long 1960). Constants and citations: ph_conversions. Null when none was '
                      'deposited.' % (KREZEL_BAL['slope'], KREZEL_BAL['intercept'], GLASOE_LONG['intercept'])),
            ('ph_deposited', D, 'The pH-type value as deposited (Sample_condition_variable of type pH, pH* or pD; '
                                'pH first if there are several).'),
            ('ph_deposited_type', S, 'Its Type as deposited ("pH", "pH*" or "pD").'),
            ('ph_deposited_units', S, 'Its Val_units as deposited (often "pH" whatever the type, or "n/a").'),
            ('ph_scale', S, 'What the deposited value is taken to be: "pD" if its type or unit says pD; "pH*" if '
                            'either says pH*, or if it says pH and every sample behind the list is at least %d %% '
                            'D2O (ph_scale_assumed); else "pH".' % D2O_ONLY_PERCENT),
            ('ph_scale_assumed', B, 'ph_scale is "pH*" only because the sample is D2O (the value was labelled pH).'),
            ('ph_conversion', S, 'How ph was obtained: "as deposited", "krezel_bal_2004" (a pH*), or "glasoe_long_1960+krezel_bal_2004" (a pD).'),
            ('solvent_systems', LS, 'Sample.Solvent_system (free text) of the samples behind the list (see '
                                    'solvent_source), such as "90% H2O/10% D2O".'),
            ('solvent_source', S, '"shift list experiments" (samples of the experiments linked to the list) or "all '
                                  'samples in the entry" when none are linked; null when there are none.'),
            ('d2o_only', B, 'Every one of those samples is at least %d %% D2O (parsed from "N%% D2O", or "D2O" '
                            'alone; a text naming several D2O fractions, such as "... or 100%% D2O", counts as not). '
                            'Null without samples.' % D2O_ONLY_PERCENT),
            ('temperature_k', D, 'Temperature, K. Values deposited in °C are converted (+273.15); values with '
                                 'another unit, ranges and blanks are null.'),
            ('temperature_raw', S, 'The temperature as deposited, value and unit.'),
            ('temperature_flag', S, 'Set when temperature_k is below 150 K: recorded in K, but probably °C. Not '
                                    'corrected.'),
            ('pressure', D, 'Pressure as deposited, in pressure_units (null if not a number).'),
            ('pressure_units', S, 'Its unit as deposited, such as "atm" or "bar".'),
            ('ionic_strength', D, 'Ionic strength as deposited, in ionic_strength_units.'),
            ('ionic_strength_units', S, 'Its unit as deposited, such as "M" or "mM".'),
            ('field_strengths_mhz', LD, 'Distinct spectrometer field strengths, as 1H frequency in MHz, of the '
                                        'experiments behind the list (see field_strength_source); text naming '
                                        'several fields, or 0, gives none.'),
            ('field_strengths_raw', LS, 'The same, as deposited (free text).'),
            ('field_strength_source', S, '"shift list experiments" (the experiments linked to the list), or '
                                         '"all spectrometers in the entry" when none are linked (common in older '
                                         'entries: some of those spectrometers may not have been used for the '
                                         'shifts); null when there are none.'),
            ('experiment_count', I, 'Experiments linked to the list.'),
            ('n_shifts', I, 'Rows of the list in bmrb_shifts (protein shifts only; 0 for lists of nucleic acids '
                            'or ligands only).'),
        ],
    },
    'ph_conversions': {
        'description': 'The published conversions bmrb_shift_lists.ph uses, with their citations: pH = slope * '
                       'value + intercept.',
        'order': 'conversion',
        'columns': [
            ('conversion', S, 'Its name, as in bmrb_shift_lists.ph_conversion.'),
            ('from_scale', S, 'The scale converted from.'),
            ('to_scale', S, 'The scale converted to.'),
            ('slope', D, 'Slope.'),
            ('intercept', D, 'Intercept.'),
            ('citation', S, 'Where it is from.'),
            ('checked', S, 'How it was checked against the source.'),
        ],
    },
    'bmrb_order_parameters': {
        'description': 'One row per order parameter (Order_param) of a protein entity in BMRB: model-free '
                       'analyses of relaxation data, as deposited, with the units of their list '
                       '(Order_parameter_list). Measured, unlike bond_order, which is the spread of deposited '
                       'models; join them on vector. The time constants are in the units their list gives (s, '
                       'ps and ns all occur; often none). A methyl S² may be of the symmetry axis or of the C-H '
                       'bond (the axis value times about 0.111): the deposition does not say; see the entry. '
                       'Conditions: bmrb_shift_lists has none for these lists; join the entry\'s '
                       'Sample_condition_variable through query_nmrstar on sample_condition_list_id.',
        'order': 'entry_id, order_parameter_list_id, entity_assembly_id, comp_index_id, atom_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('order_parameter_list_id', I, 'Order_parameter_list_ID: the list (one analysis).'),
            ('sample_condition_list_id', I, 'The list\'s Sample_condition_list_ID.'),
            ('order_param_id', I, 'Order_param.ID: the row\'s number within its list.'),
            ('entity_assembly_id', I, 'Entity_assembly_ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number (Comp_index_ID).'),
            ('comp_id', S, 'Residue code, upper case.'),
            ('atom_id', S, 'The atom as deposited: usually N (the N-H bond), a methyl carbon (CD1) or one of its '
                           'protons (HD1).'),
            ('atom_type', S, 'Element.'),
            ('isotope', I, 'Atom_isotope_number.'),
            ('vector', S, 'The bond_order vector this corresponds to: "N-H" (N or H, not Pro), "CA-HA" (CA or HA), '
                          '"NE1-HE1" (Trp), or a methyl axis ("CB-CG1", "CG-CD1", ...) for a methyl carbon or its '
                          'protons; null for anything else.'),
            ('s2', D, 'Order_param_val: the (generalised) order parameter S².'),
            ('s2_err', D, 'Its fit error.'),
            ('tau_e', D, 'Tau_e_val, in tau_e_units.'),
            ('tau_e_err', D, 'Its fit error.'),
            ('tau_f', D, 'Tau_f_val (extended model-free, fast), in tau_f_units.'),
            ('tau_f_err', D, 'Its fit error.'),
            ('tau_s', D, 'Tau_s_val (extended model-free, slow), in tau_s_units.'),
            ('tau_s_err', D, 'Its fit error.'),
            ('rex', D, 'Rex_val, exchange contribution, in rex_units at rex_field_strength.'),
            ('rex_err', D, 'Its fit error.'),
            ('sf2', D, 'Sf2_val (extended model-free, fast).'),
            ('ss2', D, 'Ss2_val (extended model-free, slow).'),
            ('model_fit', S, 'Model_fit: the model-free model chosen, as deposited.'),
            ('model_free_sse', D, 'Model_free_sum_squared_errs.'),
            ('tau_e_units', S, 'The list\'s Tau_e_val_units, as deposited.'),
            ('tau_f_units', S, 'The list\'s Tau_f_val_units.'),
            ('tau_s_units', S, 'The list\'s Tau_s_val_units.'),
            ('rex_units', S, 'The list\'s Rex_val_units.'),
            ('rex_field_strength', S, 'The list\'s Rex_field_strength, as deposited (free text).'),
        ],
    },
    'bmrb_sequences': {
        'description': 'One row per residue of every protein entity (polypeptide(L) or (D)) in BMRB '
                       '(Entity_poly_seq), assigned or not: for neighbours of a residue, and for counting the '
                       'residues of an entity that have shifts.',
        'order': 'entry_id, entity_id, comp_index_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'Residue number (Comp_index_ID).'),
            ('comp_id', S, 'Residue code, upper case (where several are deposited at one position, the '
                           'alphabetically first).'),
            ('entity_length', I, 'Residues in the entity.'),
        ],
    },
}

# Views are documented like tables ('view': True); ingest checks they exist and exports no Parquet
#  file for them, since they are defined over tables that are exported
VIEWS = {
    'bmrb_shifts_mapped': {
        'view': True,
        'description': 'View: bmrb_shifts joined to bmrb_residue_map and bmrb_entity_map, one row per shift and '
                       'PDB entity its residue maps to (none for unmapped residues; several when the BMRB entity '
                       'maps to several PDB entities or entries). The geometry key is (pdb_id, pdb_entity_id, '
                       'label_seq_id): join chains on pdb_id and chains.entity_id = pdb_entity_id, then residues, '
                       'rings, donors or ring_protons on (pdb_id, label_asym_id, label_seq_id); every chain of the '
                       'entity matches. Filter on match_types (usually exact links only: list_contains(match_types, '
                       '\'exact\')) and identical.',
        'columns': SHIFT_TABLES['bmrb_shifts']['columns'] + [
            ('pdb_id', S, 'PDB ID.'),
            ('pdb_entity_id', S, 'PDB entity ID.'),
            ('label_seq_id', I, 'mmCIF label_seq_id of the PDB residue.'),
            ('pdb_comp_id', S, 'PDB residue code.'),
            ('identical', B, 'The BMRB and PDB residues are the same (non-standard ones as their parent).'),
            ('match_types', LS, 'bmrb_entity_map.match_types: the kinds of link behind this pairing.'),
            ('best', B, 'bmrb_entity_map.best.'),
        ],
        'sql': """
SELECT s.*, r.pdb_id, r.pdb_entity_id, r.label_seq_id, r.pdb_comp_id, r.identical, m.match_types, m.best
FROM bmrb_shifts AS s
JOIN bmrb_residue_map AS r ON r.entry_id = s.entry_id AND r.entity_id = s.entity_id AND r.comp_index_id = s.comp_index_id
JOIN bmrb_entity_map AS m ON m.entry_id = r.entry_id AND m.entity_id = r.entity_id AND m.pdb_id = r.pdb_id
 AND m.pdb_entity_id = r.pdb_entity_id""",
    },
    'bmrb_order_parameters_mapped': {
        'view': True,
        'description': 'View: bmrb_order_parameters joined to bmrb_residue_map and bmrb_entity_map, as '
                       'bmrb_shifts_mapped: one row per order parameter and PDB entity its residue maps to. To '
                       'compare with the ensemble S² of a deposited structure: join chains (pdb_id, entity_id = '
                       'pdb_entity_id), then bond_order on (pdb_id, label_asym_id, label_seq_id, vector).',
        'columns': SHIFT_TABLES['bmrb_order_parameters']['columns'] + [
            ('pdb_id', S, 'PDB ID.'),
            ('pdb_entity_id', S, 'PDB entity ID.'),
            ('label_seq_id', I, 'mmCIF label_seq_id of the PDB residue.'),
            ('pdb_comp_id', S, 'PDB residue code.'),
            ('identical', B, 'The BMRB and PDB residues are the same (non-standard ones as their parent).'),
            ('match_types', LS, 'bmrb_entity_map.match_types: the kinds of link behind this pairing.'),
            ('best', B, 'bmrb_entity_map.best.'),
        ],
        'sql': """
SELECT o.*, r.pdb_id, r.pdb_entity_id, r.label_seq_id, r.pdb_comp_id, r.identical, m.match_types, m.best
FROM bmrb_order_parameters AS o
JOIN bmrb_residue_map AS r ON r.entry_id = o.entry_id AND r.entity_id = o.entity_id AND r.comp_index_id = o.comp_index_id
JOIN bmrb_entity_map AS m ON m.entry_id = r.entry_id AND m.entity_id = r.entity_id AND m.pdb_id = r.pdb_id
 AND m.pdb_entity_id = r.pdb_entity_id""",
    },
}

PARAMETERS = {}

# --------------------------------------------------------------------------------------------------------
# PostgreSQL side: text out, as stored
# --------------------------------------------------------------------------------------------------------

PROTEIN = """e."Polymer_type" IN ('polypeptide(L)', 'polypeptide(D)')"""

SHIFTS_SQL = """
SELECT cs."Entry_ID", cs."Assigned_chem_shift_list_ID", cs."ID", cs."Entity_assembly_ID", cs."Entity_ID",
       cs."Comp_index_ID", cs."Comp_ID", cs."Atom_ID", cs."Atom_type", cs."Atom_isotope_number", cs."Val",
       cs."Val_err", cs."Ambiguity_code", cs."Ambiguity_set_ID"
FROM macromolecules."Atom_chem_shift" AS cs
JOIN macromolecules."Entity" AS e ON e."Entry_ID" = cs."Entry_ID" AND e."ID" = cs."Entity_ID"
WHERE {protein}""".format(protein=PROTEIN)

ORDER_PARAMETERS_SQL = """
SELECT op."Entry_ID", op."Order_parameter_list_ID", opl."Sample_condition_list_ID", op."ID", op."Entity_assembly_ID",
       op."Entity_ID", op."Comp_index_ID", op."Comp_ID", op."Atom_ID", op."Atom_type", op."Atom_isotope_number",
       op."Order_param_val", op."Order_param_val_fit_err", op."Tau_e_val", op."Tau_e_val_fit_err", op."Tau_f_val",
       op."Tau_f_val_fit_err", op."Tau_s_val", op."Tau_s_val_fit_err", op."Rex_val", op."Rex_val_fit_err",
       op."Sf2_val", op."Ss2_val", op."Model_fit", op."Model_free_sum_squared_errs", opl."Tau_e_val_units",
       opl."Tau_f_val_units", opl."Tau_s_val_units", opl."Rex_val_units", opl."Rex_field_strength"
FROM macromolecules."Order_param" AS op
JOIN macromolecules."Entity" AS e ON e."Entry_ID" = op."Entry_ID" AND e."ID" = op."Entity_ID"
LEFT JOIN macromolecules."Order_parameter_list" AS opl
       ON opl."Entry_ID" = op."Entry_ID" AND opl."ID" = op."Order_parameter_list_ID"
WHERE {protein}""".format(protein=PROTEIN)

SEQUENCES_SQL = """
SELECT s."Entry_ID", s."Entity_ID", s."Comp_index_ID", s."Mon_ID"
FROM macromolecules."Entity_poly_seq" AS s
JOIN macromolecules."Entity" AS e ON e."Entry_ID" = s."Entry_ID" AND e."ID" = s."Entity_ID"
WHERE {protein}""".format(protein=PROTEIN)

# 1H gyromagnetic ratio / 2π, MHz per tesla, and the temperature below which a value recorded in K is
#  flagged: both as in the API's mcp/semantics.py
PROTON_MHZ_PER_TESLA = 42.577
IMPLAUSIBLE_TEMPERATURE_K = 150


def _temperature_k(value: str, units: str) -> str:
    """ The API's semantics.temperature_k (the rule of dbloader's web.temperature_k). Keep in step. """

    # A unit in the value itself wins over the units tag ("298 K" with units "C" is 298 K)
    value = "replace({v}, ',', '.')".format(v=value)
    number = ("web.convert_to_numeric(regexp_replace({v}, '^\\s*([0-9]+(\\.[0-9]+)?)\\s*(\\u00b0?\\s*[CK])?\\s*$', "
              "'\\1', 'i'))").format(v=value)
    return """CASE
    WHEN {v} ~* '^\\s*[0-9.]+\\s*\\u00b0?\\s*C\\s*$' THEN {n} + 273.15
    WHEN {v} ~* '^\\s*[0-9.]+\\s*K\\s*$' THEN {n}
    WHEN {u} ~* '^\\s*\\u00b0?\\s*C(elsius)?\\s*$' THEN {n} + 273.15
    WHEN {u} ~* '^\\s*K(elvin)?\\s*$' THEN {n}
END""".format(u=units, v=value, n=number)


def _field_strength_mhz(value: str) -> str:
    """ The API's semantics.field_strength_mhz. Keep in step. """

    return """CASE
    WHEN {v} ~ '[0-9]{{3}}[^0-9.]+[0-9]{{3}}' AND {v} !~* 'T(esla)?\\M.*MHz|MHz.*T(esla)?\\M' THEN NULL
    WHEN {v} ~* '[0-9]+([.,][0-9]+)?\\s*M(Hz)?\\M'
        THEN web.convert_to_numeric(replace(substring({v} FROM '(?i)([0-9]+(?:[.,][0-9]+)?)\\s*M(?:Hz)?\\M'),
                                            ',', '.'))
    WHEN {v} ~ '^\\s*[0-9]+(\\.[0-9]+)?\\s*$' AND web.convert_to_numeric({v}) BETWEEN 100 AND 1500
        THEN web.convert_to_numeric({v})
    WHEN {v} ~* '^\\s*[0-9]+([.,][0-9]+)?\\s*T(esla)?\\s*$'
        THEN round(web.convert_to_numeric(replace(substring({v} FROM '[0-9]+(?:[.,][0-9]+)?'), ',', '.'))
                   * {ratio})
    ELSE NULL
END""".format(v=value, ratio=PROTON_MHZ_PER_TESLA)


# The API's semantics.shift_list_conditions_sql (over the whole archive), with pressure and ionic
#  strength as number and unit rather than one text, and the arrays as JSON for the CSV
SHIFT_LISTS_SQL = """
SELECT acl."Entry_ID", acl."ID", acl."Sample_condition_list_ID",
       web.convert_to_numeric(cond.ph_val), cond.temperature_k, cond.temperature_raw, cond.pressure,
       cond.pressure_units,
       cond.ionic_strength, cond.ionic_strength_units,
       array_to_json(CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN fields.field_strengths_mhz
                          ELSE coalesce(entry_fields.field_strengths_mhz, '{{}}') END),
       array_to_json(CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN coalesce(fields.field_strengths_raw, '{{}}')
                          ELSE coalesce(entry_fields.field_strengths_raw, '{{}}') END),
       CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN 'shift list experiments'
            WHEN entry_fields.field_strengths_mhz IS NOT NULL THEN 'all spectrometers in the entry'
            END,
       coalesce(fields.experiment_count, 0),
       cond.ph_val, cond.ph_type, cond.ph_units,
       array_to_json(coalesce(solvents.solvents, entry_solvents.solvents, '{{}}')),
       CASE WHEN solvents.solvents IS NOT NULL THEN 'shift list experiments'
            WHEN entry_solvents.solvents IS NOT NULL THEN 'all samples in the entry' END
FROM macromolecules."Assigned_chem_shift_list" AS acl
LEFT JOIN (
    SELECT scv."Entry_ID", scv."Sample_condition_list_ID",
           (array_agg(scv."Val" ORDER BY {ph_order}) FILTER (WHERE {ph_type}))[1] AS ph_val,
           (array_agg(scv."Type" ORDER BY {ph_order}) FILTER (WHERE {ph_type}))[1] AS ph_type,
           (array_agg(scv."Val_units" ORDER BY {ph_order}) FILTER (WHERE {ph_type}))[1] AS ph_units,
           max({temperature}) FILTER (WHERE scv."Type" = 'temperature') AS temperature_k,
           max(concat_ws(' ', scv."Val", scv."Val_units")) FILTER (WHERE scv."Type" = 'temperature')
               AS temperature_raw,
           max(web.convert_to_numeric(scv."Val")) FILTER (WHERE scv."Type" = 'pressure') AS pressure,
           max(scv."Val_units") FILTER (WHERE scv."Type" = 'pressure') AS pressure_units,
           max(web.convert_to_numeric(scv."Val")) FILTER (WHERE scv."Type" = 'ionic strength') AS ionic_strength,
           max(scv."Val_units") FILTER (WHERE scv."Type" = 'ionic strength') AS ionic_strength_units
    FROM macromolecules."Sample_condition_variable" AS scv
    GROUP BY scv."Entry_ID", scv."Sample_condition_list_ID"
) AS cond ON cond."Entry_ID" = acl."Entry_ID" AND cond."Sample_condition_list_ID" = acl."Sample_condition_list_ID"
LEFT JOIN (
    SELECT cse."Entry_ID", cse."Assigned_chem_shift_list_ID",
           array_agg(DISTINCT {field} ORDER BY {field}) FILTER (WHERE {field} IS NOT NULL) AS field_strengths_mhz,
           array_agg(DISTINCT spec."Field_strength") FILTER (WHERE spec."Field_strength" IS NOT NULL)
               AS field_strengths_raw,
           count(DISTINCT cse."Experiment_ID") AS experiment_count
    FROM macromolecules."Chem_shift_experiment" AS cse
    LEFT JOIN macromolecules."Experiment" AS exp
           ON exp."Entry_ID" = cse."Entry_ID" AND exp."ID" = cse."Experiment_ID"
    LEFT JOIN macromolecules."NMR_spectrometer" AS spec
           ON spec."Entry_ID" = exp."Entry_ID" AND spec."ID" = exp."NMR_spectrometer_ID"
    GROUP BY cse."Entry_ID", cse."Assigned_chem_shift_list_ID"
) AS fields ON fields."Entry_ID" = acl."Entry_ID" AND fields."Assigned_chem_shift_list_ID" = acl."ID"
LEFT JOIN (
    SELECT cse."Entry_ID", cse."Assigned_chem_shift_list_ID",
           array_agg(DISTINCT smp."Solvent_system") FILTER (WHERE smp."Solvent_system" IS NOT NULL) AS solvents
    FROM macromolecules."Chem_shift_experiment" AS cse
    JOIN macromolecules."Sample" AS smp ON smp."Entry_ID" = cse."Entry_ID" AND smp."ID" = cse."Sample_ID"
    GROUP BY cse."Entry_ID", cse."Assigned_chem_shift_list_ID"
) AS solvents ON solvents."Entry_ID" = acl."Entry_ID" AND solvents."Assigned_chem_shift_list_ID" = acl."ID"
LEFT JOIN (
    SELECT smp."Entry_ID",
           array_agg(DISTINCT smp."Solvent_system") FILTER (WHERE smp."Solvent_system" IS NOT NULL) AS solvents
    FROM macromolecules."Sample" AS smp
    GROUP BY smp."Entry_ID"
) AS entry_solvents ON entry_solvents."Entry_ID" = acl."Entry_ID"
LEFT JOIN (
    SELECT spec."Entry_ID",
           array_agg(DISTINCT {field} ORDER BY {field}) FILTER (WHERE {field} IS NOT NULL) AS field_strengths_mhz,
           array_agg(DISTINCT spec."Field_strength") FILTER (WHERE spec."Field_strength" IS NOT NULL)
               AS field_strengths_raw
    FROM macromolecules."NMR_spectrometer" AS spec
    GROUP BY spec."Entry_ID"
) AS entry_fields ON entry_fields."Entry_ID" = acl."Entry_ID"
""".format(temperature=_temperature_k('scv."Val"', 'scv."Val_units"'),
           field=_field_strength_mhz('spec."Field_strength"'),
           ph_type="""lower(trim(scv."Type")) IN ('ph', 'ph*', 'pd')""",
           ph_order='CASE lower(trim(scv."Type")) WHEN \'ph\' THEN 1 WHEN \'ph*\' THEN 2 ELSE 3 END, scv."Val"')

# --------------------------------------------------------------------------------------------------------
# DuckDB side: typed tables from the copied text
# --------------------------------------------------------------------------------------------------------


def _int(column: str) -> str:
    """ An integer from text such as "12" or "12.0"; null otherwise. """
    return 'TRY_CAST(TRY_CAST(%s AS DOUBLE) AS INTEGER)' % column


def _text(column: str) -> str:
    return "nullif(trim(%s), '')" % column


CREATE_SHIFTS = """
CREATE TABLE bmrb_shifts AS
SELECT {text_entry} AS entry_id, {list_id} AS assigned_chem_shift_list_id, {shift_id} AS shift_id,
       {assembly} AS entity_assembly_id, {text_entity} AS entity_id, {comp_index} AS comp_index_id,
       upper({text_comp}) AS comp_id, {text_atom} AS atom_id, upper({text_type}) AS atom_type,
       {isotope} AS isotope, TRY_CAST(c11 AS DOUBLE) AS value, TRY_CAST(c12 AS DOUBLE) AS value_error,
       {ambiguity} AS ambiguity_code, {ambiguity_set} AS ambiguity_set_id
FROM read_csv(?, header = false, all_varchar = true, quote = '"', escape = '"', new_line = '\\n',
              columns = {{{columns}}})
WHERE TRY_CAST(c11 AS DOUBLE) IS NOT NULL AND {comp_index} IS NOT NULL AND {text_atom} IS NOT NULL
ORDER BY entry_id, assigned_chem_shift_list_id, entity_assembly_id, comp_index_id, atom_id""".format(
    text_entry=_text('c1'), list_id=_int('c2'), shift_id=_int('c3'), assembly=_int('c4'), text_entity=_text('c5'),
    comp_index=_int('c6'), text_comp=_text('c7'), text_atom=_text('c8'), text_type=_text('c9'), isotope=_int('c10'),
    ambiguity=_int('c13'), ambiguity_set=_int('c14'),
    columns=', '.join("'c%d': 'VARCHAR'" % i for i in range(1, 15)))

# Which bond_order vector (stages/ensembles.py) an order parameter's atom stands for: backbone N-H
#  (N or H), CA-HA, Trp NE1-HE1, and the methyl axes, named by the methyl carbon or its protons
_METHYL_AXES = {'ALA': {'CB': 'CA-CB'}, 'VAL': {'CG1': 'CB-CG1', 'CG2': 'CB-CG2'},
                'LEU': {'CD1': 'CG-CD1', 'CD2': 'CG-CD2'}, 'ILE': {'CG2': 'CB-CG2', 'CD1': 'CG1-CD1'},
                'THR': {'CG2': 'CB-CG2'}, 'MET': {'CE': 'SD-CE'}}
_AMINO_ACIDS = ('ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE',
                'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL')


def order_parameter_vectors() -> list[tuple[str, str, str]]:
    """ (comp_id, atom_id, bond_order vector) for every atom name an order parameter may be deposited under. """

    rows = []
    for comp in _AMINO_ACIDS:
        if comp != 'PRO':
            rows += [(comp, 'N', 'N-H'), (comp, 'H', 'N-H')]
        if comp != 'GLY':
            rows += [(comp, 'CA', 'CA-HA'), (comp, 'HA', 'CA-HA')]
        for carbon, vector in _METHYL_AXES.get(comp, {}).items():
            proton = 'H' + carbon[1:]
            rows += [(comp, carbon, vector), (comp, proton, vector)]
            rows += [(comp, proton + digit, vector) for digit in '123']
    rows += [('TRP', 'NE1', 'NE1-HE1'), ('TRP', 'HE1', 'NE1-HE1')]
    return rows


def _double(column: str) -> str:
    return 'TRY_CAST(%s AS DOUBLE)' % column


CREATE_ORDER_PARAMETERS = """
CREATE TABLE bmrb_order_parameters AS
WITH o AS (
  SELECT {entry} AS entry_id, {list_id} AS order_parameter_list_id, {conditions} AS sample_condition_list_id,
         {row_id} AS order_param_id, {assembly} AS entity_assembly_id, {entity} AS entity_id,
         {comp_index} AS comp_index_id, upper({comp}) AS comp_id, {atom} AS atom_id, upper({atom_type}) AS atom_type,
         {isotope} AS isotope, {values}, {model_fit} AS model_fit, {sse} AS model_free_sse, {units}
  FROM read_csv(?, header = false, all_varchar = true, quote = '"', escape = '"', new_line = '\\n',
                columns = {{{columns}}})
  WHERE {comp_index} IS NOT NULL AND {atom} IS NOT NULL
)
SELECT o.entry_id, o.order_parameter_list_id, o.sample_condition_list_id, o.order_param_id, o.entity_assembly_id,
       o.entity_id, o.comp_index_id, o.comp_id, o.atom_id, o.atom_type, o.isotope, v.vector, o.* EXCLUDE (
         entry_id, order_parameter_list_id, sample_condition_list_id, order_param_id, entity_assembly_id, entity_id,
         comp_index_id, comp_id, atom_id, atom_type, isotope)
FROM o LEFT JOIN (VALUES {vectors}) AS v (comp_id, atom_id, vector) ON v.comp_id = o.comp_id AND v.atom_id = o.atom_id
ORDER BY o.entry_id, o.order_parameter_list_id, o.entity_assembly_id, o.comp_index_id, o.atom_id""".format(
    entry=_text('c1'), list_id=_int('c2'), conditions=_int('c3'), row_id=_int('c4'), assembly=_int('c5'),
    entity=_text('c6'), comp_index=_int('c7'), comp=_text('c8'), atom=_text('c9'), atom_type=_text('c10'),
    isotope=_int('c11'),
    values=', '.join('%s AS %s' % (_double('c%d' % i), name) for i, name in zip(
        range(12, 24), ('s2', 's2_err', 'tau_e', 'tau_e_err', 'tau_f', 'tau_f_err', 'tau_s', 'tau_s_err', 'rex',
                        'rex_err', 'sf2', 'ss2'))),
    model_fit=_text('c24'), sse=_double('c25'),
    units=', '.join('%s AS %s' % (_text('c%d' % i), name) for i, name in zip(
        range(26, 31), ('tau_e_units', 'tau_f_units', 'tau_s_units', 'rex_units', 'rex_field_strength'))),
    vectors=', '.join("('%s', '%s', '%s')" % row for row in order_parameter_vectors()),
    columns=', '.join("'c%d': 'VARCHAR'" % i for i in range(1, 31)))

CREATE_SEQUENCES = """
CREATE TABLE bmrb_sequences AS
WITH residues AS (
  SELECT {entry} AS entry_id, {entity} AS entity_id, {comp_index} AS comp_index_id, min(upper({comp})) AS comp_id
  FROM read_csv(?, header = false, all_varchar = true, quote = '"', escape = '"', new_line = '\\n',
                columns = {{'c1': 'VARCHAR', 'c2': 'VARCHAR', 'c3': 'VARCHAR', 'c4': 'VARCHAR'}})
  WHERE {comp_index} IS NOT NULL AND {comp} IS NOT NULL
  GROUP BY ALL
)
SELECT *, count(*) OVER (PARTITION BY entry_id, entity_id)::INTEGER AS entity_length
FROM residues
ORDER BY entry_id, entity_id, comp_index_id""".format(entry=_text('c1'), entity=_text('c2'), comp_index=_int('c3'),
                                                      comp=_text('c4'))

CREATE_SHIFT_LISTS = """
CREATE TABLE bmrb_shift_lists AS
WITH lists AS (
  SELECT {entry} AS entry_id, {list_id} AS assigned_chem_shift_list_id, {conditions} AS sample_condition_list_id,
         TRY_CAST(c4 AS DOUBLE) AS ph, TRY_CAST(c5 AS DOUBLE) AS temperature_k, {temperature_raw} AS temperature_raw,
         TRY_CAST(c7 AS DOUBLE) AS pressure, {pressure_units} AS pressure_units,
         TRY_CAST(c9 AS DOUBLE) AS ionic_strength, {ionic_units} AS ionic_strength_units,
         from_json(c11, '["DOUBLE"]') AS field_strengths_mhz, from_json(c12, '["VARCHAR"]') AS field_strengths_raw,
         {source} AS field_strength_source, {experiments} AS experiment_count,
         {ph_type} AS ph_deposited_type, {ph_units} AS ph_deposited_units,
         from_json(c18, '["VARCHAR"]') AS solvent_systems, {solvent_source} AS solvent_source
  FROM read_csv(?, header = false, all_varchar = true, quote = '"', escape = '"', new_line = '\\n',
                columns = {{{columns}}})
),
solvents AS (
  -- Percent D2O of each sample: "N% D2O" once in the text, or "D2O" alone; else null
  SELECT *, list_transform(solvent_systems, lambda t: CASE
             WHEN len(regexp_extract_all(t, '([0-9]+(?:\\.[0-9]+)?)\\s*%\\s*[Dd]2[Oo]', 1)) = 1
                 THEN TRY_CAST(regexp_extract(t, '([0-9]+(?:\\.[0-9]+)?)\\s*%\\s*[Dd]2[Oo]', 1) AS DOUBLE)
             WHEN regexp_matches(t, '^\\s*[Dd]2[Oo]\\s*$') THEN 100.0 END) AS d2o_percents
  FROM lists
),
scales AS (
  SELECT *,
         CASE WHEN len(d2o_percents) > 0
              THEN len(list_filter(d2o_percents, lambda x: x IS NULL OR x < {d2o_only})) = 0 END AS d2o_only,
         CASE WHEN lower(ph_deposited_type) = 'pd' OR lower(ph_deposited_units) = 'pd' THEN 'pD'
              WHEN lower(ph_deposited_type) = 'ph*' OR lower(ph_deposited_units) = 'ph*' THEN 'pH*'
              WHEN ph_deposited_type IS NOT NULL THEN 'pH' END AS ph_label
  FROM solvents
),
converted AS (
  SELECT *,
         CASE WHEN ph_label = 'pH' AND d2o_only THEN 'pH*' ELSE ph_label END AS ph_scale,
         coalesce(ph_label = 'pH' AND d2o_only, false) AS ph_scale_assumed
  FROM scales
)
SELECT l.entry_id, l.assigned_chem_shift_list_id, l.sample_condition_list_id,
       CASE l.ph_scale WHEN 'pH' THEN l.ph WHEN 'pH*' THEN {slope} * l.ph + {intercept}
                       WHEN 'pD' THEN {slope} * ({pd_slope} * l.ph + {pd_intercept}) + {intercept} END AS ph,
       l.ph AS ph_deposited, l.ph_deposited_type, l.ph_deposited_units,
       CASE WHEN l.ph IS NOT NULL THEN l.ph_scale END AS ph_scale,
       l.ph IS NOT NULL AND l.ph_scale_assumed AS ph_scale_assumed,
       CASE WHEN l.ph IS NULL THEN NULL WHEN l.ph_scale = 'pH' THEN 'as deposited'
            WHEN l.ph_scale = 'pH*' THEN '{conversion}' WHEN l.ph_scale = 'pD' THEN '{pd_conversion}+{conversion}'
       END AS ph_conversion,
       l.solvent_systems, l.solvent_source, l.d2o_only,
       l.temperature_k, l.temperature_raw,
       CASE WHEN l.temperature_k < {implausible} THEN 'recorded in K but below {implausible} K; probably °C' END
           AS temperature_flag,
       l.pressure, l.pressure_units, l.ionic_strength, l.ionic_strength_units, l.field_strengths_mhz,
       l.field_strengths_raw, l.field_strength_source, l.experiment_count,
       coalesce(n.n_shifts, 0)::INTEGER AS n_shifts
FROM converted AS l
LEFT JOIN (SELECT entry_id, assigned_chem_shift_list_id, count(*) AS n_shifts FROM bmrb_shifts GROUP BY ALL) AS n
       ON n.entry_id = l.entry_id AND n.assigned_chem_shift_list_id = l.assigned_chem_shift_list_id
WHERE l.entry_id IS NOT NULL AND l.assigned_chem_shift_list_id IS NOT NULL
ORDER BY l.entry_id, l.assigned_chem_shift_list_id""".format(
    entry=_text('c1'), list_id=_int('c2'), conditions=_int('c3'), temperature_raw=_text('c6'),
    pressure_units=_text('c8'), ionic_units=_text('c10'), source=_text('c13'), experiments=_int('c14'),
    implausible=IMPLAUSIBLE_TEMPERATURE_K, columns=', '.join("'c%d': 'VARCHAR'" % i for i in range(1, 20)),
    ph_type=_text('c16'), ph_units=_text('c17'), solvent_source=_text('c19'), d2o_only=D2O_ONLY_PERCENT,
    slope=KREZEL_BAL['slope'], intercept=KREZEL_BAL['intercept'], conversion=KREZEL_BAL['conversion'],
    pd_slope=GLASOE_LONG['slope'], pd_intercept=GLASOE_LONG['intercept'], pd_conversion=GLASOE_LONG['conversion'])


def _copy_out(connection, query: str, path: Path) -> None:
    """ Streams a query's rows to a CSV file (PostgreSQL's COPY: much faster than fetching rows). """

    with connection.cursor() as cur, open(path, 'wb') as out:
        with cur.copy('COPY (%s) TO STDOUT (FORMAT csv)' % query) as copy:
            for data in copy:
                out.write(data)


def _create_empty(con, tables: dict) -> None:
    import pyarrow as pa

    for name, table in tables.items():
        empty = pa.schema([pa.field(c, k) for c, k, _ in table['columns']]).empty_table()
        con.register('empty_arrow', empty)
        con.execute('CREATE TABLE %s AS SELECT * FROM empty_arrow' % name)
        con.unregister('empty_arrow')


def _create_ph_conversions(con) -> None:
    """ The published conversions, whether or not BMRB's database could be read. """

    columns = SHIFT_TABLES['ph_conversions']['columns']
    names = [c for c, _, _ in columns]
    con.execute('DROP TABLE IF EXISTS ph_conversions')
    con.execute('CREATE TABLE ph_conversions (%s)' % ', '.join(
        '%s %s' % (c, 'DOUBLE' if k == D else 'VARCHAR') for c, k, _ in columns))
    con.executemany('INSERT INTO ph_conversions VALUES (%s)' % ', '.join('?' * len(names)),
                    [[row[c] for c in names] for row in PH_CONVERSIONS])


def create_views(con) -> None:
    for name, view in VIEWS.items():
        con.execute('CREATE VIEW %s AS %s' % (name, view['sql']))


def load(con, connection, work: Path) -> dict:
    """ Copies the shifts, shift lists and sequences out of BMRB's database (a bmrb_db connection)
    into the release's DuckDB connection, through CSV files in `work` (removed afterwards).
    Returns timings and counts. """

    info = {}
    work.mkdir(parents=True, exist_ok=True)
    for table, query, create in (('bmrb_shifts', SHIFTS_SQL, CREATE_SHIFTS),
                                 ('bmrb_sequences', SEQUENCES_SQL, CREATE_SEQUENCES),
                                 ('bmrb_order_parameters', ORDER_PARAMETERS_SQL, CREATE_ORDER_PARAMETERS),
                                 ('bmrb_shift_lists', SHIFT_LISTS_SQL, CREATE_SHIFT_LISTS)):
        path = work / ('%s.csv' % table)
        try:
            started = time.time()
            _copy_out(connection, query, path)
            copied = time.time() - started
            con.execute(create, [str(path)])
            info[table] = {'rows': con.execute('SELECT count(*) FROM %s' % table).fetchone()[0],
                           'copy_seconds': round(copied, 1), 'load_seconds': round(time.time() - started - copied, 1),
                           'csv_bytes': path.stat().st_size}
            logger.info('%s: %d rows; copied out of PostgreSQL in %.0f s, loaded in %.0f s', table,
                        info[table]['rows'], copied, info[table]['load_seconds'])
        finally:
            if path.exists():
                os.unlink(path)
    return info


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    from reboxitory import bmrb_db

    try:
        source = bmrb_db.describe_source(context.settings)
    except RuntimeError as error:
        # No BMRB database to read: the tables exist, empty, and release.json says why
        logger.warning('No BMRB shifts in this release: %s', error)
        _create_empty(context.con, SHIFT_TABLES)
        _create_ph_conversions(context.con)
        create_views(context.con)
        context.info['bmrb_shifts'] = {'source': None, 'note': str(error)}
        return

    with bmrb_db.connect(context.settings) as connection:
        info = load(context.con, connection, context.building / 'bmrb-shifts.tmp')
    try:
        (context.building / 'bmrb-shifts.tmp').rmdir()
    except OSError:
        pass
    _create_ph_conversions(context.con)
    create_views(context.con)
    context.info['bmrb_shifts'] = {'source': source, **info}


TABLES = {**SHIFT_TABLES, **{name: {k: v for k, v in view.items() if k != 'sql'} for name, view in VIEWS.items()}}

STEP = ReleaseStep(name='bmrb_shifts', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
