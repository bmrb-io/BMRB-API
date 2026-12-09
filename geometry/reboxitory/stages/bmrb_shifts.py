""" BMRB's assigned chemical shifts and the conditions they were measured under, copied from BMRB's
database at release time, so that shifts and structure geometry can be joined in one SQL query
(through bmrb_residue_map). TODO.md: F.

Read with reboxitory.bmrb_db (the BMRB API's own database, with its configuration file). Every
shift list keeps its identity (entry, list ID): shifts from different lists are never mixed
unless a query chooses to.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, S
from reboxitory.stages import ReleaseStep

ENABLED = False

TABLES = {
    'bmrb_shifts': {
        'description': 'One row per assigned chemical shift of a protein entity in BMRB (Atom_chem_shift).',
        'order': 'entry_id, shift_list_id, entity_id, comp_index_id, atom_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('shift_list_id', S, 'Assigned_chem_shift_list_ID: the list, measured under one set of conditions.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number (bmrb_residue_map.comp_index_id).'),
            ('comp_id', S, 'Residue code.'),
            ('atom_id', S, 'Atom name (BMRB/IUPAC).'),
            ('atom_type', S, 'H, C, N, ...'),
            ('value', F, 'Shift, ppm.'),
            ('value_error', F, 'Its error, ppm.'),
            ('ambiguity_code', I, 'Ambiguity code (1 unique, 2 geminal, 3 aromatic ring sides, 4, 5, 6, 9).'),
        ],
    },
    'bmrb_shift_lists': {
        'description': 'One row per assigned chemical shift list in BMRB: the sample conditions it was measured '
                       'under.',
        'order': 'entry_id, shift_list_id',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('shift_list_id', S, 'Assigned_chem_shift_list_ID.'),
            ('temperature_k', F, 'Temperature, K.'),
            ('ph', F, 'pH.'),
            ('pressure', F, 'Pressure, as given.'),
            ('ionic_strength', F, 'Ionic strength, as given.'),
        ],
    },
}

PARAMETERS = {}


def run(context) -> None:
    """ context: stages.ReleaseContext. """
    raise NotImplementedError


STEP = ReleaseStep(name='bmrb_shifts', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
