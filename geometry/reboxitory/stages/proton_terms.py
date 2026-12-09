""" The structural terms of chemical shift for every proton: ring-current factors from every
aromatic ring (as ring_protons has them for aromatic protons, now for all), the electric field
along the X-H bond (Buckingham), and hydrogen-bond geometry. TODO.md: E.

These are geometric factors, not shifts: a shift is calibration constants times them, applied
at query time (see the ring_current_calibrations table). The electric field needs partial
charges per atom: take them from a published force field whose terms allow redistribution, and
record which.

Volume: every hydrogen of the PDB is about 10^9 rows. Decide what to store (model 1 for every
entry, all models for NMR entries; or only protons with a non-negligible term) and document it.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'proton_terms': {
        'description': 'One row per hydrogen of every protein residue: its ring-current factors, the electric field '
                       'along its bond, and its hydrogen-bond geometry.',
        'order': 'pdb_id, model, label_asym_id, label_seq_id, atom',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number.')] + RESIDUE_KEY[1:] + [
            ('atom', S, 'The hydrogen (PDB/IUPAC names).'),
            ('heavy_atom', S, 'The atom it is bonded to.'),
            # g_<ring>_<chain|assembly> as in ring_protons, the electric field, H-bond geometry: to design
        ],
    },
}

PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='proton_terms', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
