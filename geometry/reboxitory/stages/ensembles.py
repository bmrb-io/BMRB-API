""" NMR ensembles: how much each residue varies across the models (after superposition), and the
order parameter S² of bond vectors (N-H, CA-HA, methyl symmetry axes) across the models; plus the
backbone coordinates that structure_pairs.py needs to compare entries. TODO.md: G.

Ensemble S² measures the spread of the deposited models, not dynamics: say so in the table
description, so it is not mistaken for a relaxation order parameter (BMRB has those).

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'ensemble_residues': {
        'description': 'One row per protein residue of an entry with more than one model: its spread across the '
                       'models after superposition.',
        'order': 'pdb_id, label_asym_id, label_seq_id',
        'columns': RESIDUE_KEY + [
            ('n_models', I, 'Models the residue is in.'),
            ('rmsf_ca', F, 'Root mean square fluctuation of CA about its mean position, Å.'),
        ],
    },
    'bond_order': {
        'description': 'One row per bond vector (N-H, CA-HA, methyl axis, ...) of an entry with more than one model: '
                       'its order parameter across the models. This is the spread of the deposited models, not '
                       'a measured order parameter.',
        'order': 'pdb_id, label_asym_id, label_seq_id, vector',
        'columns': RESIDUE_KEY + [
            ('vector', S, 'Such as "N-H", "CA-HA", "CB-CG1" (methyl axis).'),
            ('s2', F, "Order parameter S² of the vector's orientation across the superposed models."),
        ],
    },
    'backbone': {
        'description': 'One row per protein residue (model 1): backbone atom coordinates, for comparing structures '
                       'across entries.',
        'order': 'pdb_id, label_asym_id, label_seq_id',
        'columns': RESIDUE_KEY + [
            ('ca_x', F, 'CA x, Å.'), ('ca_y', F, 'CA y.'), ('ca_z', F, 'CA z.'),
        ],
    },
}

PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='ensembles', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
