""" Side-chain dihedrals and rotamers: chi1-chi4 (and chi5 of Arg) of every residue, and its
rotamer by a published, citable definition. TODO.md: D.

Rotamer names: a simple, documented scheme (chi bins g+/t/g-, named as the Richardson
penultimate library names them, such as "mt", "tp") is enough to group residues; MolProbity's
exact rotalyze needs its contour data and licence, so don't use them unless that is settled.
Model 1; NMR ensembles may get every model if it stays cheap (say so in the description).

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'sidechains': {
        'description': 'One row per protein residue with a side chain dihedral (model 1): chi angles and rotamer.',
        'order': 'pdb_id, label_asym_id, label_seq_id',
        'columns': RESIDUE_KEY + [
            ('chi1', F, 'Degrees; null if not defined or atoms missing.'),
            ('chi2', F, 'Degrees.'),
            ('chi3', F, 'Degrees.'),
            ('chi4', F, 'Degrees.'),
            ('chi5', F, 'Degrees (Arg).'),
            ('rotamer', S, 'Rotamer name; null if any chi needed is missing.'),
        ],
    },
}

PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='sidechains', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
