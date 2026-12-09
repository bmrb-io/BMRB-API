""" NMR restraints: the distance restraints (NOEs and others) deposited with NMR entries, from the
wwPDB archive's NMR data files (NMR-STAR), mapped onto the structure's residues, with the distance
in each model. TODO.md: H.

The restraint file is a second source file for the entry: its size and modification time must be
part of the entry's work cache key, or a new restraint file won't be picked up. Find where the
archive keeps these files and which entries have them before designing around them.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'distance_restraints': {
        'description': 'One row per atom pair of every distance restraint deposited with an NMR entry.',
        'order': 'pdb_id, list_id, restraint_id, member_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('list_id', S, 'The restraint list.'),
            ('restraint_id', I, 'The restraint, within its list.'),
            ('member_id', I, 'The atom pair, within the restraint (ambiguous restraints have several).'),
            ('p1_label_asym_id', S, 'First atom: label_asym_id.'), ('p1_label_seq_id', I, 'First atom: label_seq_id.'),
            ('p1_comp_id', S, 'First atom: residue.'), ('p1_atom', S, 'First atom: name, as deposited.'),
            ('p2_label_asym_id', S, 'Second atom: label_asym_id.'), ('p2_label_seq_id', I, 'Second atom: label_seq_id.'),
            ('p2_comp_id', S, 'Second atom: residue.'), ('p2_atom', S, 'Second atom: name, as deposited.'),
            ('lower', F, 'Lower bound, Å.'), ('upper', F, 'Upper bound, Å.'),
        ],
    },
}

PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='restraints', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
