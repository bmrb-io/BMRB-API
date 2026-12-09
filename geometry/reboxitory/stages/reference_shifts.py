""" What a shift would be without the structure's particulars, so that a query can ask how far a
shift is from expected: random-coil shifts with neighbour corrections (from a published table,
with its citation and licence checked), and the archive's own statistics by residue, atom and
secondary structure (from bmrb_shifts joined to residues.dssp through bmrb_residue_map). Also
views that pair geminal protons and the two sides of aromatic rings for comparing their shifts,
keeping the ambiguity codes. TODO.md: F.

Runs after bmrb_shifts (stages.RELEASE_STEP_MODULES order).

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, S
from reboxitory.stages import ReleaseStep

ENABLED = False

TABLES = {
    'random_coil_shifts': {
        'description': 'Random-coil chemical shifts by residue and atom, with neighbour corrections, from the '
                       'published table named in each row.',
        'order': 'source, comp_id, atom_id',
        'columns': [
            ('source', S, 'The table, as a short citation.'),
            ('comp_id', S, 'Residue.'),
            ('atom_id', S, 'Atom.'),
            ('value', F, 'Random-coil shift, ppm.'),
        ],
    },
    'shift_statistics': {
        'description': 'Shift statistics from this release\'s BMRB data, by residue, atom and DSSP secondary '
                       'structure of the mapped PDB residue.',
        'order': 'comp_id, atom_id, dssp',
        'columns': [
            ('comp_id', S, 'Residue.'),
            ('atom_id', S, 'Atom.'),
            ('dssp', S, 'DSSP code of the mapped residue (null: all).'),
            ('n', I, 'Shifts counted.'),
            ('mean', F, 'Mean, ppm.'),
            ('sd', F, 'Standard deviation, ppm.'),
        ],
    },
}

PARAMETERS = {}


def run(context) -> None:
    """ context: stages.ReleaseContext. """
    raise NotImplementedError


STEP = ReleaseStep(name='reference_shifts', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
