""" Pairs of structures of the same protein solved by different methods (NMR and X-ray, first of
all), superposed on their aligned residues: how far an NMR ensemble is from the crystal
structure. TODO.md: G.

Pairs come from entity_clusters (clusters.py, which runs first) at 95 or 100 % identity; residues
are aligned by sequence; coordinates come from the backbone table (ensembles.py). Bound the
work: the full PDB has hundreds of thousands of X-ray structures of some proteins (lysozyme), so
choose (and document) which partners each NMR entry gets.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, S
from reboxitory.stages import ReleaseStep

ENABLED = False

TABLES = {
    'structure_pairs': {
        'description': 'One row per pair of protein chains of the same sequence cluster in different entries: the '
                       'backbone RMSD after superposition on their aligned residues.',
        'order': 'pdb_id_a, label_asym_id_a, pdb_id_b, label_asym_id_b',
        'columns': [
            ('pdb_id_a', S, 'First structure (the NMR one, for NMR/X-ray pairs).'),
            ('label_asym_id_a', S, 'Its chain.'),
            ('pdb_id_b', S, 'Second structure.'),
            ('label_asym_id_b', S, 'Its chain.'),
            ('identity_level', I, 'The entity_clusters identity level that paired them.'),
            ('n_aligned', I, 'Residues aligned and superposed.'),
            ('rmsd_ca', F, 'CA RMSD after superposition, Å.'),
        ],
    },
}

PARAMETERS = {}


def run(context) -> None:
    """ context: stages.ReleaseContext. """
    raise NotImplementedError


STEP = ReleaseStep(name='structure_pairs', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
