""" Sequence clusters of PDB protein entities, and the non-redundant sets made from them. TODO.md: A.

"How many proteins" needs a counting unit coarser than the entry: the RCSB's sequence clusters
(MMseqs2, at several identity levels, published weekly) group entities by sequence. A set of one
representative chain per cluster at 95 % identity, chosen by a documented rule, is a
non-redundant set that, unlike PISCES (X-ray, 2.0 Å or better), includes NMR and EM structures.

Downloads go where PISCES lists do (Settings.pisces_dir is "the only place the ingest writes
anything it downloads"), reused when the download fails, as PISCES lists are.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import I, S
from reboxitory.stages import ReleaseStep

ENABLED = False

TABLES = {
    'entity_clusters': {
        'description': 'Which sequence cluster each PDB protein entity is in, at each identity level (RCSB '
                       'sequence clusters).',
        'order': 'identity, cluster_id, rank',
        'columns': [
            ('identity', I, 'Sequence identity level of the clustering, percent: 100, 95, 90, 70, 50, 30.'),
            ('cluster_id', I, 'Cluster number at that level.'),
            ('rank', I, 'Position of the entity in the cluster as listed.'),
            ('pdb_id', S, 'PDB ID.'),
            ('entity_id', S, 'PDB entity ID (entities.entity_id).'),
        ],
    },
}

PARAMETERS = {}


def run(context) -> None:
    """ context: stages.ReleaseContext. Creates entity_clusters, and adds the representative sets to
    chain_sets. """
    raise NotImplementedError


STEP = ReleaseStep(name='clusters', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
