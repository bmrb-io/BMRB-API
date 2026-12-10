""" Sequence clusters of PDB protein entities, and the non-redundant sets made from them. TODO.md: A.

"How many proteins" needs a counting unit coarser than the entry: the RCSB's sequence clusters
group polymer entities by sequence identity, at 100, 95, 90, 70, 50, 40 and 30 %, recomputed
every week. The RCSB's documentation (checked 2026-12-09):

  https://www.rcsb.org/docs/grouping-structures/sequence-based-clustering
    "Sequence clusters are calculated with DIAMOND software (Buchfink, 2023)." Proteins only
    (DNA and RNA filtered out), no peptides under 10 residues; identity is DIAMOND's "approx-id",
    and the member-coverage threshold 80 % (of the member's sequence, against the cluster's
    representative). The clustering covers computed structure models (AlphaFold, ModelArchive) too.
    (Earlier the RCSB used MMseqs2.)
  https://www.rcsb.org/docs/programmatic-access/file-download-services, "Sequence clusters data":
    "plain text with one cluster per line, sorted from largest cluster to smallest", members as
    polymer entity identifiers (<PDB ID>_<entity ID>), at
    https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-<identity>.txt

The files list members in alphabetical order (no member is marked as representative), and number
nothing: a cluster's number here is its line, which changes from week to week. Computed models
(AF_..., MA_...) are left out.

One representative chain per cluster at 95 % (and at 30 %) identity, chosen by the rule in
REPRESENTATIVE_RULE, makes the sets "cluster95" and "cluster30": non-redundant sets that, unlike
PISCES (X-ray, 2.0 Å or better), include NMR and EM structures.

The files are downloaded into Settings.pisces_dir/rcsb-clusters (the only place the ingest writes
anything it downloads), gzipped, named by the date the RCSB last changed them; a copy already
there is reused, and the newest local copy is used when the download fails, as PISCES lists are.
"""

import datetime
import email.utils
import gzip
import http.client
import logging
import os
import re
import tempfile
import urllib.request
from pathlib import Path
from typing import Optional

import pyarrow as pa

from reboxitory.columns import I, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

URL = 'https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-%d.txt'
IDENTITIES = (100, 95, 90, 70, 50, 40, 30)
# Set name -> identity level
SETS = {'cluster95': 95, 'cluster30': 30}
DOWNLOAD_SUBDIR = 'rcsb-clusters'
# Downloads kept per identity level, the newest
KEEP_DOWNLOADS = 3

# The order in which chains compete to represent a cluster: the first wins
METHOD_RANKS = (('X-RAY', 1), ('ELECTRON MICROSCOPY', 2), ('NMR', 3))
REPRESENTATIVE_RULE = ('one chain per cluster, among the protein chains of the release whose entity is in the '
                       'cluster: by method (X-ray first, then EM, then NMR, then any other: an entry with several '
                       'methods counts as the first of these it has), then by resolution (best first; none last), '
                       'then by modeled residues (most first), then by PDB ID and label_asym_id (alphabetical)')

TABLES = {
    'entity_clusters': {
        'description': 'Which RCSB sequence cluster each protein entity of the release is in, at each identity '
                       'level: one row per entity and level. The RCSB clusters every PDB protein sequence of 10 '
                       'residues or more weekly with DIAMOND (identity: its "approx-id"; each member\'s sequence at '
                       'least 80 % covered by the alignment with the cluster\'s representative). Entities without a '
                       'row are not clustered: peptides under 10 residues, and entries released after the cluster '
                       'file (see /v1/status, release_steps.clusters, for the files and their dates). To count '
                       'proteins rather than entries, count distinct cluster_id at one identity level. cluster_id '
                       'is the cluster\'s line in the RCSB file (1 = the largest cluster), so it changes from week '
                       'to week: compare clusters within one release only. The sets "cluster95" and "cluster30" in '
                       'chain_sets take one representative chain per cluster at 95 and 30 percent: '
                       + REPRESENTATIVE_RULE + '.',
        'order': 'identity, cluster_id, pdb_id, entity_id',
        'columns': [
            ('identity', I, 'Sequence identity level of the clustering, percent: 100, 95, 90, 70, 50, 40 or 30.'),
            ('cluster_id', I, 'The cluster, at that level: its line in the RCSB file (1 = the largest). Valid within '
                              'this release only.'),
            ('pdb_id', S, 'PDB ID.'),
            ('entity_id', S, 'PDB entity ID (entities.entity_id, chains.entity_id).'),
            ('cluster_size', I, 'PDB protein entities in the cluster as the RCSB lists it, in this release or not '
                                '(computed models left out).'),
        ],
    },
}

PARAMETERS = {'url': URL, 'identities': list(IDENTITIES), 'sets': SETS,
              'method_order': [method for method, _ in METHOD_RANKS], 'representative_rule': REPRESENTATIVE_RULE}

_MEMBER = re.compile(r'([0-9][A-Z0-9]{3})_([0-9A-Z]+)')


def _open(url: str):
    """ The response, headers read and body not yet: so a copy already there costs one request. """

    request = urllib.request.Request(url, headers={'User-Agent': 'reboxitory'})
    return urllib.request.urlopen(request, timeout=600)


def _local_name(identity: int, date: str) -> str:
    return 'clusters-by-entity-%d_%s.txt.gz' % (identity, date)


def _local_copies(directory: Path, identity: int) -> list[Path]:
    """ The downloads of this level, newest first. """

    pattern = re.compile(r'clusters-by-entity-%d_(\d{4}-\d{2}-\d{2})\.txt\.gz' % identity)
    found = [p for p in directory.glob('clusters-by-entity-%d_*.txt.gz' % identity) if pattern.fullmatch(p.name)] \
        if directory.is_dir() else []
    return sorted(found, key=lambda p: p.name, reverse=True)


def _date_of(response) -> str:
    """ When the RCSB last changed the file (YYYY-MM-DD, UTC), or today if it doesn't say. """

    modified = response.headers.get('Last-Modified')
    try:
        stamp = email.utils.parsedate_to_datetime(modified)
    except (TypeError, ValueError):
        stamp = datetime.datetime.now(datetime.timezone.utc)
    return stamp.strftime('%Y-%m-%d')


def fetch_clusters(identity: int, directory: Path) -> tuple[Path, bool]:
    """ The local copy of this level's cluster file, and whether it was downloaded now. Downloads it
    (gzipped, atomically) unless a copy of the same date is already in `directory`; if the download
    fails, the newest local copy is used, and if there is none, raises RuntimeError. """

    url = URL % identity
    try:
        with _open(url) as response:
            target = directory / _local_name(identity, _date_of(response))
            if target.exists():
                logger.info('Sequence clusters %s are already in %s', target.name, directory)
                return target, False
            logger.info('Downloading %s to %s', url, target)
            directory.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=directory, prefix='.download-', delete=False) as handle:
                try:
                    with gzip.GzipFile(fileobj=handle, mode='wb', mtime=0) as packed:
                        while chunk := response.read(1 << 20):
                            packed.write(chunk)
                except BaseException:
                    os.unlink(handle.name)
                    raise
        os.chmod(handle.name, 0o644)
        os.replace(handle.name, target)
        return target, True
    except (OSError, http.client.HTTPException) as error:
        local = _local_copies(directory, identity)
        if not local:
            raise RuntimeError('Could not download %s (%s), and %s holds no copy' % (url, error, directory))
        logger.warning('Could not download %s (%s); using %s', url, error, local[0])
        return local[0], False


def prune_downloads(directory: Path, keep: int = KEEP_DOWNLOADS) -> None:
    for identity in IDENTITIES:
        for old in _local_copies(directory, identity)[keep:]:
            logger.info('Removing old sequence clusters %s', old.name)
            old.unlink()


def parse_clusters(lines, identity: int) -> pa.Table:
    """ The PDB entities of a cluster file: one row per member, cluster_id being the line number.
    Computed models (AF_..., MA_...) and anything else not "<PDB ID>_<entity>" are left out. """

    clusters, pdb_ids, entity_ids, sizes = [], [], [], []
    for number, line in enumerate(lines, start=1):
        members = [m for m in (_MEMBER.fullmatch(token.upper()) for token in line.split()) if m]
        for match in members:
            clusters.append(number)
            pdb_ids.append(match.group(1))
            entity_ids.append(match.group(2))
            sizes.append(len(members))
    return pa.table({'identity': pa.array([identity] * len(clusters), I), 'cluster_id': pa.array(clusters, I),
                     'pdb_id': pa.array(pdb_ids, S), 'entity_id': pa.array(entity_ids, S),
                     'cluster_size': pa.array(sizes, I)})


def _create_empty(con) -> None:
    columns = ', '.join('%s %s' % (name, 'INTEGER' if kind == I else 'VARCHAR')
                        for name, kind, _ in TABLES['entity_clusters']['columns'])
    con.execute('CREATE TABLE entity_clusters (%s)' % columns)


_METHOD_RANK_SQL = 'CASE %s ELSE %d END' % (' '.join("WHEN e.method ILIKE '%%%s%%' THEN %d" % (method, rank)
                                                     for method, rank in METHOD_RANKS), len(METHOD_RANKS) + 1)

REPRESENTATIVES_SQL = """
INSERT INTO chain_sets (set_name, pdb_id, auth_asym_id, source, length, method, resolution)
SELECT ?, pdb_id, auth_asym_id, ?, n_residues, method, resolution
  FROM (SELECT c.pdb_id, c.auth_asym_id, c.n_residues, e.method, e.resolution,
               row_number() OVER (PARTITION BY k.cluster_id
                                  ORDER BY %s, e.resolution ASC NULLS LAST, c.n_residues DESC NULLS LAST,
                                           c.pdb_id, c.label_asym_id) AS place
          FROM entity_clusters AS k
          JOIN chains AS c ON c.pdb_id = k.pdb_id AND c.entity_id = k.entity_id
          JOIN entries AS e ON e.pdb_id = k.pdb_id
         WHERE k.identity = ?)
 WHERE place = 1""" % _METHOD_RANK_SQL


def run(context) -> None:
    """ context: stages.ReleaseContext. Creates entity_clusters, and adds the representative sets to
    chain_sets. A level whose file can't be had (no download, no local copy) is left out, and
    recorded in release.json, rather than failing the release. """

    con, directory = context.con, Path(context.settings.pisces_dir) / DOWNLOAD_SUBDIR
    info = context.info.setdefault('clusters', {'files': {}, 'errors': {}, 'sets': {}})
    _create_empty(con)
    for identity in IDENTITIES:
        try:
            path, downloaded = fetch_clusters(identity, directory)
        except RuntimeError as error:
            logger.warning('Sequence clusters at %d %%: %s', identity, error)
            info['errors'][str(identity)] = str(error)
            continue
        with gzip.open(path, 'rt') as lines:
            table = parse_clusters(lines, identity)
        con.register('clusters_arrow', table)
        # Only the release's protein entities
        con.execute('INSERT INTO entity_clusters SELECT k.* FROM clusters_arrow AS k '
                    'JOIN entities AS e ON e.pdb_id = k.pdb_id AND e.entity_id = k.entity_id')
        con.unregister('clusters_arrow')
        info['files'][str(identity)] = {'file': path.name, 'url': URL % identity, 'downloaded': downloaded,
                                        'date': path.name.rsplit('_', 1)[-1][:-len('.txt.gz')],
                                        'pdb_entities_listed': table.num_rows}
    prune_downloads(directory)

    # Stored in order, as the table definition says
    con.execute('CREATE TABLE entity_clusters_sorted AS SELECT * FROM entity_clusters ORDER BY %s'
                % TABLES['entity_clusters']['order'])
    con.execute('DROP TABLE entity_clusters')
    con.execute('ALTER TABLE entity_clusters_sorted RENAME TO entity_clusters')

    for set_name, identity in SETS.items():
        source = info['files'].get(str(identity), {}).get('file')
        if source is None:
            continue
        con.execute(REPRESENTATIVES_SQL, [set_name, source, identity])
        info['sets'][set_name] = {'identity': identity, 'rule': REPRESENTATIVE_RULE, 'chains': con.execute(
            'SELECT count(*) FROM chain_sets WHERE set_name = ?', [set_name]).fetchone()[0]}


STEP = ReleaseStep(name='clusters', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
