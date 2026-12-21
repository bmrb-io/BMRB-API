""" Pairs of structures of the same protein: each NMR protein chain against the X-ray, EM (and other
non-NMR) chains of its sequence cluster, and against the other NMR entries of the cluster, superposed
on their aligned residues: how far an NMR ensemble is from the crystal structure, and from other
NMR structures of the same protein (other conditions, other labs). TODO.md: G.

Pairs come from entity_clusters (clusters.py, which runs first) at IDENTITY percent; residues are
paired through a global alignment of the two entities' full sequences (bmrb.align: BLOSUM62,
overhanging ends free), so label_seq_id pairs up even where numbering or tags differ; coordinates
come from the backbone table (ensembles.py): every model of an NMR entry, model 1 of any other.

Partners (the user's rules, 2026-12-10; lysozyme alone has over a thousand crystal structures): for
each NMR entity, the non-NMR partner entities are ranked within each method by resolution (best
first, none last), then PDB ID and entity ID, and only the best (MAX_PARTNERS) of each method is
kept, plus every partner whose entry shares a BMRB entry with the NMR entry (bmrb_links, exact or
author links). Every other NMR entry of the cluster is a partner too, each pair once (a before b by
PDB ID, entity ID). n_partners_method keeps the number before the cap, so counting NMR structures
with crystal counterparts doesn't depend on it.

Only entities whose sequences match are partners (sequences_match: identity of the aligned residues
and coverage of the shorter sequence), checked before ranking. RCSB's clusters can't be taken on
trust here: their clusters at 95 and 100 % hold different domains of one protein (2026-12-21: the
Fyn SH2 construct 2MRK_1 and the Fyn SH3 domain 1SHF_1 in one cluster at 100 %), and without the
check 18 % of the pairs had under 50 % identical aligned residues and a median core RMSD of 10 Å.

Chains: copies of an entity related by crystallographic symmetry are not in the deposited
coordinates, so the deposited copies decide (chains_to_compare): exactly two (a dimer without
crystallographic symmetry), both; otherwise the first by label_asym_id.

RMSD by the least-squares superposition of ensembles.superpose (Kabsch), of each model of a onto
each model of b (b's model 1 only, unless b is NMR). "Core" is the NMR chain's well-defined residues (ensemble_residues.in_core: S(φ) + S(ψ) ≥
1.8, as PDBStat defines them), because the disordered ends of an NMR ensemble would dominate a fit
on everything; for an NMR-NMR pair, the core is the residues in the core of both. Backbone is N, CA and C (as PDBStat's tables report "Backbone (N, Cα, C) RMSD").
"""

import logging

import numpy as np
import pyarrow as pa

from reboxitory.columns import B, F, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

IDENTITY = 95
# Non-NMR partners per method, besides those sharing a BMRB entry
MAX_PARTNERS = 1
# Copies of an entity in an entry: this many are all compared, any other number gives the first only
DIMER = 2
# Fewer aligned residues (or core residues) than this: no RMSD
MIN_RESIDUES = 3
# Partners: at least this fraction of the aligned residues identical (bmrb.SAME_PROTEIN_IDENTITY) ...
MIN_IDENTITY = 0.9
# ... and at least this fraction of the shorter sequence aligned (RCSB's own coverage rule)
MIN_COVERAGE = 0.8

_RMSD = ('Each model of a is superposed on each compared model of b separately; the unsuffixed value is model 1 on '
         'model 1, "_mean", "_min" and "_max" are over every pair of models.')

TABLES = {
    'structure_pairs': {
        'description': 'One row per pair of an NMR protein chain (a) and a chain (b) of another entry whose '
                       'entities are in the same RCSB sequence cluster at %d %% identity (entity_clusters), '
                       'superposed on their aligned residues, and whose sequences match (at least %d %% of the '
                       'aligned residues identical and %d %% of the shorter sequence aligned: RCSB clusters can hold '
                       'different domains of one protein). b is either a non-NMR entry (X-ray, EM, neutron, ...) '
                       'or another NMR entry (each NMR-NMR pair once: a before b by PDB ID). Residues are paired by '
                       'a global alignment of the two entities\' full sequences (BLOSUM62, end gaps free), using '
                       'every model of a (backbone table) and of b if NMR, else model 1 of b. Non-NMR partners: only '
                       'the best-resolution entity of each method (then PDB ID), plus every partner whose entry '
                       'shares a BMRB entry with the NMR entry; n_partners_method counts them all, so "how many NMR '
                       'entities have an X-ray counterpart" can be answered here whatever the cap. NMR partners: '
                       'all. Chains: if an entity has exactly two chains in an entry\'s deposited coordinates (a '
                       'dimer without crystallographic symmetry) both are compared, otherwise only the first (by '
                       'label_asym_id); copies made by crystallographic symmetry are not in the deposited '
                       'coordinates. Entries with both NMR and another method count as NMR. Empty when the release '
                       'has no sequence clusters. "Core" residues are those well defined in the NMR ensemble '
                       '(ensemble_residues.in_core), in a, or in both a and b for an NMR-NMR pair; single-model NMR '
                       'entries have none, so their core RMSDs are null. Backbone is N, CA and C.'
                       % (IDENTITY, round(MIN_IDENTITY * 100), round(MIN_COVERAGE * 100)),
        'order': 'pdb_id_a, label_asym_id_a, pdb_id_b, label_asym_id_b',
        'columns': [
            ('pdb_id_a', S, 'The NMR entry.'),
            ('label_asym_id_a', S, 'Its chain.'),
            ('auth_asym_id_a', S, 'Its author chain ID.'),
            ('entity_id_a', S, 'Its entity.'),
            ('method_a', S, 'entries.method of the NMR entry.'),
            ('n_models_a', I, 'Models of the NMR chain compared.'),
            ('pdb_id_b', S, 'The other entry.'),
            ('label_asym_id_b', S, 'Its chain.'),
            ('auth_asym_id_b', S, 'Its author chain ID.'),
            ('entity_id_b', S, 'Its entity.'),
            ('method_b', S, 'entries.method of the other entry, such as "X-RAY DIFFRACTION".'),
            ('resolution_b', F, 'Its resolution, Å.'),
            ('nmr_b', B, 'b is an NMR entry too (every model of it compared).'),
            ('n_models_b', I, 'Models of b compared: 1 unless b is NMR.'),
            ('identity_level', I, 'The entity_clusters identity level that paired them, percent.'),
            ('cluster_id', I, 'entity_clusters.cluster_id at that level.'),
            ('partner_rank', I, 'Rank of entity b among the NMR entity\'s non-NMR partners of the same method (1 = '
                                'best resolution). Above %d only for partners kept for a shared BMRB entry; null '
                                'for NMR partners.' % MAX_PARTNERS),
            ('n_partners_method', I, 'Partner entries of that method in the cluster, before the cap (for NMR: '
                                     'the other NMR entries).'),
            ('shared_bmrb_entries', LS, 'BMRB entries linked to both entries (bmrb_links); empty if none.'),
            ('n_aligned', I, 'Aligned residue pairs with a CA in every compared model of a and of b.'),
            ('n_identical', I, 'Of those, pairs of the same residue (one-letter code).'),
            ('n_core', I, 'Of those, residues in the core (of a; of both for an NMR-NMR pair).'),
        ] + [column for name, text in (
            ('ca', 'CA RMSD after superposition on the aligned CA, Å, model 1 on model 1. ' + _RMSD),
            ('ca_core', 'CA RMSD after superposition on the core CA only, over the core, Å. Null with fewer than '
                        '%d core residues.' % MIN_RESIDUES),
            ('bb', 'Backbone (N, CA, C) RMSD after superposition on those atoms, over the aligned residues that have '
                   'all three in both, Å.'),
            ('bb_core', 'Backbone RMSD over the core only (fitted on it), Å.'),
        ) for column in (('rmsd_%s' % name, F, text),
                         ('rmsd_%s_mean' % name, F, 'The same, mean over every pair of compared models.'),
                         ('rmsd_%s_min' % name, F, 'The same, smallest over every pair of compared models.'),
                         ('rmsd_%s_max' % name, F, 'The same, largest over every pair of compared models.'))],
    },
}

PARAMETERS = {'identity': IDENTITY, 'max_partners_per_method': MAX_PARTNERS, 'min_residues': MIN_RESIDUES,
              'partner_order': 'resolution (none last), pdb_id, entity_id, within each non-NMR method; plus every '
                               'partner sharing a BMRB entry; plus every other NMR entry (each pair once)',
              'chains': 'both of exactly two deposited copies, else the first by label_asym_id',
              'models': 'every model of a, and of b if NMR'}

def _schema() -> pa.Schema:
    return pa.schema([pa.field(name, kind) for name, kind, _ in TABLES['structure_pairs']['columns']])


def _create(con, rows: list) -> None:
    con.register('structure_pairs_arrow', pa.Table.from_pylist(rows, schema=_schema()))
    con.execute('CREATE TABLE structure_pairs AS SELECT * FROM structure_pairs_arrow ORDER BY %s'
                % TABLES['structure_pairs']['order'])
    con.unregister('structure_pairs_arrow')


def _has_rows(con, table: str) -> bool:
    exists = con.execute('SELECT count(*) FROM duckdb_tables() WHERE table_name = ?', [table]).fetchall()[0][0]
    return bool(exists) and con.execute('SELECT count(*) FROM (SELECT 1 FROM %s LIMIT 1)' % table).fetchall()[0][0] > 0


_MEMBERS_SQL = """
members AS (
  SELECT c.cluster_id, c.pdb_id, c.entity_id, e.method, e.resolution, e.method ILIKE '%NMR%' AS nmr
    FROM entity_clusters AS c JOIN entries AS e ON e.pdb_id = c.pdb_id
   WHERE c.identity = $identity AND e.status = 'ok' AND e.method IS NOT NULL
)"""

# Every pair of entities of a cluster that could be partners, with their sequences
CANDIDATES_SQL = "WITH " + _MEMBERS_SQL + """
SELECT DISTINCT a.pdb_id AS pdb_id_a, a.entity_id AS entity_id_a, b.pdb_id AS pdb_id_b, b.entity_id AS entity_id_b,
       ea.sequence AS sequence_a, eb.sequence AS sequence_b
  FROM members AS a JOIN members AS b ON b.cluster_id = a.cluster_id AND a.nmr AND b.pdb_id <> a.pdb_id
  JOIN entities AS ea ON ea.pdb_id = a.pdb_id AND ea.entity_id = a.entity_id
  JOIN entities AS eb ON eb.pdb_id = b.pdb_id AND eb.entity_id = b.entity_id
"""

# The partner entities of each NMR entity, among those whose sequences match (matched), ranked and capped
PARTNERS_SQL = "WITH " + _MEMBERS_SQL + """,
shared AS (
  SELECT a.pdb_id AS pdb_a, b.pdb_id AS pdb_b, list(DISTINCT a.entry_id ORDER BY a.entry_id) AS entries
    FROM bmrb_links AS a JOIN bmrb_links AS b ON b.entry_id = a.entry_id AND b.pdb_id <> a.pdb_id
   WHERE a.pdb_id IN (SELECT pdb_id FROM members WHERE nmr)
   GROUP BY ALL
),
pairs AS (
  SELECT a.cluster_id, a.pdb_id AS pdb_id_a, a.entity_id AS entity_id_a, a.method AS method_a,
         b.pdb_id AS pdb_id_b, b.entity_id AS entity_id_b, b.method AS method_b, b.resolution AS resolution_b,
         false AS nmr_b,
         row_number() OVER (PARTITION BY a.pdb_id, a.entity_id, b.method
                            ORDER BY b.resolution NULLS LAST, b.pdb_id, b.entity_id) AS partner_rank
    FROM members AS a JOIN members AS b ON b.cluster_id = a.cluster_id AND a.nmr AND NOT b.nmr
    JOIN matched AS m ON m.pdb_id_a = a.pdb_id AND m.entity_id_a = a.entity_id
                     AND m.pdb_id_b = b.pdb_id AND m.entity_id_b = b.entity_id
),
totals AS (
  SELECT pdb_id_a, entity_id_a, method_b, count(DISTINCT pdb_id_b) AS n_partners_method FROM pairs GROUP BY ALL
),
-- Every NMR partner of each NMR entity, in another entry
nmr_pairs AS (
  SELECT a.cluster_id, a.pdb_id AS pdb_id_a, a.entity_id AS entity_id_a, a.method AS method_a,
         b.pdb_id AS pdb_id_b, b.entity_id AS entity_id_b, b.method AS method_b, b.resolution AS resolution_b,
         true AS nmr_b, NULL::BIGINT AS partner_rank,
         count(DISTINCT b.pdb_id) OVER (PARTITION BY a.pdb_id, a.entity_id) AS n_partners_method
    FROM members AS a JOIN members AS b ON b.cluster_id = a.cluster_id AND a.nmr AND b.nmr AND b.pdb_id <> a.pdb_id
    JOIN matched AS m ON m.pdb_id_a = a.pdb_id AND m.entity_id_a = a.entity_id
                     AND m.pdb_id_b = b.pdb_id AND m.entity_id_b = b.entity_id
)
SELECT p.*, t.n_partners_method, coalesce(s.entries, []) AS shared_bmrb_entries
  FROM pairs AS p
  JOIN totals AS t USING (pdb_id_a, entity_id_a, method_b)
  LEFT JOIN shared AS s ON s.pdb_a = p.pdb_id_a AND s.pdb_b = p.pdb_id_b
 WHERE p.partner_rank <= $max_partners OR s.entries IS NOT NULL
UNION ALL BY NAME
SELECT p.*, coalesce(s.entries, []) AS shared_bmrb_entries
  FROM nmr_pairs AS p
  LEFT JOIN shared AS s ON s.pdb_a = p.pdb_id_a AND s.pdb_b = p.pdb_id_b
 WHERE (p.pdb_id_a, p.entity_id_a) < (p.pdb_id_b, p.entity_id_b)
 ORDER BY pdb_id_a, entity_id_a, nmr_b, method_b, partner_rank, pdb_id_b, entity_id_b
"""


def sequences_match(sequence_a, sequence_b) -> bool:
    """ Whether two entities are the same protein, for pairing: at least MIN_IDENTITY of the aligned
    residues identical, and at least MIN_COVERAGE of the shorter sequence aligned. """

    from reboxitory.bmrb import align  # bmrb imports schema, which imports the stages

    if not sequence_a or not sequence_b:
        return False
    alignment = align(sequence_a, sequence_b)
    return (alignment.n_aligned > 0 and alignment.n_identical >= MIN_IDENTITY * alignment.n_aligned
            and alignment.n_aligned >= MIN_COVERAGE * min(len(sequence_a), len(sequence_b)))


def _matched(con) -> tuple[pa.Table, int]:
    """ The candidate entity pairs whose sequences match, and the number of candidates. """

    candidates = con.execute(CANDIDATES_SQL, {'identity': IDENTITY}).fetchall()
    kept = [row[:4] for row in candidates if sequences_match(row[4], row[5])]
    names = ('pdb_id_a', 'entity_id_a', 'pdb_id_b', 'entity_id_b')
    return pa.table({name: [row[i] for row in kept] for i, name in enumerate(names)},
                    schema=pa.schema([(name, pa.string()) for name in names])), len(candidates)


def chains_to_compare(chains: list) -> list:
    """ The chains of one entity in one entry to compare, from all of them in label_asym_id order:
    both of exactly two (a dimer without crystallographic symmetry), else the first. """

    return list(chains) if len(chains) == DIMER else list(chains[:1])


def _chains(con, entities: set) -> dict:
    """ (pdb_id, entity_id) -> [(label_asym_id, auth_asym_id)] to compare. """

    con.register('pair_entities', pa.table({'pdb_id': [p for p, _ in entities], 'entity_id': [e for _, e in entities]}))
    rows = con.execute("""
SELECT c.pdb_id, c.entity_id, c.label_asym_id, c.auth_asym_id
  FROM chains AS c JOIN pair_entities AS p ON p.pdb_id = c.pdb_id AND p.entity_id = c.entity_id
 ORDER BY c.pdb_id, c.entity_id, c.label_asym_id""").fetchall()
    con.unregister('pair_entities')
    chains = {}
    for pdb_id, entity_id, label_asym_id, auth_asym_id in rows:
        chains.setdefault((pdb_id, entity_id), []).append((label_asym_id, auth_asym_id))
    return {key: chains_to_compare(found) for key, found in chains.items()}


class _Coords:
    """ One chain's backbone: xyz (models, residues, 3 atoms N/CA/C, 3), NaN where missing; the
    residues' label_seq_id in order, and `complete`: residues with a CA in every model. """

    def __init__(self, models: list, seqs: list, xyz: np.ndarray):
        self.models, self.xyz = models, xyz
        self.position = {seq: i for i, seq in enumerate(seqs)}
        self.complete = np.isfinite(xyz[:, :, 1, 0]).all(axis=0)


def _backbones(con, chains: list, all_models: bool) -> dict:
    """ (pdb_id, label_asym_id) -> _Coords; every model, or model 1 only. """

    if not chains:
        return {}
    con.register('pair_chains', pa.table({'pdb_id': [p for p, _ in chains], 'label_asym_id': [c for _, c in chains]}))
    relation = con.sql("""
SELECT b.pdb_id, b.label_asym_id, b.model, b.label_seq_id, n_x, n_y, n_z, ca_x, ca_y, ca_z, c_x, c_y, c_z
  FROM backbone AS b JOIN pair_chains AS p ON p.pdb_id = b.pdb_id AND p.label_asym_id = b.label_asym_id
 WHERE %s
 ORDER BY b.pdb_id, b.label_asym_id, b.model, b.label_seq_id""" % ('true' if all_models else 'b.model = 1'))
    # DuckDB 2 calls it to_arrow_table; earlier versions arrow
    table = (relation.to_arrow_table if hasattr(relation, 'to_arrow_table') else relation.arrow)()
    con.unregister('pair_chains')
    keys = list(zip(table.column('pdb_id').to_pylist(), table.column('label_asym_id').to_pylist()))
    models = table.column('model').to_numpy(zero_copy_only=False)
    seqs = table.column('label_seq_id').to_numpy(zero_copy_only=False)
    xyz = np.column_stack([table.column(name).to_numpy(zero_copy_only=False).astype(float)
                           for name in ('n_x', 'n_y', 'n_z', 'ca_x', 'ca_y', 'ca_z', 'c_x', 'c_y', 'c_z')]) \
        if table.num_rows else np.zeros((0, 9))
    result, start = {}, 0
    while start < len(keys):
        end = start
        while end < len(keys) and keys[end] == keys[start]:
            end += 1
        chain_models, model_index = np.unique(models[start:end], return_inverse=True)
        chain_seqs, seq_index = np.unique(seqs[start:end], return_inverse=True)
        array = np.full((len(chain_models), len(chain_seqs), 9), np.nan)
        array[model_index, seq_index] = xyz[start:end]
        result[keys[start]] = _Coords(chain_models.tolist(), chain_seqs.tolist(),
                                      array.reshape(len(chain_models), len(chain_seqs), 3, 3))
        start = end
    return result


def _core(con, chains: list) -> dict:
    """ (pdb_id, label_asym_id) -> {label_seq_id of the core residues}. """

    if not chains:
        return {}
    con.register('pair_chains', pa.table({'pdb_id': [p for p, _ in chains], 'label_asym_id': [c for _, c in chains]}))
    rows = con.execute("""
SELECT r.pdb_id, r.label_asym_id, r.label_seq_id
  FROM ensemble_residues AS r JOIN pair_chains AS p ON p.pdb_id = r.pdb_id AND p.label_asym_id = r.label_asym_id
 WHERE r.in_core""").fetchall()
    con.unregister('pair_chains')
    core = {}
    for pdb_id, asym, seq in rows:
        core.setdefault((pdb_id, asym), set()).add(seq)
    return core


def _rmsds(mobile: np.ndarray, target: np.ndarray):
    """ Per-model RMSDs after superposition, or None with too few points. mobile: (M, n, 3). """

    from reboxitory.stages.ensembles import superposed_rmsd

    if mobile.shape[1] < MIN_RESIDUES:
        return None
    return superposed_rmsd(mobile, target)


def _rmsd_matrix(mobile: np.ndarray, fixed: np.ndarray):
    """ RMSDs (models of a, models of b) after superposition, or None with too few points. mobile:
    (Ma, n, 3), fixed: (Mb, n, 3). """

    if mobile.shape[1] < MIN_RESIDUES:
        return None
    return np.stack([_rmsds(mobile, model) for model in fixed], axis=1)


def _summary(values) -> tuple:
    if values is None:
        return None, None, None, None
    return float(values[0, 0]), float(values.mean()), float(values.min()), float(values.max())


def compare(a: _Coords, b: _Coords, pairs: list, identical: set, core: set) -> dict:
    """ The measured columns for NMR chain a (every model) against chain b (every model it has: load
    model 1 only for a non-NMR b), over residue pairs [(label_seq_id in a, label_seq_id in b)];
    identical: the pairs of the same residue type; core: label_seq_id of a's core residues (an
    NMR-NMR caller passes those in both cores, in a's numbering). """

    kept, index_a, index_b = [], [], []
    for sa, sb in pairs:
        i, j = a.position.get(sa), b.position.get(sb)
        if i is not None and j is not None and a.complete[i] and b.complete[j]:
            kept.append((sa, sb))
            index_a.append(i)
            index_b.append(j)
    n_a, n_b = len(a.models), len(b.models)
    mobile = a.xyz[:, index_a]  # (Ma, n, 3, 3)
    fixed = b.xyz[:, index_b]  # (Mb, n, 3, 3)
    in_core = np.array([sa in core for sa, _ in kept], dtype=bool)
    # Backbone: residues with N, CA and C in every model of both
    full = np.isfinite(fixed).all(axis=(0, 2, 3)) & np.isfinite(mobile).all(axis=(0, 2, 3))

    ca = _rmsd_matrix(mobile[:, :, 1], fixed[:, :, 1])
    ca_core = _rmsd_matrix(mobile[:, in_core, 1], fixed[:, in_core, 1])
    bb = _rmsd_matrix(mobile[:, full].reshape(n_a, -1, 3), fixed[:, full].reshape(n_b, -1, 3))
    bb_core = _rmsd_matrix(mobile[:, full & in_core].reshape(n_a, -1, 3), fixed[:, full & in_core].reshape(n_b, -1, 3))
    row = {'n_models_a': n_a, 'n_models_b': n_b, 'n_aligned': len(kept), 'n_core': int(in_core.sum()),
           'n_identical': sum(1 for pair in kept if pair in identical)}
    for name, values in (('ca', ca), ('ca_core', ca_core), ('bb', bb), ('bb_core', bb_core)):
        (row['rmsd_%s' % name], row['rmsd_%s_mean' % name], row['rmsd_%s_min' % name],
         row['rmsd_%s_max' % name]) = _summary(values)
    return row


def run(context) -> None:
    """ context: stages.ReleaseContext. """

    from reboxitory.bmrb import align  # bmrb imports schema, which imports the stages

    con = context.con
    info = context.info.setdefault('structure_pairs', {})
    missing = [t for t in ('entity_clusters', 'backbone') if not _has_rows(con, t)]
    if missing:
        info['skipped'] = 'no rows in %s' % ', '.join(missing)
        logger.info('structure_pairs: skipped (%s)', info['skipped'])
        _create(con, [])
        return
    has_core = con.execute("SELECT count(*) FROM duckdb_tables() WHERE table_name = 'ensemble_residues'").fetchall()[0][0]

    matched, n_candidates = _matched(con)
    info.update(candidate_entity_pairs=n_candidates, matched_entity_pairs=matched.num_rows)
    con.register('matched', matched)
    cursor = con.execute(PARTNERS_SQL, {'identity': IDENTITY, 'max_partners': MAX_PARTNERS})
    names = [d[0] for d in cursor.description]
    partners = [dict(zip(names, row)) for row in cursor.fetchall()]
    con.unregister('matched')
    entities = {(p['pdb_id_a'], p['entity_id_a']) for p in partners} | {(p['pdb_id_b'], p['entity_id_b'])
                                                                         for p in partners}
    if not partners:
        info.update(nmr_entities=0, pairs=0)
        _create(con, [])
        return
    chains = _chains(con, entities)
    sequences = {}
    con.register('pair_entities', pa.table({'pdb_id': [p for p, _ in entities], 'entity_id': [e for _, e in entities]}))
    for pdb_id, entity_id, sequence in con.execute(
            'SELECT e.pdb_id, e.entity_id, e.sequence FROM entities AS e JOIN pair_entities AS p '
            'ON p.pdb_id = e.pdb_id AND p.entity_id = e.entity_id').fetchall():
        sequences[(pdb_id, entity_id)] = sequence
    con.unregister('pair_entities')

    nmr_chains = sorted({(p['pdb_id_a'], c) for p in partners for c, _ in chains.get((p['pdb_id_a'], p['entity_id_a']), [])}
                        | {(p['pdb_id_b'], c) for p in partners if p['nmr_b']
                           for c, _ in chains.get((p['pdb_id_b'], p['entity_id_b']), [])})
    other_chains = sorted({(p['pdb_id_b'], c) for p in partners if not p['nmr_b']
                           for c, _ in chains.get((p['pdb_id_b'], p['entity_id_b']), [])})
    coords = _backbones(con, nmr_chains, all_models=True)
    coords.update(_backbones(con, other_chains, all_models=False))
    core = _core(con, nmr_chains) if has_core else {}
    nmr_entity_pairs = 0

    rows = []
    for partner in partners:
        key_a, key_b = (partner['pdb_id_a'], partner['entity_id_a']), (partner['pdb_id_b'], partner['entity_id_b'])
        seq_a, seq_b = sequences.get(key_a), sequences.get(key_b)
        if not seq_a or not seq_b:
            continue
        alignment = align(seq_a, seq_b)
        pairs = [(qs + i + 1, ts + i + 1) for qs, ts, n in alignment.segments for i in range(n)]
        identical = {(sa, sb) for sa, sb in pairs if seq_a[sa - 1] == seq_b[sb - 1] and seq_a[sa - 1] != 'X'}
        nmr_entity_pairs += bool(partner['nmr_b'])
        for asym_a, auth_a in chains.get(key_a, []):
            a = coords.get((partner['pdb_id_a'], asym_a))
            if a is None:
                continue
            core_a = core.get((partner['pdb_id_a'], asym_a), set())
            for asym_b, auth_b in chains.get(key_b, []):
                b = coords.get((partner['pdb_id_b'], asym_b))
                if b is None:
                    continue
                core_pair = core_a
                if partner['nmr_b']:
                    core_b = core.get((partner['pdb_id_b'], asym_b), set())
                    core_pair = {sa for sa, sb in pairs if sa in core_a and sb in core_b}
                measured = compare(a, b, pairs, identical, core_pair)
                rows.append(dict(
                    pdb_id_a=partner['pdb_id_a'], label_asym_id_a=asym_a, auth_asym_id_a=auth_a,
                    entity_id_a=partner['entity_id_a'], method_a=partner['method_a'],
                    pdb_id_b=partner['pdb_id_b'], label_asym_id_b=asym_b, auth_asym_id_b=auth_b,
                    entity_id_b=partner['entity_id_b'], method_b=partner['method_b'],
                    resolution_b=partner['resolution_b'], nmr_b=partner['nmr_b'], identity_level=IDENTITY, cluster_id=partner['cluster_id'],
                    partner_rank=partner['partner_rank'], n_partners_method=partner['n_partners_method'],
                    shared_bmrb_entries=list(partner['shared_bmrb_entries']), **measured))
    _create(con, rows)
    info.update(nmr_entities=len({(p['pdb_id_a'], p['entity_id_a']) for p in partners}), pairs=len(rows),
                nmr_entity_pairs=nmr_entity_pairs)


STEP = ReleaseStep(name='structure_pairs', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
