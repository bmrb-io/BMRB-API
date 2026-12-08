""" BMRB entries and the PDB structures linked to them: the links as BMRB lists them, and the
alignment of each linked BMRB protein entity to the PDB entry's protein entities, residue by residue.

The links come from the BMRB API (/mappings/bmrb/pdb/sequences, or a file saved from it), as JSON:

    {"links": [{"entry_id": "5387", "entity_id": null, "pdb_id": "1UBQ", "match_type": "exact",
                "pdb_chain": null}, ...],
     "entities": [{"entry_id": "5387", "entity_id": "1", "comp_ids": ["MET", "GLN", ...],
                   "comp_index_ids": [1, 2, ...]}, ...]}

match_type is "exact" (deposited together) or "author" (named by the depositors). BMRB's BLAST
links are not used (that search hasn't been rerun in years), and links of any other type are left
out. A link without an entity_id is to the whole entry, and covers every protein entity of it;
one with an entity_id covers that entity, and pdb_chain may name the PDB chain. "entities" has the
sequence of every protein entity of the linked entries, by Entity_comp_index.ID (the
Comp_index_ID that chemical shifts are given for).
"""

import functools
import json
import logging
import time
import urllib.parse
from dataclasses import dataclass, field
from typing import Optional

import gemmi
import pyarrow as pa
from Bio.Align import PairwiseAligner, substitution_matrices

from reboxitory.archive import normalize_pdb_id
from reboxitory.schema import arrow_schema

logger = logging.getLogger(__name__)

MATCH_TYPES = ('exact', 'author')
# A BMRB entity and a PDB entity correspond when their alignment has at least this many identical
#  residues, at least this fraction of the aligned pairs are identical, and the PDB entity is the
#  BMRB entity's best match in the PDB entry, or nearly identical to it (an entry can give the
#  same protein as several entities). Homologous partners in a complex, such as hemoglobin alpha
#  and beta, are not paired with each other.
MIN_IDENTICAL = 10
MIN_IDENTITY = 0.3
SAME_PROTEIN_IDENTITY = 0.9
SET_NAME = 'bmrb'


@dataclass
class BmrbEntity:
    entry_id: str
    entity_id: str
    comp_ids: list
    comp_index_ids: list


@dataclass
class BmrbLinks:
    source: str
    links: list = field(default_factory=list)  # rows of the bmrb_links table
    entities: dict = field(default_factory=dict)  # (entry_id, entity_id) -> BmrbEntity

    def pdb_ids(self) -> list[str]:
        return list(dict.fromkeys(link['pdb_id'] for link in self.links))


def _text(value) -> Optional[str]:
    return None if value is None or str(value).strip() == '' else str(value).strip()


API_KEY_HEADER = 'X-BMRB-API-Key'
LOOPBACK = ('localhost', '127.0.0.1', '::1')


def bmrb_request_headers(source: str, api_key: str) -> dict:
    """ The headers to request the links with: the BMRB API key, if there is one and the source is
    a URL. Over plain http the key could be read on the way, so it is sent that way only to this
    machine. """

    if not api_key or not source.startswith(('http://', 'https://')):
        return {}
    if not source.startswith('https://') and urllib.parse.urlsplit(source).hostname not in LOOPBACK:
        raise ValueError('REBOXITORY_BMRB_API_KEY is sent only over https (or to this machine); %s is http.'
                         % source)
    return {API_KEY_HEADER: api_key}


def parse_bmrb_links(text: str, source: str) -> BmrbLinks:
    """ The links and entity sequences of the JSON document described above. Links to PDB IDs that
    aren't four-character IDs, or of an unknown match type, are left out with a warning. """

    try:
        document = json.loads(text)
    except ValueError as error:
        raise ValueError('The BMRB links (%s) are not JSON: %s' % (source, error))
    if not isinstance(document, dict) or not isinstance(document.get('links'), list) \
            or not isinstance(document.get('entities'), list):
        raise ValueError('The BMRB links (%s) need "links" and "entities" lists.' % source)

    result, skipped, seen = BmrbLinks(source=source), 0, set()
    for link in document['links']:
        match_type = _text(link.get('match_type'))
        entry_id = _text(link.get('entry_id'))
        try:
            pdb_id = normalize_pdb_id(str(link.get('pdb_id') or ''))
        except ValueError:
            pdb_id = None
        if pdb_id is None or entry_id is None or match_type not in MATCH_TYPES:
            skipped += 1
            continue
        row = {'entry_id': entry_id, 'entity_id': _text(link.get('entity_id')), 'pdb_id': pdb_id,
               'match_type': match_type, 'pdb_chain': _text(link.get('pdb_chain'))}
        key = tuple(row.values())
        if key not in seen:
            seen.add(key)
            result.links.append(row)
    if skipped:
        logger.warning('%s: left out %d links (not a four-character PDB ID, or not an exact or author link)',
                       source, skipped)

    for entity in document['entities']:
        comp_ids = [str(c).upper() for c in entity.get('comp_ids') or []]
        comp_index_ids = [int(i) for i in entity.get('comp_index_ids') or range(1, len(comp_ids) + 1)]
        if len(comp_index_ids) != len(comp_ids):
            raise ValueError('BMRB entry %s entity %s: %d comp_ids but %d comp_index_ids.'
                             % (entity.get('entry_id'), entity.get('entity_id'), len(comp_ids), len(comp_index_ids)))
        key = (_text(entity.get('entry_id')), _text(entity.get('entity_id')))
        if None not in key and comp_ids:
            result.entities[key] = BmrbEntity(key[0], key[1], comp_ids, comp_index_ids)
    if not result.links:
        raise ValueError('No links found in the BMRB links (%s).' % source)
    return result


# ------------------------------------------------------------------------------------------------------------
# Alignment
# ------------------------------------------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def one_letter(comp_id: str) -> str:
    """ The one-letter code of an amino acid, non-standard ones as their parent; X if unknown. """

    info = gemmi.find_tabulated_residue(comp_id)
    code = info.one_letter_code.upper() if info is not None and info.found() else ''
    return code if len(code) == 1 and code.isalpha() else 'X'


BLOSUM62 = substitution_matrices.load('BLOSUM62')
# Global alignment in which overhanging ends (tags, missing domains) cost nothing
ALIGNER = PairwiseAligner(mode='global', substitution_matrix=BLOSUM62, open_gap_score=-10, extend_gap_score=-0.5)
ALIGNER.end_gap_score = 0
_SCORED = frozenset(BLOSUM62.alphabet) - {'*'}


@dataclass
class Alignment:
    n_aligned: int
    n_identical: int
    cigar: str
    segments: list  # (query start, target start, length), 0-based, for the aligned stretches


def _cigar(segments: list, query_length: int, target_length: int) -> str:
    """ M aligned, I in the query only, D in the target only. """

    parts, q, t = [], 0, 0
    for qs, ts, n in segments + [(query_length, target_length, 0)]:
        parts += [(qs - q, 'I'), (ts - t, 'D'), (n, 'M')]
        q, t = qs + n, ts + n
    return ''.join('%d%s' % (n, op) for n, op in parts if n)


@functools.lru_cache(maxsize=50_000)
def align(query: str, target: str) -> Alignment:
    """ Aligns two one-letter sequences (BLOSUM62, overhanging ends free). """

    clean = [''.join(c if c in _SCORED else 'X' for c in sequence) for sequence in (query, target)]
    result = ALIGNER.align(*clean)[0]
    segments = [(int(qs), int(ts), int(qe - qs)) for (qs, qe), (ts, _) in zip(*result.aligned)]
    identical = sum(1 for qs, ts, n in segments for i in range(n)
                    if query[qs + i] == target[ts + i] and query[qs + i] != 'X')
    return Alignment(sum(n for _, _, n in segments), identical, _cigar(segments, len(query), len(target)), segments)


def build_maps(bmrb: BmrbLinks, pdb_entities: list[dict]) -> tuple[pa.Table, pa.Table]:
    """ The bmrb_entity_map rows, and the aligned stretches the residue map is built from:
    (entry_id, entity_id, pdb_id, pdb_entity_id, bmrb_start, pdb_start, length), 0-based. """

    by_pdb: dict[str, list[dict]] = {}
    for entity in pdb_entities:
        by_pdb.setdefault(entity['pdb_id'], []).append(entity)
    by_entry: dict[str, list[str]] = {}
    for entry_id, entity_id in bmrb.entities:
        by_entry.setdefault(entry_id, []).append(entity_id)

    # Every (BMRB entity, PDB entity) pair some link covers, with the kinds of link that do
    pairs: dict[tuple, dict] = {}
    for link in bmrb.links:
        bmrb_entities = [link['entity_id']] if link['entity_id'] else by_entry.get(link['entry_id'], [])
        for entity_id in bmrb_entities:
            if (link['entry_id'], entity_id) not in bmrb.entities:
                continue
            for pdb_entity in by_pdb.get(link['pdb_id'], []):
                key = (link['entry_id'], entity_id, link['pdb_id'], pdb_entity['entity_id'])
                pair = pairs.setdefault(key, {'match_types': set(), 'sequence': pdb_entity['sequence']})
                pair['match_types'].add(link['match_type'])

    sequences = {key: ''.join(one_letter(c) for c in entity.comp_ids) for key, entity in bmrb.entities.items()}
    started = time.time()
    rows, segments = [], []
    for (entry_id, entity_id, pdb_id, pdb_entity_id), pair in pairs.items():
        query, target = sequences[(entry_id, entity_id)], pair['sequence']
        if not target:
            continue
        alignment = align(query, target)
        if alignment.n_identical < MIN_IDENTICAL or alignment.n_identical < MIN_IDENTITY * alignment.n_aligned:
            continue
        rows.append({'entry_id': entry_id, 'entity_id': entity_id, 'pdb_id': pdb_id, 'pdb_entity_id': pdb_entity_id,
                     'match_types': [m for m in MATCH_TYPES if m in pair['match_types']],
                     'bmrb_length': len(query), 'pdb_length': len(target),
                     'n_aligned': alignment.n_aligned, 'n_identical': alignment.n_identical,
                     'identity': alignment.n_identical / alignment.n_aligned,
                     'bmrb_coverage': alignment.n_aligned / len(query), 'pdb_coverage': alignment.n_aligned / len(target),
                     'best': False, 'alignment': alignment.cigar})
        segments.append([(entry_id, entity_id, pdb_id, pdb_entity_id) + s for s in alignment.segments])

    best: dict[tuple, dict] = {}
    for row in rows:
        key = (row['entry_id'], row['entity_id'], row['pdb_id'])
        if key not in best or (row['n_identical'], row['identity']) > (best[key]['n_identical'], best[key]['identity']):
            best[key] = row
    for row in best.values():
        row['best'] = True
    kept = {id(row) for row in rows if row['best'] or row['identity'] >= SAME_PROTEIN_IDENTITY}
    segments = [segment for row, row_segments in zip(rows, segments) if id(row) in kept for segment in row_segments]
    rows = [row for row in rows if id(row) in kept]
    logger.info('BMRB links: %d entity pairs aligned, %d kept, in %.0f s', len(pairs), len(rows),
                time.time() - started)

    names = ['entry_id', 'entity_id', 'pdb_id', 'pdb_entity_id', 'bmrb_start', 'pdb_start', 'length']
    columns = list(zip(*segments)) if segments else [[] for _ in names]
    segment_table = pa.table({name: pa.array(values, type=pa.string() if i < 4 else pa.int32())
                              for i, (name, values) in enumerate(zip(names, columns))})
    return pa.Table.from_pylist(rows, schema=arrow_schema('bmrb_entity_map')), segment_table


def bmrb_entities_table(bmrb: BmrbLinks) -> pa.Table:
    """ The BMRB entity sequences, for building the residue map in SQL. """

    entities = list(bmrb.entities.values())
    return pa.table({
        'entry_id': pa.array([e.entry_id for e in entities], pa.string()),
        'entity_id': pa.array([e.entity_id for e in entities], pa.string()),
        'comp_ids': pa.array([e.comp_ids for e in entities], pa.list_(pa.string())),
        'comp_index_ids': pa.array([e.comp_index_ids for e in entities], pa.list_(pa.int32())),
        'sequence': pa.array([''.join(one_letter(c) for c in e.comp_ids) for e in entities], pa.string()),
    })


# Expands the aligned stretches into residue pairs (list indexes and substr positions are 1-based)
RESIDUE_MAP_SQL = """
CREATE TABLE bmrb_residue_map AS
WITH positions AS (
  SELECT s.*, unnest(range(s.length)) AS k FROM bmrb_segments AS s
)
SELECT p.entry_id, p.entity_id,
       b.comp_index_ids[p.bmrb_start + p.k + 1]::INTEGER AS comp_index_id,
       b.comp_ids[p.bmrb_start + p.k + 1] AS bmrb_comp_id,
       p.pdb_id, p.pdb_entity_id,
       (p.pdb_start + p.k + 1)::INTEGER AS label_seq_id,
       e.comp_ids[p.pdb_start + p.k + 1] AS pdb_comp_id,
       substr(b.sequence, (p.bmrb_start + p.k + 1)::INTEGER, 1) = substr(e.sequence, (p.pdb_start + p.k + 1)::INTEGER, 1)
         AND substr(b.sequence, (p.bmrb_start + p.k + 1)::INTEGER, 1) <> 'X' AS identical
FROM positions AS p
JOIN bmrb_entities AS b ON b.entry_id = p.entry_id AND b.entity_id = p.entity_id
JOIN entities AS e ON e.pdb_id = p.pdb_id AND e.entity_id = p.pdb_entity_id
ORDER BY p.entry_id, p.entity_id, p.pdb_id, p.pdb_entity_id, comp_index_id
"""
