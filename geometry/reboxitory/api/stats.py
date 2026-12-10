""" The canned statistics: N-H...pi contacts, and the solvent exposure of residues. Each builds one
parameterized SQL query over the release tables; group-by keys come from fixed lists, never from
the request text. """

from typing import Literal, Optional

from pydantic import BaseModel, Field

from reboxitory.api.db import Database
from reboxitory.bmrb import MATCH_TYPES, SET_NAME as BMRB_SET
from reboxitory.chemistry import RING_NAMES

RESIDUE_CODE = r'^[A-Za-z0-9]{1,5}$'
DSSP_CODES = Literal['H', 'G', 'I', 'P', 'E', 'B', 'T', 'S', '-']


class Scope(BaseModel):
    """ Which chains to count. """

    set_name: Optional[str] = Field('pisces', description='Count only chains in this set (chain_sets.set_name): '
                                                          '"pisces" (X-ray, non-redundant), "cluster95" or '
                                                          '"cluster30" (one chain per RCSB sequence cluster at 95 or '
                                                          '30 % identity; X-ray, EM and NMR), "bmrb" (chains of PDB '
                                                          'molecules linked to BMRB entities), or a set listed in '
                                                          '/v1/status. null: every processed chain, redundant ones '
                                                          'included.')
    max_resolution: Optional[float] = Field(None, gt=0, description='Only entries at this resolution (Å) or better.')
    methods: Optional[list[str]] = Field(None, min_length=1, max_length=5,
                                         description='Only entries whose method contains one of these, such as '
                                                     '"X-RAY" or "NMR" (case-insensitive).')
    pdb_ids: Optional[list[str]] = Field(None, min_length=1, max_length=5000,
                                         description='Only these entries.')
    bmrb_match_types: list[Literal[MATCH_TYPES]] = Field(
        ['exact'], min_length=1,
        description='For the "bmrb" set: only chains of PDB entities that a BMRB entity maps to through these kinds '
                    'of link: "exact" (the structure was deposited with the BMRB entry), "author" (named by its '
                    'depositors). Ignored for other sets.')


def _scope_sql(scope: Scope, alias: str, params: list) -> tuple[str, list[str]]:
    """ A join to chain_sets and conditions on entries (aliased e) for rows of a table aliased `alias`. """

    join, where = '', []
    if scope.set_name is not None:
        join = (' JOIN chain_sets AS s ON s.pdb_id = {a}.pdb_id AND s.auth_asym_id = {a}.auth_asym_id '
                'AND s.set_name = ?'.format(a=alias))
        params.append(scope.set_name)
        if scope.set_name == BMRB_SET:
            where.append('EXISTS (SELECT 1 FROM chains AS bc JOIN bmrb_entity_map AS bm ON bm.pdb_id = bc.pdb_id '
                         'AND bm.pdb_entity_id = bc.entity_id WHERE bc.pdb_id = {a}.pdb_id AND bc.auth_asym_id = '
                         '{a}.auth_asym_id AND list_has_any(bm.match_types, ?::VARCHAR[]))'.format(a=alias))
            params.append(list(scope.bmrb_match_types))
    if scope.max_resolution is not None:
        where.append('e.resolution <= ?')
        params.append(scope.max_resolution)
    if scope.methods:
        where.append('(%s)' % ' OR '.join(['e.method ILIKE ?'] * len(scope.methods)))
        params.extend('%%%s%%' % m for m in scope.methods)
    if scope.pdb_ids:
        where.append('%s.pdb_id IN (SELECT unnest(?::VARCHAR[]))' % alias)
        params.append([p.upper() for p in scope.pdb_ids])
    return join, where


def _in(column: str, values: Optional[list], params: list, upper: bool = True) -> list[str]:
    if not values:
        return []
    params.append([v.upper() if upper else v for v in values])
    return ['%s IN (SELECT unnest(?::VARCHAR[]))' % column]


def _scope_echo(scope: Scope) -> dict:
    return scope.model_dump(exclude_none=True)


# ------------------------------------------------------------------------------------------------------------
# N-H...pi
# ------------------------------------------------------------------------------------------------------------

class NhPiCriteria(BaseModel):
    max_h_centroid: float = Field(3.0, gt=0, le=6.0, description='Largest H to ring centroid distance, Å.')
    min_nhm_angle: float = Field(120.0, ge=0, le=180, description='Smallest N-H...centroid angle, degrees.')
    max_theta: float = Field(40.0, ge=0, le=90, description='Largest angle between centroid->H and the ring '
                                                            'normal, degrees (0 = H over the ring center).')
    max_offset: Optional[float] = Field(None, ge=0, description='Largest in-plane offset of H from the centroid, Å.')
    min_abs_seq_sep: int = Field(0, ge=0, description='Leave out pairs fewer than this many residues apart '
                                                      'in the same chain (interchain pairs are kept).')
    include_interchain: bool = Field(True, description='Count rings in other chains and symmetry copies.')


NH_PI_DONOR_GROUPS = {
    'donor_comp_id': ('h.donor_comp_id', 'p.comp_id'),
    'donor_kind': ('h.donor_kind', 'p.donor_kind'),
    'donor_atom': ('h.donor_atom', 'p.donor_atom'),
    'donor_dssp': ('h.donor_dssp', 'p.dssp'),
    'method': ('h.method', 'p.method'),
}
NH_PI_PAIR_GROUPS = {
    'ring_name': 'h.ring_name',
    'ring_comp_id': 'h.ring_comp_id',
    'ring_dssp': 'h.ring_dssp',
    'interchain': 'h.interchain',
    'seq_sep': ("CASE WHEN h.interchain THEN 'interchain' WHEN h.seq_sep > 5 THEN '>+5' "
                "WHEN h.seq_sep < -5 THEN '<-5' ELSE printf('%+d', h.seq_sep) END"),
}
NhPiGroup = Literal['donor_comp_id', 'donor_kind', 'donor_atom', 'donor_dssp', 'method',
                    'ring_name', 'ring_comp_id', 'ring_dssp', 'interchain', 'seq_sep']


class NhPiRequest(BaseModel):
    scope: Scope = Field(default_factory=Scope)
    criteria: NhPiCriteria = Field(default_factory=NhPiCriteria)
    donor_kinds: list[Literal['backbone', 'sidechain']] = Field(['backbone'], min_length=1)
    donor_residues: Optional[list[str]] = Field(None, min_length=1, max_length=30)
    donor_dssp: Optional[list[DSSP_CODES]] = Field(None, min_length=1)
    exclude_ambiguous: bool = Field(True, description='Leave out N-H whose hydrogen position is uncertain: His '
                                                      'ring N-H, Lys NH3+, and Asn/Gln amides (which may be '
                                                      'flipped). Backbone N-H are never ambiguous.')
    ring_names: list[Literal[RING_NAMES]] = Field(list(RING_NAMES), min_length=1)
    ring_dssp: Optional[list[DSSP_CODES]] = Field(None, min_length=1)
    group_by: list[NhPiGroup] = Field([], max_length=4)
    limit: int = Field(1000, ge=1, le=10000)


def nh_pi(db: Database, request: NhPiRequest) -> dict:
    # The N-H considered (the denominator), and the pairs among them that meet the criteria
    pool_params: list = []
    join, where = _scope_sql(request.scope, 'd', pool_params)
    where += ['d.donor_kind IN (SELECT unnest(?::VARCHAR[]))']
    pool_params.append(list(request.donor_kinds))
    where += _in('d.comp_id', request.donor_residues, pool_params)
    where += _in('d.dssp', request.donor_dssp, pool_params, upper=False)
    if request.exclude_ambiguous:
        where.append('d.ambiguity IS NULL')
    pool = ('SELECT d.pdb_id, d.donor_id, d.comp_id, d.donor_kind, d.donor_atom, d.dssp, e.method '
            'FROM donors AS d JOIN entries AS e ON e.pdb_id = d.pdb_id%s WHERE %s' % (join, ' AND '.join(where)))

    c = request.criteria
    hit_params: list = [c.max_h_centroid, c.min_nhm_angle, c.max_theta]
    conditions = ['c.d_hm <= ?', 'c.angle_nhm >= ?', 'c.theta <= ?']
    if c.max_offset is not None:
        conditions.append('c.offset <= ?')
        hit_params.append(c.max_offset)
    if not c.include_interchain:
        conditions.append('NOT c.interchain')
    if c.min_abs_seq_sep:
        conditions.append('(c.interchain OR abs(c.seq_sep) >= ?)')
        hit_params.append(c.min_abs_seq_sep)
    conditions += _in('c.ring_name', request.ring_names, hit_params)
    conditions += _in('c.ring_dssp', request.ring_dssp, hit_params, upper=False)
    ctes = ('WITH pool AS (%s), hits AS (SELECT c.*, p.method FROM contacts AS c JOIN pool AS p '
            'ON p.pdb_id = c.pdb_id AND p.donor_id = c.donor_id WHERE %s) ' % (pool, ' AND '.join(conditions)))
    params = pool_params + hit_params

    groups = list(dict.fromkeys(request.group_by))
    expressions = [NH_PI_DONOR_GROUPS[g][0] if g in NH_PI_DONOR_GROUPS else NH_PI_PAIR_GROUPS[g] for g in groups]
    select = ''.join('%s AS %s, ' % (e, g) for e, g in zip(expressions, groups))
    counts = "count(*) AS n_contacts, count(DISTINCT h.pdb_id || '|' || h.donor_id) AS n_donors"
    rows = db.records('%sSELECT %s%s FROM hits AS h%s ORDER BY n_contacts DESC%s LIMIT ?'
                      % (ctes, select, counts, ' GROUP BY ALL' if groups else '', ''.join(', %s' % g for g in groups)),
                      params + [request.limit], max_rows=request.limit)
    overall = db.records('%sSELECT %s FROM hits AS h' % (ctes, counts), params)[0]
    total = db.records('WITH pool AS (%s) SELECT count(*) AS n FROM pool' % pool, pool_params)[0]['n']

    # Denominators per group, when every group key describes the donor
    if groups and all(g in NH_PI_DONOR_GROUPS for g in groups):
        totals_sql = ('WITH pool AS (%s) SELECT %scount(*) AS n FROM pool AS p GROUP BY ALL' %
                      (pool, ''.join('%s AS %s, ' % (NH_PI_DONOR_GROUPS[g][1], g) for g in groups)))
        totals = {tuple(r[g] for g in groups): r['n'] for r in db.records(totals_sql, pool_params, max_rows=100000)}
        for row in rows:
            row['n_donors_total'] = totals.get(tuple(row[g] for g in groups))
            row['fraction_of_donors'] = row['n_donors'] / row['n_donors_total'] if row['n_donors_total'] else None
    return {
        'counting_unit': 'n_contacts: N-H/ring pairs meeting the criteria. n_donors: distinct N-H with at least one. '
                         'n_donors_total: N-H that were considered (only when grouping by donor properties).',
        'totals': {'donors_considered': total, 'donors_with_contact': overall['n_donors'],
                   'contacts': overall['n_contacts'],
                   'fraction_of_donors': overall['n_donors'] / total if total else None},
        'groups': rows,
        'request': request.model_dump(),
    }


# ------------------------------------------------------------------------------------------------------------
# Solvent exposure
# ------------------------------------------------------------------------------------------------------------

ExposureGroup = Literal['comp_id', 'dssp', 'method']


class ExposureRequest(BaseModel):
    scope: Scope = Field(default_factory=Scope)
    residues: list[str] = Field(['PHE', 'TYR', 'TRP', 'HIS'], min_length=1, max_length=30,
                                description='Residue types to count.')
    basis: Literal['assembly', 'chain'] = Field('assembly', description='Exposure in the biological assembly, or '
                                                                        'in the chain alone.')
    exposed_threshold: float = Field(0.25, ge=0, le=2, description='A residue is exposed (on the surface) when its '
                                                                   'relative solvent accessibility is at least this.')
    complete_only: bool = Field(True, description='Only residues with every heavy atom modeled.')
    dssp: Optional[list[DSSP_CODES]] = Field(None, min_length=1)
    group_by: list[ExposureGroup] = Field(['comp_id'], max_length=3)
    histogram: bool = Field(False, description='Add each group\'s distribution of relative accessibility, in bins '
                                               'of 0.1 (the last bin holds everything from 1.0 up).')


EXPOSURE_GROUPS = {'comp_id': 'r.comp_id', 'dssp': 'r.dssp', 'method': 'e.method'}


def exposure(db: Database, request: ExposureRequest) -> dict:
    params: list = []
    rsa = 'r.rsa_%s' % request.basis
    join, where = _scope_sql(request.scope, 'r', params)
    where += _in('r.comp_id', request.residues, params)
    where += _in('r.dssp', request.dssp, params, upper=False)
    where.append('%s IS NOT NULL' % rsa)
    if request.complete_only:
        where.append('r.complete')
    base = ('SELECT r.*, e.method, %s AS rsa FROM residues AS r JOIN entries AS e ON e.pdb_id = r.pdb_id%s WHERE %s'
            % (rsa, join, ' AND '.join(where)))
    groups = list(dict.fromkeys(request.group_by))
    select = ''.join('%s AS %s, ' % (EXPOSURE_GROUPS[g].replace('r.', 'b.').replace('e.', 'b.'), g) for g in groups)
    group_sql = ' GROUP BY ALL' if groups else ''
    bins = ', '.join('count(*) FILTER (WHERE least(floor(b.rsa * 10), 10) = %d)' % i for i in range(11))
    histogram = ', [%s] AS histogram' % bins if request.histogram else ''
    sql = ('WITH base AS (%s) SELECT %scount(*) AS n_residues, count(*) FILTER (WHERE b.rsa >= ?) AS n_exposed, '
           'avg(b.rsa) AS mean_rsa, median(b.rsa) AS median_rsa%s FROM base AS b%s ORDER BY %s'
           % (base, select, histogram, group_sql, ', '.join(groups) if groups else 'n_residues'))
    rows = db.records(sql, params + [request.exposed_threshold], max_rows=10000)
    for row in rows:
        row['fraction_exposed'] = row['n_exposed'] / row['n_residues'] if row['n_residues'] else None
    return {
        'counting_unit': 'one residue. Exposed: relative solvent accessibility (rsa_%s) >= %g.'
                         % (request.basis, request.exposed_threshold),
        'histogram_bins': ['%.1f-%.1f' % (i / 10, (i + 1) / 10) for i in range(10)] + ['>=1.0']
        if request.histogram else None,
        'groups': rows,
        'request': request.model_dump(),
    }
