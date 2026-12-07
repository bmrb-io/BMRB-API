""" The HTTP API. Interactive documentation is served at /docs. """

import re
from typing import Optional

from fastapi import FastAPI, HTTPException, Query, Request
from fastapi.exceptions import RequestValidationError
from fastapi.responses import JSONResponse
from pydantic import BaseModel, Field
from starlette.exceptions import HTTPException as StarletteHTTPException

from reboxitory import PIPELINE_VERSION, __version__
from reboxitory.api.db import Busy, Database, NoRelease, QueryError, check_select
from reboxitory.api.stats import ExposureRequest, NhPiRequest, exposure, nh_pi
from reboxitory.config import Settings
from reboxitory.schema import describe

DESCRIPTION = """\
Geometric surveys of the PDB. Structures are processed once into tables (residues with secondary
structure and solvent exposure, aromatic rings, N-H donors with built hydrogens, and donor-ring
contacts with every distance and angle measured), so questions become queries over those tables.

Start with `GET /v1/status` (what the current release holds) and `GET /v1/tables` (every column,
explained). The `/v1/stats/...` endpoints answer common questions with tunable criteria;
`POST /v1/sql` runs any read-only SELECT over the tables.
"""

settings = Settings()
database = Database(settings)
app = FastAPI(title='Reboxitory', version=__version__, description=DESCRIPTION)

ENTRY_TABLES = ('residues', 'rings', 'donors', 'contacts')


@app.exception_handler(StarletteHTTPException)
async def _http_error(request: Request, error: StarletteHTTPException):
    return JSONResponse({'error': str(error.detail)}, status_code=error.status_code)


@app.exception_handler(RequestValidationError)
async def _invalid_request(request: Request, error: RequestValidationError):
    """ One readable line per problem, such as "body.criteria.max_theta: Input should be less than or equal to 90". """

    problems = ['%s: %s' % ('.'.join(str(part) for part in problem['loc']), problem['msg']) for problem in error.errors()]
    return JSONResponse({'error': 'Invalid request. ' + '; '.join(problems)}, status_code=422)


@app.exception_handler(NoRelease)
async def _no_release(request: Request, error: NoRelease):
    return JSONResponse({'error': str(error)}, status_code=503)


@app.exception_handler(Busy)
async def _busy(request: Request, error: Busy):
    return JSONResponse({'error': str(error)}, status_code=503, headers={'Retry-After': '5'})


@app.exception_handler(QueryError)
async def _query_error(request: Request, error: QueryError):
    return JSONResponse({'error': str(error)}, status_code=400)


def _release_block() -> dict:
    """ Identifies the data an answer came from, for every response. """

    info = database.release().info
    return {'release_id': info['release_id'], 'built_at': info['built_at'],
            'pipeline_version': info['pipeline_version'],
            'sets': {name: s['source'] for name, s in info.get('sets', {}).items()}}


@app.get('/health', include_in_schema=False)
def health():
    try:
        return {'status': 'ok', 'release_id': database.release().release_id}
    except NoRelease:
        return JSONResponse({'status': 'no release'}, status_code=503)


@app.get('/v1/status', summary='The current release: what it holds and how it was built')
def status():
    info = database.release().info
    return {'service': 'reboxitory', 'version': __version__, 'pipeline_version': PIPELINE_VERSION, 'release': info}


@app.get('/v1/tables', summary='Every table and column, with what they mean')
def tables():
    counts = database.release().info.get('counts', {})
    described = describe()
    for name, table in described.items():
        table['rows'] = counts.get(name)
    return {'tables': described, 'release': _release_block(),
            'notes': ['Rows describe model 1 of each entry, first alternate conformation, ligands and water left out.',
                      'Join residues, rings, donors and contacts to chain_sets on (pdb_id, auth_asym_id) to restrict '
                      'to a non-redundant set such as "pisces".',
                      'contacts.donor_id and contacts.ring_id match donors.donor_id and rings.ring_id within an entry.']}


class SqlRequest(BaseModel):
    sql: str = Field(..., min_length=1, max_length=20000, description='One SELECT statement (WITH ... SELECT '
                                                                      'is fine). Tables: see /v1/tables.')
    max_rows: Optional[int] = Field(None, ge=1, description='At most this many rows (capped by the server).')


@app.post('/v1/sql', summary='Run a read-only SELECT over the tables')
def sql(request: SqlRequest):
    release = database.release()
    check_select(release.connection, request.sql)
    max_rows = min(request.max_rows or settings.max_rows, settings.max_rows)
    result = database.query(request.sql, max_rows=max_rows)
    return {'columns': result.columns, 'rows': result.rows, 'row_count': len(result.rows),
            'truncated': result.truncated, 'elapsed_ms': result.elapsed_ms, 'release': _release_block()}


@app.post('/v1/stats/nh-pi', summary='Count N-H...pi (aromatic ring) hydrogen bonds')
def stats_nh_pi(request: NhPiRequest):
    """ How many N-H donate a hydrogen bond to an aromatic ring face, under criteria you can tune
    (defaults: H to ring centroid <= 3.0 Å, N-H...centroid angle >= 120°, and H within 40° of the
    ring normal). Counts are over the chains of a set (default: the PISCES non-redundant list);
    rings may be in any chain of the biological assembly. Group by donor or ring properties. """

    return dict(nh_pi(database, request), release=_release_block())


@app.post('/v1/stats/exposure', summary='Solvent exposure of residue types (such as aromatics on the surface)')
def stats_exposure(request: ExposureRequest):
    """ How many residues of the given types are exposed (relative solvent accessibility at or above
    a threshold, default 0.25) in the biological assembly or the chain alone, with mean and median
    accessibility, and optionally a histogram. """

    return dict(exposure(database, request), release=_release_block())


@app.get('/v1/entries/{pdb_id}', summary='Everything computed for one PDB entry')
def entry(pdb_id: str,
          include: list[str] = Query(list(ENTRY_TABLES), description='Tables to include: residues, rings, donors, '
                                                                     'contacts.'),
          max_h_centroid: float = Query(6.0, gt=0, le=6.0, description='Only contacts with H this close to the ring '
                                                                       'centroid, Å.'),
          chain: Optional[str] = Query(None, description='Only this author chain ID.')):
    pdb_id = pdb_id.strip().upper()
    if not re.fullmatch(r'[0-9][A-Z0-9]{3}', pdb_id):
        raise HTTPException(400, 'Not a PDB ID: %s' % pdb_id)
    unknown = set(include) - set(ENTRY_TABLES)
    if unknown:
        raise HTTPException(400, 'Unknown table(s) in include: %s. Choose from %s.'
                            % (', '.join(sorted(unknown)), ', '.join(ENTRY_TABLES)))

    entries = database.records('SELECT * FROM entries WHERE pdb_id = ?', [pdb_id])
    if not entries:
        raise HTTPException(404, '%s is not in this release. It holds the entries of these sets: %s.'
                            % (pdb_id, ', '.join(_release_block()['sets']) or 'none'))
    chain_filter, chain_params = ('', []) if chain is None else (' AND auth_asym_id = ?', [chain])
    result = {'entry': entries[0],
              'chains': database.records(
                  'SELECT c.*, (SELECT list(DISTINCT s.set_name ORDER BY s.set_name) FROM chain_sets AS s '
                  'WHERE s.pdb_id = c.pdb_id AND s.auth_asym_id = c.auth_asym_id) AS sets '
                  'FROM chains AS c WHERE pdb_id = ?%s ORDER BY label_asym_id' % chain_filter,
                  [pdb_id] + chain_params)}
    order = {'residues': 'label_asym_id, label_seq_id', 'rings': 'label_asym_id, label_seq_id, ring_name',
             'donors': 'label_asym_id, label_seq_id, donor_atom, h_atom'}
    for table in ENTRY_TABLES:
        if table not in include:
            continue
        if table == 'contacts':
            contact_chain = '' if chain is None else ' AND donor_auth_asym_id = ?'
            result[table] = database.records(
                'SELECT * FROM contacts WHERE pdb_id = ? AND d_hm <= ?%s ORDER BY donor_label_asym_id, '
                'donor_label_seq_id, h_atom, d_hm' % contact_chain, [pdb_id, max_h_centroid] + chain_params,
                max_rows=100000)
        else:
            result[table] = database.records('SELECT * FROM %s WHERE pdb_id = ?%s ORDER BY %s'
                                             % (table, chain_filter, order[table]), [pdb_id] + chain_params,
                                             max_rows=100000)
    result['release'] = _release_block()
    return result
