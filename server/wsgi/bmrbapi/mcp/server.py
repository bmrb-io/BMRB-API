""" The MCP JSON-RPC message handling, independent of Flask.

Implements the parts of the Streamable HTTP transport a tools-only server needs, in its stateless
form: every POST carries one JSON-RPC message and gets a JSON reply (or 202 for notifications).
There are no sessions and no server-sent event streams, which suits synchronous uWSGI workers.
"""

import logging
import os
from typing import Optional, Tuple

import psycopg
import simplejson

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import TOOLS
from bmrbapi.mcp.database import ServerBusy, call_slot, is_recovery_conflict, statement_timeout
from bmrbapi.mcp.validation import apply_defaults, validate

logger = logging.getLogger(__name__)

# Newest first. A client asking for one of these gets it; otherwise it gets the newest, and
#  decides for itself whether it can work with that.
SUPPORTED_PROTOCOL_VERSIONS = ('2025-11-25', '2025-06-18', '2025-03-26')

# JSON-RPC error codes
PARSE_ERROR = -32700
INVALID_REQUEST = -32600
METHOD_NOT_FOUND = -32601
INVALID_PARAMS = -32602
INTERNAL_ERROR = -32603

INSTRUCTIONS = """\
These tools read the BMRB (Biological Magnetic Resonance Data Bank) archive of biomolecular NMR \
data. They are read-only, and they filter, join and aggregate on BMRB's servers, so prefer asking \
the server to aggregate over fetching large numbers of rows.

Conventions to follow when analyzing the results:
- Every chemical shift belongs to an assigned chemical shift list, measured under one set of \
sample conditions. Identify a residue's shifts by Entry_ID, Entity_ID, Entity_assembly_ID (which copy \
of the entity, in a homo-oligomer), Comp_index_ID and Assigned_chem_shift_list_ID. Don't combine \
shifts from different shift lists unless asked to.
- Report ambiguity codes rather than dropping them. 1: unique; 2: geminal atoms or geminal methyl \
groups; 3: aromatic atoms on opposite sides of a symmetric ring (such as TYR HD1/HD2); 4: within \
a residue; 5: between residues; 6: between molecules; 9: ambiguous, kind not specified.
- Temperatures are in kelvin. Spectrometer field strength is given as the 1H frequency in MHz. \
A shift list can come from several experiments, recorded at different field strengths.
- pH is the H2O equivalent in every tool: readings in D2O (pH*, or pH in an all-D2O sample) and \
pD values are converted; ph_deposited and ph_scale give the value as deposited and what it was \
read as.
- Every result includes provenance (data snapshot, tables, filters, counting unit). Keep it with \
any numbers you report, so the analysis can be reproduced.

Where to start:
- What is in an entry: get_entry with only entry_id lists its saveframes and loops; \
get_entity_sequences gives its molecules.
- The same protein under different conditions: find_related_entries, which also lists each \
entry's shift lists with their conditions.
- Statistics over the archive: aggregate_shifts. Individual shifts: get_shift_records.
- Phe/Tyr ring flips (slow exchange: the two sides of a ring with different shifts), with the \
criteria as parameters: aromatic_ring_flip_stats.
- Anything else in NMR-STAR, across all entries: query_nmrstar.
- Structures: get_pdb_links.
- Residues arranged like a given site (structure motif search, such as "residues clustered like the \
active site of DHFR"): not offered here. Use the RCSB PDB's 3D Motif Search \
(https://www.rcsb.org/docs/search-and-browse/advanced-search/3d-motif-search; in its Search API, the \
"strucmotif" service).
"""

GEOMETRY_INSTRUCTIONS = """\
- PDB structures, and BMRB shifts joined to them: get_structure_geometry for one structure or the \
structures of a BMRB entry; count_nh_pi_contacts and residue_exposure_stats for statistics over a \
set of PDB chains; query_structure_geometry for anything else, as one SQL query over a database \
that holds, for each structure: secondary structure and solvent exposure per residue; aromatic \
rings; interactions (hydrogen bonds, salt bridges, metal sites, disulfides, X-H...pi, C-H...pi, cation-pi); \
side-chain groups with their exposure and nearest neighbours, chi angles and rotamers, \
protonation states; for every proton, ring-current factors, the electric field along its bond \
and calibrations that turn them into ppm; NMR ensembles (per-residue spread, order parameters of \
the models, NMR vs. X-ray RMSDs); deposited NMR restraints measured in every model. The same \
database holds BMRB's protein shifts with their conditions (pH as the H2O equivalent, as in the \
other tools), PANAV's referencing offsets per list, \
measured order parameters, random-coil values, the Random Coil Index, and a residue-level map from BMRB entities to PDB chains (bmrb_shifts_mapped), so a question \
joining shifts to structure is one query. Call query_structure_geometry without sql for every \
table and column.
- The structure tables store measurements on loose cutoffs, not verdicts: what counts as a \
hydrogen bond, "exposed" or "unusual" is a WHERE clause, so state the criteria used. Hydrogens \
are Reduce's, not the deposited ones, and a set (set_name, chain_sets) or a sequence cluster \
(entity_clusters) is needed to count proteins rather than redundant PDB chains.
"""


def instructions() -> str:
    """ The instructions, mentioning the structure geometry tools only when they are offered. """

    return INSTRUCTIONS + (GEOMETRY_INSTRUCTIONS if 'get_structure_geometry' in TOOLS else '')


class JsonRpcError(Exception):
    def __init__(self, code: int, message: str):
        super().__init__(message)
        self.code = code
        self.message = message


def server_version() -> str:
    version_file = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))), 'version.txt')
    try:
        with open(version_file) as handle:
            return handle.read().strip()
    except OSError:
        return 'unknown'


def error_response(request_id, code: int, message: str) -> dict:
    return {'jsonrpc': '2.0', 'id': request_id, 'error': {'code': code, 'message': message}}


def handle_message(message) -> Tuple[Optional[dict], int]:
    """ Handles one parsed JSON-RPC message. Returns (response body or None, HTTP status). """

    if isinstance(message, list):
        # Batches were dropped from MCP in 2025-06-18
        return error_response(None, INVALID_REQUEST, 'Batched JSON-RPC requests are not supported.'), 400
    if not isinstance(message, dict) or message.get('jsonrpc') != '2.0':
        return error_response(None, INVALID_REQUEST, 'Not a JSON-RPC 2.0 message.'), 400

    # A response from the client (this server never sends requests), or a notification: nothing to reply
    if 'method' not in message or 'id' not in message:
        return None, 202

    request_id = message['id']
    params = message.get('params') or {}
    if not isinstance(params, dict):
        return error_response(request_id, INVALID_PARAMS, 'params must be an object.'), 200

    try:
        method = message['method']
        if method == 'initialize':
            result = _initialize(params)
        elif method == 'ping':
            result = {}
        elif method == 'tools/list':
            result = {'tools': [registered.describe() for registered in TOOLS.values()]}
        elif method == 'tools/call':
            result = call_tool(params.get('name'), params.get('arguments') or {})
        else:
            raise JsonRpcError(METHOD_NOT_FOUND, 'Method not found: %s' % method)
    except JsonRpcError as error:
        return error_response(request_id, error.code, error.message), 200

    return {'jsonrpc': '2.0', 'id': request_id, 'result': result}, 200


# The BMRB MCP logo's symbol, for clients that show an icon for the server (MCP 2025-11-25 serverInfo.icons;
# older clients ignore the field). Served from the API's static files.
ICONS = [{'src': 'https://api.bmrb.io/v2/static/bmrb-mcp-icon-%d.png' % size, 'mimeType': 'image/png',
          'sizes': ['%dx%d' % (size, size)]} for size in (128, 512)]


def _initialize(params: dict) -> dict:
    requested = params.get('protocolVersion')
    version = requested if requested in SUPPORTED_PROTOCOL_VERSIONS else SUPPORTED_PROTOCOL_VERSIONS[0]
    return {
        'protocolVersion': version,
        'capabilities': {'tools': {'listChanged': False}},
        'serverInfo': {'name': 'bmrb', 'title': 'BMRB', 'version': server_version(),
                       'websiteUrl': 'https://api.bmrb.io/v2/mcp/status', 'icons': ICONS},
        'instructions': instructions(),
    }


def _tool_result(structured: dict) -> dict:
    return {'content': [{'type': 'text', 'text': simplejson.dumps(structured, default=str)}],
            'structuredContent': structured, 'isError': False}


def _tool_error(message: str) -> dict:
    return {'content': [{'type': 'text', 'text': message}], 'isError': True}


class UnknownTool(Exception):
    """ No tool is registered under this name. """


class ToolError(Exception):
    """ A tool call that failed in a way the caller is told about. MCP gives `message` to the model as an
    isError result; the /tools REST endpoints answer with `status` and {"error": message}. """

    def __init__(self, message: str, status: int):
        super().__init__(message)
        self.message = message
        self.status = status


def run_tool(name, arguments) -> dict:
    """ Validates the arguments and runs a tool, as both MCP (call_tool) and the /tools REST endpoints
    do, with the same limits: the shared cap on concurrent calls, and the read-only, time-limited
    database access of bmrbapi.mcp.database. Returns the tool's result; raises UnknownTool or
    ToolError. """

    if not isinstance(name, str) or name not in TOOLS:
        raise UnknownTool('Unknown tool: %s' % name)
    registered = TOOLS[name]

    if not isinstance(arguments, dict):
        raise ToolError('arguments must be an object.', 400)
    problems = validate(arguments, registered.input_schema)
    if problems:
        raise ToolError('Invalid arguments: ' + '; '.join(problems), 400)
    arguments = apply_defaults(arguments, registered.input_schema)

    try:
        with call_slot():
            try:
                return registered.function(arguments)
            except psycopg.Error as error:
                if not is_recovery_conflict(error):
                    raise
                logger.info('Tool %s hit a recovery conflict; retrying once', name)
                return registered.function(arguments)
    except RequestException as error:
        raise ToolError(str(error.message), error.status_code)
    except ServerBusy:
        raise ToolError('BMRB is answering a lot of requests right now. Please try again in a few seconds.', 503)
    except psycopg.errors.QueryCanceled:
        raise ToolError('The query took longer than %d seconds and was stopped. Add filters to narrow it '
                        'down, or ask for aggregated results instead of rows.' % statement_timeout(), 504)
    except Exception:
        # Logged at critical so that it reaches the admins' e-mail like the API's other unhandled errors
        logging.getLogger('bmrbapi').critical('Unhandled error in MCP tool %s with arguments %r', name, arguments,
                                              exc_info=True)
        raise ToolError('The tool failed because of an error on BMRB\'s side. It has been reported.', 500)


def call_tool(name, arguments) -> dict:
    """ Runs a tool for MCP. Problems the model can fix come back as an isError result, so it sees them. """

    try:
        return _tool_result(run_tool(name, arguments))
    except UnknownTool as error:
        raise JsonRpcError(INVALID_PARAMS, str(error))
    except ToolError as error:
        return _tool_error(error.message)
