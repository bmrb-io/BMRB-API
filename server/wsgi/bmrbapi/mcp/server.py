""" The MCP JSON-RPC message handling, independent of Flask.

Implements the parts of the Streamable HTTP transport a tools-only server needs, in its stateless
form: every POST carries one JSON-RPC message and gets a JSON reply (or 202 for notifications).
There are no sessions and no server-sent event streams, which suits synchronous uWSGI workers.

It speaks both eras of the protocol on one endpoint ("dual-era" in the specification's words): the
versions up to 2025-11-25, which open with an initialize handshake, and 2026-07-28, which has none.
There, every request names its version and the client's capabilities in params._meta, and repeats
the version, the method and the tool's name in HTTP headers. A request is served as the new era
when its _meta or its MCP-Protocol-Version header says so.
"""

import base64
import binascii
import datetime
import logging
import os
import time
from contextlib import contextmanager
from typing import Iterator, Optional, Tuple

import psycopg
import simplejson

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import TOOLS
from bmrbapi.mcp.database import ServerBusy, call_slot, is_recovery_conflict, statement_timeout
from bmrbapi.mcp.validation import apply_defaults, validate

logger = logging.getLogger(__name__)

# One JSON line per tool call, on stderr (the container's log). It has its own handler because the
#  application's logger only passes warnings, and e-mails them.
call_logger = logging.getLogger('bmrbapi.mcp_calls')
call_logger.setLevel(logging.INFO)
call_logger.propagate = False
if not call_logger.handlers:
    call_logger.addHandler(logging.StreamHandler())

# The versions without a handshake, where each request says which one it uses; newest first
STATELESS_PROTOCOL_VERSIONS = ('2026-07-28',)
# The versions that start with initialize, newest first. A client asking for one of these gets it;
#  otherwise it gets the newest, and decides for itself whether it can work with that.
HANDSHAKE_PROTOCOL_VERSIONS = ('2025-11-25', '2025-06-18', '2025-03-26')
SUPPORTED_PROTOCOL_VERSIONS = STATELESS_PROTOCOL_VERSIONS + HANDSHAKE_PROTOCOL_VERSIONS

# Prefix of the protocol's own keys in _meta
META = 'io.modelcontextprotocol/'
# How long a client may keep the tool list and the server's description: they change only when a new
#  version is deployed, and nobody is told when that happens
CACHE = {'ttlMs': 300000, 'cacheScope': 'public'}

# JSON-RPC error codes
PARSE_ERROR = -32700
INVALID_REQUEST = -32600
METHOD_NOT_FOUND = -32601
INVALID_PARAMS = -32602
INTERNAL_ERROR = -32603
# MCP's own, from 2026-07-28
HEADER_MISMATCH = -32020
UNSUPPORTED_PROTOCOL_VERSION = -32022

# Added to the message of a call that ran out of time, for the tools that return rows
TIMEOUT_HINTS = {
    'get_shift_records': ' For statistics, use aggregate_shifts instead of records.',
    'query_nmrstar': ' To count rows, use count_by instead of fetching them.',
}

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
- Entries about a protein, author or topic: search_entries.
- What is in an entry: get_entry with only entry_id lists its saveframes and loops; \
get_entity_sequences gives its molecules.
- The same protein under different conditions: find_related_entries, which also lists each \
entry's shift lists with their conditions.
- What changes in the shifts of a molecule on binding, on mutation or with the conditions: \
compare_shifts, once find_related_entries has found the two entries.
- Statistics over the archive: aggregate_shifts. Individual shifts: get_shift_records.
- Phe/Tyr ring flips (slow exchange: the two sides of a ring with different shifts), with the \
criteria as parameters: aromatic_ring_flip_stats.
- Anything else in NMR-STAR, across all entries: query_nmrstar; describe_nmrstar finds the category \
and tags to ask for.
- Structures: get_pdb_links.
- Residues arranged like a given site (structure motif search): not offered here. Use the RCSB PDB's \
3D Motif Search (the "strucmotif" service of its Search API).
"""

GEOMETRY_INSTRUCTIONS = """\
- PDB structures, and BMRB shifts joined to them: get_structure_geometry for one structure or the \
structures of a BMRB entry; count_nh_pi_contacts and residue_exposure_stats for statistics over a \
set of PDB chains; query_structure_geometry for anything else, as one SQL query over a database \
of interactions, side chains, protonation, ring-current and electric-field shift terms, NMR ensembles \
and restraints. It also holds BMRB's protein shifts with their conditions, referencing offsets, \
order parameters and random-coil values, mapped to PDB residues (bmrb_shifts_mapped), so a question \
joining shifts to structure is one query. RNA, DNA and their complexes with proteins are in \
nucleic_chains, base_stacking and nucleic_hbonds (every NMR model), with their shifts in \
bmrb_nucleic_shifts_mapped. Call it without sql for the list of tables, then with \
`tables` for what the columns of the ones you need mean.
- The structure tables store measurements on loose cutoffs, not verdicts: what counts as a \
hydrogen bond, "exposed" or "unusual" is a WHERE clause, so state the criteria used. Hydrogens \
are Reduce's, not the deposited ones, and a set (set_name, chain_sets) or a sequence cluster \
(entity_clusters) is needed to count proteins rather than redundant PDB chains.
"""


def instructions() -> str:
    """ The instructions, mentioning the structure geometry tools only when they are offered. """

    return INSTRUCTIONS + (GEOMETRY_INSTRUCTIONS if 'get_structure_geometry' in TOOLS else '')


class JsonRpcError(Exception):
    def __init__(self, code: int, message: str, status: int = 200, data: dict = None):
        super().__init__(message)
        self.code = code
        self.message = message
        self.status = status
        self.data = data


def server_version() -> str:
    version_file = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))), 'version.txt')
    try:
        with open(version_file) as handle:
            return handle.read().strip()
    except OSError:
        return 'unknown'


def error_response(request_id, code: int, message: str, data: dict = None) -> dict:
    error = {'code': code, 'message': message}
    if data is not None:
        error['data'] = data
    return {'jsonrpc': '2.0', 'id': request_id, 'error': error}


def _unsupported_version(requested) -> JsonRpcError:
    return JsonRpcError(UNSUPPORTED_PROTOCOL_VERSION, 'Unsupported protocol version: %s. Supported: %s.' %
                        (requested, ', '.join(SUPPORTED_PROTOCOL_VERSIONS)), 400,
                        {'supported': list(SUPPORTED_PROTOCOL_VERSIONS), 'requested': requested})


def _header_text(value: str) -> str:
    """ A header value, decoded if it is in the =?base64?...?= form clients use for text that can't
    be sent in a header as it is. """

    if value.startswith('=?base64?') and value.endswith('?=') and len(value) >= 11:
        try:
            return base64.b64decode(value[9:-2], validate=True).decode()
        except (binascii.Error, UnicodeDecodeError):
            raise JsonRpcError(HEADER_MISMATCH, 'Header mismatch: %s is not valid Base64 text.' % value, 400)
    return value


def _is_stateless_request(message: dict, params: dict, headers) -> bool:
    """ Whether a request is of the era without a handshake (2026-07-28 on), after checking what that
    era requires of it. Raises JsonRpcError for one that breaks its rules, or that names a version
    this server doesn't speak. """

    in_header = headers.get('MCP-Protocol-Version')
    meta = params.get('_meta')
    meta = meta if isinstance(meta, dict) else {}
    declared = meta.get(META + 'protocolVersion')

    if declared is None:
        if in_header is None or in_header in HANDSHAKE_PROTOCOL_VERSIONS:
            return False
        if in_header not in STATELESS_PROTOCOL_VERSIONS:
            raise _unsupported_version(in_header)
        raise JsonRpcError(INVALID_PARAMS, 'params._meta must have %sprotocolVersion.' % META, 400)

    def check(header: str, expected: str):
        value = headers.get(header)
        if value is None:
            raise JsonRpcError(HEADER_MISMATCH, 'Header mismatch: the %s header is missing.' % header, 400)
        if _header_text(value) != expected:
            raise JsonRpcError(HEADER_MISMATCH, "Header mismatch: %s header value '%s' does not match body value '%s'."
                               % (header, value, expected), 400)

    check('MCP-Protocol-Version', declared)
    if declared in HANDSHAKE_PROTOCOL_VERSIONS:
        return False
    if declared not in STATELESS_PROTOCOL_VERSIONS:
        raise _unsupported_version(declared)
    check('Mcp-Method', message['method'])
    if message['method'] == 'tools/call' and isinstance(params.get('name'), str):
        check('Mcp-Name', params['name'])
    if not isinstance(meta.get(META + 'clientCapabilities'), dict):
        raise JsonRpcError(INVALID_PARAMS, 'params._meta must have %sclientCapabilities.' % META, 400)
    return True


def handle_message(message, headers=None) -> Tuple[Optional[dict], int]:
    """ Handles one parsed JSON-RPC message. `headers` are the HTTP request's (looked up without regard
    to case). Returns (response body or None, HTTP status). """

    headers = headers if headers is not None else {}

    if isinstance(message, list):
        # Batches were dropped from MCP in 2025-06-18
        return error_response(None, INVALID_REQUEST, 'Batched JSON-RPC requests are not supported.'), 400
    if not isinstance(message, dict) or message.get('jsonrpc') != '2.0':
        return error_response(None, INVALID_REQUEST, 'Not a JSON-RPC 2.0 message.'), 400

    # A response from the client (this server never sends requests), or a notification: nothing to reply
    if 'method' not in message or 'id' not in message:
        version = headers.get('MCP-Protocol-Version')
        if version and version not in SUPPORTED_PROTOCOL_VERSIONS:
            error = _unsupported_version(version)
            return error_response(None, error.code, error.message, error.data), error.status
        return None, 202

    request_id = message['id']
    params = message.get('params') or {}
    if not isinstance(params, dict):
        return error_response(request_id, INVALID_PARAMS, 'params must be an object.'), 200

    try:
        method = message['method']
        stateless = _is_stateless_request(message, params, headers)
        if method == 'tools/list':
            result = {'tools': [registered.describe() for registered in TOOLS.values()]}
            if stateless:
                result.update(CACHE)
        elif method == 'tools/call':
            result = call_tool(params.get('name'), params.get('arguments') or {})
        elif method == 'server/discover' and stateless:
            result = dict({'supportedVersions': list(SUPPORTED_PROTOCOL_VERSIONS), 'capabilities': CAPABILITIES,
                           'instructions': instructions()}, **CACHE)
        # Both were dropped from the protocol with the handshake
        elif method == 'initialize' and not stateless:
            result = _initialize(params)
        elif method == 'ping' and not stateless:
            result = {}
        else:
            raise JsonRpcError(METHOD_NOT_FOUND, 'Method not found: %s' % method, 404 if stateless else 200)
    except JsonRpcError as error:
        return error_response(request_id, error.code, error.message, error.data), error.status

    if stateless:
        result.update(resultType='complete', _meta={META + 'serverInfo': server_info()})
    return {'jsonrpc': '2.0', 'id': request_id, 'result': result}, 200


CAPABILITIES = {'tools': {'listChanged': False}}


# The BMRB MCP logo's symbol, for clients that show an icon for the server (MCP 2025-11-25 serverInfo.icons;
# older clients ignore the field). Served from the API's static files.
ICONS = [{'src': 'https://api.bmrb.io/v2/static/bmrb-mcp-icon-%d.png' % size, 'mimeType': 'image/png',
          'sizes': ['%dx%d' % (size, size)]} for size in (128, 512)]


def server_info() -> dict:
    return {'name': 'bmrb', 'title': 'BMRB', 'version': server_version(),
            'websiteUrl': 'https://api.bmrb.io/v2/mcp/status', 'icons': ICONS}


def _initialize(params: dict) -> dict:
    requested = params.get('protocolVersion')
    version = requested if requested in HANDSHAKE_PROTOCOL_VERSIONS else HANDSHAKE_PROTOCOL_VERSIONS[0]
    return {'protocolVersion': version, 'capabilities': CAPABILITIES, 'serverInfo': server_info(),
            'instructions': instructions()}


def result_text(structured: dict) -> str:
    """ A tool's result as the text the model reads: JSON without padding, and with characters such as
    Å and ° as themselves rather than as escapes, since every character counts against its context. """

    return simplejson.dumps(structured, default=str, ensure_ascii=False, separators=(',', ':'))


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


@contextmanager
def logged_call(name, via: str) -> Iterator[dict]:
    """ Logs a tool call: when, which tool, through what (mcp or rest), the HTTP status its outcome has
    at /tools, how long it took, and the size of the result, which the caller adds to the yielded
    record as `chars`. Not the arguments, nor anything about who called. """

    record = {'event': 'mcp_tool_call',
              'time': datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='milliseconds'),
              'tool': name if isinstance(name, str) and name in TOOLS else 'unknown', 'via': via, 'status': 200}
    started = time.monotonic()
    try:
        yield record
    except ToolError as error:
        record['status'] = error.status
        raise
    except UnknownTool:
        record['status'] = 404
        raise
    except Exception:
        record['status'] = 500
        raise
    finally:
        record['ms'] = round((time.monotonic() - started) * 1000)
        call_logger.info(simplejson.dumps(record))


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
        raise ToolError('The query took longer than %d seconds and was stopped. Running it again won\'t help: add '
                        'filters to narrow it down.%s' % (statement_timeout(), TIMEOUT_HINTS.get(name, '')), 504)
    except Exception:
        # Logged at critical so that it reaches the admins' e-mail like the API's other unhandled errors
        logging.getLogger('bmrbapi').critical('Unhandled error in MCP tool %s with arguments %r', name, arguments,
                                              exc_info=True)
        raise ToolError('The tool failed because of an error on BMRB\'s side. It has been reported.', 500)


def call_tool(name, arguments) -> dict:
    """ Runs a tool for MCP. Problems the model can fix come back as an isError result, so it sees them. """

    try:
        with logged_call(name, 'mcp') as record:
            structured = run_tool(name, arguments)
            text = result_text(structured)
            record['chars'] = len(text)
        return {'content': [{'type': 'text', 'text': text}], 'structuredContent': structured, 'isError': False}
    except UnknownTool as error:
        raise JsonRpcError(INVALID_PARAMS, str(error))
    except ToolError as error:
        return _tool_error(error.message)
