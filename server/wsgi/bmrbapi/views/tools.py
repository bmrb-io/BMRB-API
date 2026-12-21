""" The MCP tools as plain REST endpoints, for people and agents without an MCP client: /tools/<tool>.

Nothing here is written per tool. Every registered MCP tool (bmrbapi.mcp.TOOLS) is served at
/tools/<its name>, through the same function MCP uses (bmrbapi.mcp.server.run_tool): the same input
schema and validation, the same limits (the shared cap on concurrent calls, read-only and
time-limited database access), and the same result, provenance included. The structure geometry
tools are here only when they are registered for MCP, that is when the geometry service is
configured. GET /tools lists the tools with their input schemas.

Arguments come as a JSON object in a POST body, or as query parameters in a GET (QUERY_RULES). A
tool's error comes back as {"error": message} with the same message MCP gives the model, and an
HTTP status: 400 for invalid arguments and other problems the caller can fix (or the status the
tool chose, such as 404 for a structure the geometry service doesn't have), 503 when BMRB or the
geometry service is too busy or unavailable, 504 when the query took too long, 500 for an error on
BMRB's side.

They are in beta, like the MCP server: they may change without a new API version. Documented on
Read the Docs (DOCUMENTATION; the source is docs/mcp/http.md).
"""

import simplejson
from flask import Blueprint, Response, request

# Importing the tools registers them
import bmrbapi.mcp.tools  # noqa: F401
from bmrbapi.mcp import TOOLS
from bmrbapi.mcp.server import ToolError, UnknownTool, instructions, logged_call, run_tool

tool_endpoints = Blueprint('tools', __name__)

DOCUMENTATION = 'https://bmrb-api.readthedocs.io/en/latest/mcp/http.html'

QUERY_RULES = [
    'POST a JSON object of arguments (Content-Type application/json), or GET with query parameters.',
    'In a GET, an argument whose schema allows a string is taken as text, except "null" where null is allowed; '
    'any other value (number, integer, boolean, object) is read as JSON, such as max_rows=50 or distinct=true.',
    'Arrays: repeat the parameter, one item per occurrence (residue_types=PHE&residue_types=TYR), or give the '
    'whole array once as JSON (residue_types=["PHE","TYR"], ph_range=[6,7.5]). Items follow the rule above. '
    'For an array of arrays, each occurrence is one inner array (pairs=["HD1","HD2"]&pairs=["HE1","HE2"]), '
    'and a value starting with [[ is the whole array.',
]


def _json(body, status: int = 200, headers: dict = None) -> Response:
    # default=str: tool results can carry dates from the database. The same encoding MCP uses.
    return Response(simplejson.dumps(body, default=str), status=status, mimetype='application/json',
                    headers=headers)


def _error(message: str, status: int) -> Response:
    return _json({'error': message}, status, headers={'Retry-After': '5'} if status == 503 else None)


def _types(schema: dict) -> list:
    declared = schema.get('type', [])
    return declared if isinstance(declared, list) else [declared]


def _query_value(text: str, schema: dict):
    """ One query parameter value, as the argument's schema calls for (QUERY_RULES). A value that isn't
    valid JSON stays text, so the schema validation reports it as MCP would. """

    types = _types(schema)
    if text == 'null' and 'null' in types:
        return None
    if 'string' in types or not types:
        return text
    try:
        return simplejson.loads(text)
    except ValueError:
        return text


def query_arguments(args, input_schema: dict) -> dict:
    """ A tool's arguments from query parameters (a MultiDict), following QUERY_RULES. """

    properties = input_schema.get('properties', {})
    arguments = {}
    for name in args:
        values = args.getlist(name)
        schema = properties.get(name, {})
        if 'array' in _types(schema):
            items = schema.get('items', {})
            if len(values) == 1 and values[0].lstrip().startswith('[') and 'array' not in _types(items):
                arguments[name] = _query_value(values[0], {'type': 'array'})
            elif len(values) == 1 and values[0].lstrip().startswith('[['):
                # An array of arrays given whole, such as pairs=[["HD1","HD2"],["HE1","HE2"]]
                arguments[name] = _query_value(values[0], {'type': 'array'})
            else:
                arguments[name] = [_query_value(value, items) for value in values]
        elif len(values) > 1:
            raise ToolError('Invalid arguments: %s is given more than once, but is not an array' % name, 400)
        else:
            arguments[name] = _query_value(values[0], schema)
    return arguments


def _listing() -> dict:
    return {
        'about': 'The BMRB MCP tools as plain HTTP endpoints. Beta: they may change without a new API version.',
        'documentation': DOCUMENTATION,
        'how_to_call': QUERY_RULES + [
            'Each tool is at its path below the API version root, such as https://api.bmrb.io/v2/tools/get_entry. '
            'Results carry a provenance block; keep it with any numbers you report.'],
        'instructions': instructions(),
        'tools': [dict(registered.describe(), path='tools/' + registered.name) for registered in TOOLS.values()],
    }


# Without strict slashes, /tools is served too rather than redirected (a redirect would lose the /v2/ prefix)
@tool_endpoints.route('/tools/', methods=['GET'], strict_slashes=False)
def list_tools():
    """ Lists the tools: name, description and JSON input schema, as MCP's tools/list gives them. """

    return _json(_listing())


@tool_endpoints.route('/tools/<name>', methods=['GET', 'POST'])
def call_tool(name):
    """ Runs one tool. POST a JSON object of arguments, or GET with query parameters. """

    try:
        with logged_call(name, 'rest') as record:
            if name not in TOOLS:
                raise UnknownTool('Unknown tool: %s. GET tools/ lists the tools.' % name)
            if request.method == 'POST':
                if request.args:
                    raise ToolError('Send the arguments either as a JSON body (POST) or as query parameters (GET), '
                                    'not both.', 400)
                body = request.get_data()
                try:
                    arguments = simplejson.loads(body) if body.strip() else {}
                except ValueError:
                    raise ToolError('The request body is not valid JSON.', 400)
            else:
                arguments = query_arguments(request.args, TOOLS[name].input_schema)
            reply = _json(run_tool(name, arguments))
            record['chars'] = len(reply.get_data())
            return reply
    except UnknownTool as error:
        return _error(str(error), 404)
    except ToolError as error:
        return _error(error.message, error.status)
