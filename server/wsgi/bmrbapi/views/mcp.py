""" The MCP (Model Context Protocol) server, and the page that describes it. """

import simplejson
from flask import Blueprint, Response, jsonify, redirect, render_template, request

# Importing the tools registers them
import bmrbapi.mcp.tools  # noqa: F401
from bmrbapi.mcp.progress import get_progress
from bmrbapi.mcp.server import PARSE_ERROR, error_response, handle_message

mcp_endpoints = Blueprint('mcp', __name__)


def _json(body, status: int) -> Response:
    # default=str: tool results can carry dates from the database
    return Response(simplejson.dumps(body, default=str), status=status, mimetype='application/json')


@mcp_endpoints.route('/mcp', methods=['GET', 'POST', 'DELETE'])
def mcp_endpoint():
    """ The MCP endpoint itself (Streamable HTTP transport, stateless).

    There is no Origin check: the spec asks for one to stop DNS rebinding attacks on servers that
    trust their network, and this one is public, unauthenticated and read-only. """

    # What a client of the older versions sends to end a session. There are none.
    if request.method == 'DELETE':
        return Response(status=405, headers={'Allow': 'GET, POST'})

    if request.method == 'GET':
        # MCP clients open a GET only to ask for a server-sent event stream, which this server doesn't
        #  offer; the spec says to answer 405. Anyone else is most likely a person, so show them the status.
        if 'text/event-stream' in request.headers.get('Accept', ''):
            return Response(status=405, headers={'Allow': 'POST'})
        # Relative, so that it works behind the /v2/ and /current/ prefixes
        return redirect('mcp/status')

    try:
        message = simplejson.loads(request.get_data())
    except ValueError:
        return _json(error_response(None, PARSE_ERROR, 'The request body is not valid JSON.'), 400)

    body, status = handle_message(message, request.headers)
    if body is None:
        return Response(status=status)
    return _json(body, status)


@mcp_endpoints.route('/mcp/status')
def mcp_status():
    """ A summary of the tools the MCP server offers and will offer. """

    progress = get_progress()
    if request.args.get('format') == 'json':
        return jsonify(progress)
    return render_template('mcp_status.html', progress=progress)
