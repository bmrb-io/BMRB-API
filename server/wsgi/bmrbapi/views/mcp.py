""" The MCP (Model Context Protocol) server, and the page that describes it. """

from flask import Blueprint, Response, jsonify, redirect, render_template, request

from bmrbapi.mcp.progress import get_progress

mcp_endpoints = Blueprint('mcp', __name__)


@mcp_endpoints.route('/mcp', methods=['GET', 'POST'])
def mcp_endpoint():
    """ The MCP endpoint itself (Streamable HTTP transport, stateless). """

    if request.method == 'GET':
        # MCP clients open a GET only to ask for a server-sent event stream, which this server doesn't
        #  offer; the spec says to answer 405. Anyone else is most likely a person, so show them the status.
        if 'text/event-stream' in request.headers.get('Accept', ''):
            return Response(status=405, headers={'Allow': 'POST'})
        # Relative, so that it works behind the /v2/ and /current/ prefixes
        return redirect('mcp/status')

    # The JSON-RPC handler isn't written yet. Answer in JSON-RPC rather than with the API's usual error,
    #  so that a client trying to connect shows a sensible message.
    request_id = None
    body = request.get_json(silent=True)
    if isinstance(body, dict):
        request_id = body.get('id')
    return jsonify({'jsonrpc': '2.0', 'id': request_id,
                    'error': {'code': -32601,
                              'message': 'The BMRB MCP server is not live yet. Progress: '
                                         'https://api.bmrb.io/v2/mcp/status'}}), 501


@mcp_endpoints.route('/mcp/status')
def mcp_status():
    """ A summary of the tools the MCP server offers and will offer. """

    progress = get_progress()
    if request.args.get('format') == 'json':
        return jsonify(progress)
    return render_template('mcp_status.html', progress=progress)
