""" Geometry of PDB structures, from the Reboxitory service: aromatic rings, N-H...pi contacts,
solvent exposure and secondary structure, for single entries and as statistics over the PDB.

The endpoints pass requests through to Reboxitory (bmrbapi.utils.reboxitory) and return its
answers unchanged; Reboxitory's own documentation is at <its URL>/docs.

NOT REGISTERED: while Reboxitory is an alpha, exploratory project it is offered only through the
MCP tools (bmrbapi.mcp.tools.structures). To offer these endpoints, register reboxitory_endpoints
in bmrbapi/__init__.py, and add /reboxitory/ to robots.txt there. """

from flask import Blueprint, jsonify, request

from bmrbapi.exceptions import RequestException
from bmrbapi.utils import reboxitory

reboxitory_endpoints = Blueprint('reboxitory', __name__)


def _json_body() -> dict:
    body = request.get_json(silent=True)
    if body is None and request.get_data():
        raise RequestException('The request body must be JSON.')
    if body is not None and not isinstance(body, dict):
        raise RequestException('The request body must be a JSON object.')
    return body or {}


@reboxitory_endpoints.route('/reboxitory/status')
def reboxitory_status():
    """ What the current Reboxitory release holds and how it was built. """

    return jsonify(reboxitory.call('GET', '/v1/status'))


@reboxitory_endpoints.route('/reboxitory/tables')
def reboxitory_tables():
    """ The Reboxitory tables and columns, with what they mean. """

    return jsonify(reboxitory.call('GET', '/v1/tables'))


@reboxitory_endpoints.route('/reboxitory/entry/<pdb_id>')
def reboxitory_entry(pdb_id):
    """ Everything Reboxitory computed for one PDB entry. Optional query parameters: include (repeatable:
    residues, rings, donors, contacts), chain (an author chain ID), max_h_centroid (Å). """

    params = [('include', value) for value in request.args.getlist('include')]
    for name in ('chain', 'max_h_centroid'):
        if name in request.args:
            params.append((name, request.args[name]))
    return jsonify(reboxitory.call('GET', '/v1/entries/%s' % pdb_id, params=params))


@reboxitory_endpoints.route('/reboxitory/nh_pi', methods=['POST'])
def reboxitory_nh_pi():
    """ Statistics of N-H...pi hydrogen bonds across the PDB. POST the JSON request Reboxitory's
    /v1/stats/nh-pi takes. """

    return jsonify(reboxitory.call('POST', '/v1/stats/nh-pi', json=_json_body()))


@reboxitory_endpoints.route('/reboxitory/exposure', methods=['POST'])
def reboxitory_exposure():
    """ Solvent exposure statistics of residue types across the PDB. POST the JSON request
    Reboxitory's /v1/stats/exposure takes. """

    return jsonify(reboxitory.call('POST', '/v1/stats/exposure', json=_json_body()))


@reboxitory_endpoints.route('/reboxitory/sql', methods=['POST'])
def reboxitory_sql():
    """ A read-only SQL SELECT over the Reboxitory tables. POST {"sql": "...", "max_rows": n}. """

    return jsonify(reboxitory.call('POST', '/v1/sql', json=_json_body()))
