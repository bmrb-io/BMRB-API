#!/usr/bin/env python3
""" Tests for the structure geometry tools and the (unregistered) /reboxitory endpoints, with Reboxitory's HTTP
responses mocked: what is sent to it, what comes back, and how its errors and outages surface.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

Needs no database or Redis. (Reboxitory has tests of its own, against real structures.)
"""

import contextlib
import json
import logging
import unittest
from unittest import mock

import requests
from flask import Flask

from bmrbapi import application
from bmrbapi.exceptions import APIException
from bmrbapi.mcp import TOOLS
from bmrbapi.mcp.server import instructions
from bmrbapi.mcp.tools import structures
from bmrbapi.utils.configuration import configuration
from bmrbapi.views.reboxitory import reboxitory_endpoints

RELEASE = {'release_id': '20261207T000000Z', 'built_at': '2026-12-07T00:00:00+00:00', 'pipeline_version': 1,
           'sets': {'pisces': 'cullpdb_pc25.0_res0.0-2.0_len40-10000_R0.25_Xray_d2026_11_11_chains9228'}}


def response(status: int, body) -> mock.Mock:
    fake = mock.Mock(status_code=status, text=json.dumps(body))
    fake.json.return_value = body
    return fake


class StructureToolsTestCase(unittest.TestCase):

    def setUp(self):
        self.tools_before = dict(TOOLS)
        self.patches = [
            mock.patch.dict(configuration, {'reboxitory': {'url': 'http://geometry:8100/', 'timeout': 5}}),
            mock.patch('bmrbapi.mcp.server.call_slot', contextlib.nullcontext),
        ]
        for patch in self.patches:
            patch.start()
        structures.register()
        self.client = application.test_client()
        self.requests = mock.patch('bmrbapi.utils.reboxitory.requests.request').start()

    def tearDown(self):
        mock.patch.stopall()
        for patch in self.patches:
            patch.stop()
        TOOLS.clear()
        TOOLS.update(self.tools_before)

    def mcp(self, name, arguments):
        reply = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/call',
                                               'params': {'name': name, 'arguments': arguments}})
        return reply.json['result']

    def sent(self, index=-1):
        """ (method, url, json body, params) of a request made to Reboxitory. """
        args, kwargs = self.requests.call_args_list[index]
        return args[0], args[1], kwargs.get('json'), kwargs.get('params')


class TestRegistration(StructureToolsTestCase):

    def test_tools_and_instructions(self):
        for name in structures.TOOL_NAMES:
            self.assertIn(name, TOOLS)
        self.assertIn('count_nh_pi_contacts', instructions())
        listed = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/list'}).json
        self.assertTrue(set(structures.TOOL_NAMES) <= {t['name'] for t in listed['result']['tools']})

    def test_not_offered_without_configuration(self):
        TOOLS.clear()
        TOOLS.update(self.tools_before)
        for name in structures.TOOL_NAMES:
            TOOLS.pop(name, None)
        self.assertNotIn('count_nh_pi_contacts', instructions())


class TestStatistics(StructureToolsTestCase):

    def test_nh_pi_request_and_result(self):
        self.requests.return_value = response(200, {
            'counting_unit': 'n_contacts: pairs', 'totals': {'donors_considered': 1000, 'donors_with_contact': 2,
                                                             'contacts': 2, 'fraction_of_donors': 0.002},
            'groups': [{'ring_name': 'TYR', 'n_contacts': 2, 'n_donors': 2}], 'request': {}, 'release': RELEASE})
        result = self.mcp('count_nh_pi_contacts', {'group_by': ['ring_name'], 'max_theta': 30, 'max_resolution': 1.5})
        self.assertFalse(result['isError'], result['content'][0]['text'])

        method, url, body, _ = self.sent()
        self.assertEqual((method, url), ('POST', 'http://geometry:8100/v1/stats/nh-pi'))
        # Defaults from the tool's schema are sent explicitly, so the call means the same whatever
        #  Reboxitory's own defaults become
        self.assertEqual(body['criteria'], {'max_h_centroid': 3.0, 'min_nhm_angle': 120, 'max_theta': 30,
                                            'min_abs_seq_sep': 0, 'include_interchain': True})
        self.assertEqual(body['scope'], {'set_name': 'pisces', 'max_resolution': 1.5})
        self.assertEqual(body['donor_kinds'], ['backbone'])
        self.assertEqual(body['group_by'], ['ring_name'])

        structured = result['structuredContent']
        self.assertEqual(structured['totals']['donors_with_contact'], 2)
        provenance = structured['provenance']
        self.assertEqual(provenance['snapshot']['release_id'], RELEASE['release_id'])
        self.assertEqual(provenance['counting_unit'], 'n_contacts: pairs')
        self.assertEqual(provenance['arguments']['max_theta'], 30)
        self.assertNotIn('release', structured)

    def test_bmrb_set_follows_exact_links_by_default(self):
        self.requests.return_value = response(200, {'counting_unit': 'one residue', 'histogram_bins': None,
                                                     'groups': [], 'request': {}, 'release': RELEASE})
        self.assertFalse(self.mcp('residue_exposure_stats', {'set_name': 'bmrb'})['isError'])
        self.assertEqual(self.sent()[2]['scope'], {'set_name': 'bmrb', 'bmrb_match_types': ['exact']})
        self.mcp('residue_exposure_stats', {'set_name': 'bmrb', 'bmrb_match_types': ['exact', 'author']})
        self.assertEqual(self.sent()[2]['scope'], {'set_name': 'bmrb', 'bmrb_match_types': ['exact', 'author']})

    def test_exposure(self):
        self.requests.return_value = response(200, {'counting_unit': 'one residue', 'histogram_bins': None,
                                                     'groups': [], 'request': {}, 'release': RELEASE})
        result = self.mcp('residue_exposure_stats', {'residues': ['PHE'], 'set_name': None})
        self.assertFalse(result['isError'])
        _, url, body, _ = self.sent()
        self.assertTrue(url.endswith('/v1/stats/exposure'))
        self.assertEqual(body['scope'], {'set_name': None})
        self.assertEqual((body['residues'], body['basis'], body['exposed_threshold']), (['PHE'], 'assembly', 0.25))

    def test_invalid_arguments_never_reach_the_service(self):
        result = self.mcp('count_nh_pi_contacts', {'max_theta': 120})
        self.assertTrue(result['isError'])
        result = self.mcp('count_nh_pi_contacts', {'group_by': ['pdb_id; DROP TABLE x']})
        self.assertTrue(result['isError'])
        self.requests.assert_not_called()


class TestErrors(StructureToolsTestCase):

    def test_service_errors_are_shown_to_the_model(self):
        self.requests.return_value = response(400, {'error': 'Catalog Error: Table with name nope does not exist!'})
        result = self.mcp('query_structure_geometry', {'sql': 'SELECT * FROM nope'})
        self.assertTrue(result['isError'])
        self.assertIn('nope does not exist', result['content'][0]['text'])

    def test_an_outage_is_logged_but_not_e_mailed(self):
        """ The admins' e-mail handler sits on the "bmrbapi" logger at WARNING. """

        mail = logging.Handler(logging.WARNING)
        mail.emit = mock.Mock()
        logging.getLogger('bmrbapi').addHandler(mail)
        self.requests.side_effect = requests.ConnectionError('refused')
        try:
            with self.assertLogs('reboxitory_client', 'WARNING') as logged:
                self.assertTrue(self.mcp('query_structure_geometry', {'sql': 'SELECT 1'})['isError'])
        finally:
            logging.getLogger('bmrbapi').removeHandler(mail)
        self.assertIn('Reboxitory unreachable', logged.output[0])
        mail.emit.assert_not_called()

    def test_an_outage_is_a_tool_error_not_a_crash(self):
        self.requests.side_effect = requests.ConnectionError('refused')
        with mock.patch('logging.Logger.critical') as critical:
            result = self.mcp('query_structure_geometry', {'sql': 'SELECT 1'})
        self.assertTrue(result['isError'])
        self.assertIn('not reachable', result['content'][0]['text'])
        critical.assert_not_called()

        self.requests.side_effect = None
        self.requests.return_value = response(500, {'detail': 'Internal Server Error'})
        result = self.mcp('query_structure_geometry', {'sql': 'SELECT 1'})
        self.assertTrue(result['isError'])
        self.assertIn('HTTP 500', result['content'][0]['text'])


class TestSqlAndEntries(StructureToolsTestCase):

    def test_without_sql_describes_the_tables(self):
        self.requests.return_value = response(200, {'tables': {'contacts': {'description': 'pairs', 'columns': []}},
                                                    'notes': [], 'release': RELEASE})
        result = self.mcp('query_structure_geometry', {})
        self.assertEqual(self.sent()[:2], ('GET', 'http://geometry:8100/v1/tables'))
        self.assertIn('contacts', result['structuredContent']['tables'])

    def test_sql(self):
        self.requests.return_value = response(200, {'columns': ['n'], 'rows': [[7]], 'row_count': 1,
                                                    'truncated': False, 'elapsed_ms': 3, 'release': RELEASE})
        result = self.mcp('query_structure_geometry', {'sql': 'SELECT count(*) AS n FROM rings'})
        self.assertEqual(self.sent()[2], {'sql': 'SELECT count(*) AS n FROM rings', 'max_rows': 200})
        self.assertEqual(result['structuredContent']['rows'], [[7]])

    def test_geometry_of_a_pdb_entry(self):
        self.requests.return_value = response(200, {
            'entry': {'pdb_id': '1UBQ', 'status': 'ok'}, 'chains': [{'auth_asym_id': 'A'}],
            'residues': [{'label_seq_id': 1, 'comp_id': 'MET', 'dssp': '-'}, {'label_seq_id': 2, 'comp_id': 'GLN',
                                                                               'dssp': 'E'}],
            'rings': [], 'contacts': [], 'release': RELEASE})
        result = self.mcp('get_structure_geometry', {'pdb_id': '1ubq'})
        self.assertFalse(result['isError'], result['content'][0]['text'])
        method, url, _, params = self.sent()
        self.assertEqual((method, url), ('GET', 'http://geometry:8100/v1/entries/1UBQ'))
        self.assertEqual(params, [('include', 'residues'), ('include', 'rings'), ('include', 'contacts'),
                                  ('max_h_centroid', 4.0)])
        structure = result['structuredContent']['structures'][0]
        self.assertEqual(structure['residues'], {'columns': ['label_seq_id', 'comp_id', 'dssp'],
                                                 'rows': [[1, 'MET', '-'], [2, 'GLN', 'E']], 'count': 2})

    def test_geometry_of_a_bmrb_entry(self):
        links = [{'pdb_id': '1D3Z', 'match_types': ['exact']}, {'pdb_id': '2K39', 'match_types': ['author']}]
        self.requests.side_effect = [
            response(404, {'error': '1D3Z is not in this release.'}),
            response(200, {'entry': {'pdb_id': '2K39'}, 'chains': [], 'residues': [], 'rings': [], 'contacts': [],
                           'release': RELEASE}),
        ]
        with mock.patch.object(structures, '_linked_pdb_ids', return_value=links) as linked:
            result = self.mcp('get_structure_geometry', {'entry_id': '15000'})
        # Only structures deposited with the entry, unless other links are asked for
        linked.assert_called_once_with('15000', ['exact'], 3)
        structured = result['structuredContent']
        self.assertEqual([s['pdb_id'] for s in structured['structures']], ['2K39'])
        self.assertEqual(structured['not_available'], [{'pdb_id': '1D3Z', 'reason': '1D3Z is not in this release.'}])
        self.assertEqual(structured['pdb_links'], links)

    def test_bmrb_entry_without_links_of_the_kinds_asked_for(self):
        with mock.patch.object(structures, '_linked_pdb_ids', return_value=[]) as linked:
            result = self.mcp('get_structure_geometry', {'entry_id': '15000', 'match_types': ['author'],
                                                         'max_structures': 1})
        linked.assert_called_once_with('15000', ['author'], 1)
        self.assertTrue(result['isError'])
        self.assertIn('no PDB structure linked to it by author links', result['content'][0]['text'])
        # BLAST links are stale: not offered
        self.assertTrue(self.mcp('get_structure_geometry', {'entry_id': '15000', 'match_types': ['blast']})['isError'])
        self.requests.assert_not_called()

    def test_pdb_id_or_entry_id(self):
        self.assertTrue(self.mcp('get_structure_geometry', {})['isError'])
        self.assertTrue(self.mcp('get_structure_geometry', {'pdb_id': '1UBQ', 'entry_id': '15000'})['isError'])


class TestRestEndpoints(StructureToolsTestCase):
    """ The /reboxitory REST endpoints are not offered (Reboxitory is alpha, MCP only), but their code is
    kept; it is tested here on an application of its own. """

    def setUp(self):
        super().setUp()
        app = Flask(__name__)
        app.register_blueprint(reboxitory_endpoints)
        app.register_error_handler(APIException, lambda error: error.to_response())
        self.rest = app.test_client()

    def test_not_served_by_the_api(self):
        for path in ('/reboxitory/status', '/reboxitory/entry/1UBQ'):
            self.assertEqual(self.client.get(path).status_code, 404)
        self.assertEqual(self.client.post('/reboxitory/sql', json={'sql': 'SELECT 1'}).status_code, 404)
        self.requests.assert_not_called()

    def test_entry_passes_through(self):
        body = {'entry': {'pdb_id': '1UBQ'}, 'chains': [], 'release': RELEASE}
        self.requests.return_value = response(200, body)
        reply = self.rest.get('/reboxitory/entry/1UBQ?include=rings&chain=A')
        self.assertEqual(reply.status_code, 200)
        self.assertEqual(reply.json, body)
        self.assertEqual(self.sent()[3], [('include', 'rings'), ('chain', 'A')])

    def test_errors_keep_their_status_and_message(self):
        self.requests.return_value = response(404, {'error': '9ZZZ is not in this release.'})
        reply = self.rest.get('/reboxitory/entry/9ZZZ')
        self.assertEqual((reply.status_code, reply.json['error']), (404, '9ZZZ is not in this release.'))

        self.requests.side_effect = requests.Timeout('slow')
        reply = self.rest.post('/reboxitory/sql', json={'sql': 'SELECT 1'})
        self.assertEqual(reply.status_code, 503)
        self.assertIn('not reachable', reply.json['error'])

    def test_post_body(self):
        self.requests.return_value = response(200, {'groups': [], 'release': RELEASE})
        reply = self.rest.post('/reboxitory/exposure', json={'residues': ['TRP']})
        self.assertEqual(reply.status_code, 200)
        self.assertEqual(self.sent()[2], {'residues': ['TRP']})
        self.assertEqual(self.rest.post('/reboxitory/nh_pi', data='[1, 2]', content_type='application/json')
                         .status_code, 400)


class TestNotConfigured(StructureToolsTestCase):

    def test_tool_says_so(self):
        with mock.patch.dict(configuration, {'reboxitory': {}}):
            result = self.mcp('query_structure_geometry', {'sql': 'SELECT 1'})
        self.assertTrue(result['isError'])
        self.assertIn('not configured', result['content'][0]['text'])
        self.requests.assert_not_called()


if __name__ == '__main__':
    unittest.main()
