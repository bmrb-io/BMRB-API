#!/usr/bin/env python3
""" Tests for the structure geometry tools, through MCP and /tools, with Reboxitory's HTTP responses
mocked: what is sent to it, what comes back, and how its errors and outages surface.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

Needs no database or Redis. (Reboxitory has tests of its own, against real structures.)
"""

import contextlib
import copy
import json
import logging
import unittest
from unittest import mock

import requests

from bmrbapi import application
from bmrbapi.mcp import TOOLS
from bmrbapi.mcp.server import instructions
from bmrbapi.mcp.tools import structures
from bmrbapi.utils.configuration import configuration

RELEASE = {'release_id': '20261207T000000Z', 'built_at': '2026-12-07T00:00:00+00:00', 'pipeline_version': 1,
           'sets': {'pisces': 'cullpdb_pc25.0_res0.0-2.0_len40-10000_R0.25_Xray_d2026_11_11_chains9228'}}

TABLES = {
    'tables': {
        'contacts': {'description': 'One row per pair (Brandl et al. 2001), e.g. N-H and ring. Loose cutoffs.',
                     'rows': 12, 'columns': [{'name': 'pdb_id', 'type': 'string', 'description': 'PDB ID.'},
                                             {'name': 'd_hm', 'type': 'float', 'description': 'H to centroid, Å.'}]},
        'rings': {'description': 'ring ' * 100, 'rows': 3, 'columns': []}},
    'notes': ['a note'], 'release': RELEASE}


def response(status: int, body) -> mock.Mock:
    fake = mock.Mock(status_code=status, text=json.dumps(body))
    # A new copy for each call, as a real response gives: the tools take keys out of what they get
    fake.json.side_effect = lambda: json.loads(json.dumps(body))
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
        # Claude Code cuts the instructions, and the description of a tool it loads at the start, here
        self.assertLessEqual(len(instructions()), 4096)
        for name, registered in TOOLS.items():
            self.assertLessEqual(len(registered.description), 4096, name)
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
        self.requests.return_value = response(200, TABLES)
        result = self.mcp('query_structure_geometry', {})['structuredContent']
        self.assertEqual(self.sent()[:2], ('GET', 'http://geometry:8100/v1/tables'))
        self.assertEqual(result['tables']['contacts'], {
            'summary': 'One row per pair (Brandl et al. 2001), e.g. N-H and ring', 'rows': 12,
            'columns': 'pdb_id, d_hm'})
        self.assertTrue(result['tables']['rings']['summary'].endswith(' ...'))
        self.assertLess(len(result['tables']['rings']['summary']), 250)
        self.assertIn('tables', result['next'])
        self.assertEqual(result['notes'], ['a note'])

    def test_tables_asked_for_are_described_in_full(self):
        self.requests.return_value = response(200, TABLES)
        result = self.mcp('query_structure_geometry', {'tables': ['Contacts', 'contacts']})['structuredContent']
        self.assertEqual(result['tables'], {'contacts': TABLES['tables']['contacts']})
        self.assertEqual(result['provenance']['tables'], ['contacts'])

        unknown = self.mcp('query_structure_geometry', {'tables': ['contact']})
        self.assertTrue(unknown['isError'])
        self.assertIn('Unknown table "contact". Did you mean: contacts?', unknown['content'][0]['text'])
        both = self.mcp('query_structure_geometry', {'tables': ['contacts'], 'sql': 'SELECT 1'})
        self.assertIn('either sql', both['content'][0]['text'])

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


class TestToolEndpoints(StructureToolsTestCase):
    """ The structure tools at /tools/<name> (bmrbapi.views.tools): only when configured, with the geometry
    service's errors and outages mapped to HTTP statuses. """

    def answer(self, body: dict):
        """ Reboxitory answers every request with a fresh copy of body (the tools pop keys from it). """
        self.requests.side_effect = lambda *args, **kwargs: response(200, copy.deepcopy(body))

    def test_listed_only_when_registered(self):
        listed = {t['name'] for t in self.client.get('/tools/').json['tools']}
        self.assertTrue(set(structures.TOOL_NAMES) <= listed)
        for name in structures.TOOL_NAMES:
            TOOLS.pop(name)
        listed = {t['name'] for t in self.client.get('/tools/').json['tools']}
        self.assertFalse(set(structures.TOOL_NAMES) & listed)
        self.assertEqual(self.client.get('/tools/query_structure_geometry').status_code, 404)
        self.requests.assert_not_called()

    def test_result_matches_mcp(self):
        self.answer({'columns': ['n'], 'rows': [[7]], 'row_count': 1, 'truncated': False, 'elapsed_ms': 3,
                     'release': RELEASE})
        arguments = {'sql': 'SELECT count(*) AS n FROM rings', 'max_rows': 5}
        rest = self.client.post('/tools/query_structure_geometry', json=arguments)
        self.assertEqual(rest.status_code, 200)
        rest, mcp = rest.get_json(), self.mcp('query_structure_geometry', arguments)['structuredContent']
        for result in (rest, mcp):
            result['provenance']['snapshot'].pop('queried_at')
        self.assertEqual(rest, mcp)
        # And by GET, with the same arguments as query parameters
        got = self.client.get('/tools/query_structure_geometry?sql=SELECT%20count(*)%20AS%20n%20FROM%20rings'
                              '&max_rows=5')
        self.assertEqual(got.status_code, 200)
        self.assertEqual(self.sent()[2], {'sql': 'SELECT count(*) AS n FROM rings', 'max_rows': 5})

    def test_get_with_arrays_and_null(self):
        self.answer({'counting_unit': 'one residue', 'histogram_bins': None, 'groups': [], 'request': {},
                     'release': RELEASE})
        reply = self.client.get('/tools/residue_exposure_stats?residues=PHE&residues=TYR&set_name=null'
                                '&histogram=true&exposed_threshold=0.3')
        self.assertEqual(reply.status_code, 200, reply.json)
        body = self.sent()[2]
        self.assertEqual((body['residues'], body['scope'], body['histogram'], body['exposed_threshold']),
                         (['PHE', 'TYR'], {'set_name': None}, True, 0.3))
        self.assertEqual(self.client.get('/tools/residue_exposure_stats?residues=["TRP"]&group_by=["comp_id","dssp"]')
                         .status_code, 200)
        self.assertEqual((self.sent()[2]['residues'], self.sent()[2]['group_by']), (['TRP'], ['comp_id', 'dssp']))

    def test_service_errors_keep_their_status_and_message(self):
        self.requests.return_value = response(400, {'error': 'Catalog Error: Table with name nope does not exist!'})
        reply = self.client.post('/tools/query_structure_geometry', json={'sql': 'SELECT * FROM nope'})
        self.assertEqual(reply.status_code, 400)
        self.assertEqual(reply.json['error'], self.mcp('query_structure_geometry',
                                                       {'sql': 'SELECT * FROM nope'})['content'][0]['text'])

    def test_an_outage_is_503(self):
        self.requests.side_effect = requests.ConnectionError('refused')
        reply = self.client.post('/tools/query_structure_geometry', json={'sql': 'SELECT 1'})
        self.assertEqual(reply.status_code, 503)
        self.assertIn('not reachable', reply.json['error'])
        self.assertEqual(reply.headers.get('Retry-After'), '5')


class TestNotConfigured(StructureToolsTestCase):

    def test_tool_says_so(self):
        with mock.patch.dict(configuration, {'reboxitory': {}}):
            result = self.mcp('query_structure_geometry', {'sql': 'SELECT 1'})
        self.assertTrue(result['isError'])
        self.assertIn('not configured', result['content'][0]['text'])
        self.requests.assert_not_called()


if __name__ == '__main__':
    unittest.main()
