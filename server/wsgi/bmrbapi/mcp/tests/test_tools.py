#!/usr/bin/env python3
""" Tests for the /tools REST endpoints (bmrbapi.views.tools): the MCP tools as plain HTTP.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

The fixture tests compare REST and MCP results against a database (see fixture.py: claude-box
eval "$(pg-tmp)"); the call-limit test needs fakeredis. Both are skipped when unavailable. The
structure tools' endpoints are tested in test_structure_tools.py.
"""

import contextlib
import unittest
from unittest import mock
from urllib.parse import urlencode

import psycopg

from bmrbapi import application
from bmrbapi.mcp import TOOLS, database
from bmrbapi.mcp.server import instructions
from bmrbapi.mcp.tests import test_molecule_entry_tools, test_shift_tools
from bmrbapi.mcp.tests.fixture import FixtureTestCase
from bmrbapi.mcp.tests.test_server import ECHO_SCHEMA, _register_test_tools
from bmrbapi.utils import connections
from bmrbapi.views.tools import query_arguments
from werkzeug.datastructures import MultiDict

try:
    import fakeredis
except ImportError:
    fakeredis = None


def mcp_call(client, name, arguments):
    """ The tools/call result MCP gives. """

    reply = client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/call',
                                      'params': {'name': name, 'arguments': arguments}})
    return reply.json['result']


def without_times(result: dict) -> dict:
    """ A result with the snapshot's clock times removed: they differ between two calls. """

    snapshot = result.get('provenance', {}).get('snapshot', {})
    for key in ('queried_at', 'data_as_of'):
        snapshot.pop(key, None)
    return result


class ToolEndpointTestCase(unittest.TestCase):

    def setUp(self):
        self.tools_before = dict(TOOLS)
        self.client = application.test_client()
        # No Redis needed here: the call limit is tested in TestLimits
        self.slot_patch = mock.patch('bmrbapi.mcp.server.call_slot', contextlib.nullcontext)
        self.slot_patch.start()

    def tearDown(self):
        TOOLS.clear()
        TOOLS.update(self.tools_before)
        self.slot_patch.stop()


class TestRegistry(ToolEndpointTestCase):
    """ The endpoints follow the MCP registry, whatever tools it holds. """

    def test_listing_matches_the_registry(self):
        listing = self.client.get('/tools/').json
        self.assertEqual(self.client.get('/tools').json, listing)
        self.assertEqual([t['name'] for t in listing['tools']], list(TOOLS))
        mcp_tools = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/list'}).json
        for listed, described in zip(listing['tools'], mcp_tools['result']['tools']):
            self.assertEqual(listed.pop('path'), 'tools/' + described['name'])
            self.assertEqual(listed, described)
        self.assertEqual(listing['instructions'], instructions())

    def test_every_tool_is_reachable_and_validates_as_mcp_does(self):
        self.assertTrue(TOOLS)
        for name in TOOLS:
            arguments = {'not_an_argument': 1}
            reply = self.client.post('/tools/%s' % name, json=arguments)
            self.assertEqual(reply.status_code, 400, name)
            mcp = mcp_call(self.client, name, arguments)
            self.assertTrue(mcp['isError'])
            self.assertEqual(reply.json, {'error': mcp['content'][0]['text']})
            self.assertIn('arguments.not_an_argument is not a recognized argument', reply.json['error'])
            # The same by GET
            self.assertEqual(self.client.get('/tools/%s?not_an_argument=1' % name).json, reply.json)

    def test_tools_registered_later_are_served(self):
        _register_test_tools()
        self.assertIn('test_echo', [t['name'] for t in self.client.get('/tools/').json['tools']])
        self.assertEqual(self.client.post('/tools/test_echo', json={'word': 'hi'}).json, {'echo': ['hi']})

    def test_unknown_tool(self):
        reply = self.client.post('/tools/no_such_tool', json={})
        self.assertEqual(reply.status_code, 404)
        self.assertIn('Unknown tool: no_such_tool', reply.json['error'])


class TestCalls(ToolEndpointTestCase):

    def setUp(self):
        super().setUp()
        _register_test_tools()

    def test_post_and_get(self):
        for reply in (self.client.post('/tools/test_echo', json={'word': 'hi', 'times': 2}),
                      self.client.get('/tools/test_echo?word=hi&times=2'),
                      # Without a Content-Type, as curl -d sends it
                      self.client.post('/tools/test_echo', data='{"word": "hi", "times": 2}')):
            self.assertEqual(reply.status_code, 200)
            self.assertEqual(reply.mimetype, 'application/json')
            self.assertEqual(reply.json, {'echo': ['hi', 'hi']})

    def test_result_equals_mcp(self):
        mcp = mcp_call(self.client, 'test_echo', {'word': 'hi'})
        self.assertEqual(self.client.post('/tools/test_echo', json={'word': 'hi'}).json, mcp['structuredContent'])

    def test_invalid_arguments(self):
        reply = self.client.post('/tools/test_echo', json={'word': 'hi', 'times': 9, 'colour': 'red'})
        self.assertEqual(reply.status_code, 400)
        self.assertEqual(reply.json['error'], mcp_call(self.client, 'test_echo', {'word': 'hi', 'times': 9,
                                                                                   'colour': 'red'})['content'][0]['text'])
        # A query value that isn't a number stays text, and the schema says what is wrong
        reply = self.client.get('/tools/test_echo?word=hi&times=many')
        self.assertEqual((reply.status_code, reply.json['error']),
                         (400, 'Invalid arguments: arguments.times must be of type integer'))
        reply = self.client.get('/tools/test_echo?word=hi&word=ho')
        self.assertEqual(reply.status_code, 400)
        self.assertIn('word is given more than once', reply.json['error'])

    def test_malformed_bodies(self):
        reply = self.client.post('/tools/test_echo', data='{"word": ', content_type='application/json')
        self.assertEqual((reply.status_code, reply.json['error']), (400, 'The request body is not valid JSON.'))
        reply = self.client.post('/tools/test_echo', json=['hi'])
        self.assertEqual((reply.status_code, reply.json['error']), (400, 'arguments must be an object.'))
        reply = self.client.post('/tools/test_echo?word=hi', json={'word': 'hi'})
        self.assertEqual(reply.status_code, 400)
        self.assertIn('not both', reply.json['error'])
        # An empty body is no arguments
        reply = self.client.post('/tools/test_echo')
        self.assertEqual(reply.json['error'], 'Invalid arguments: arguments.word is required')

    def test_tool_errors(self):
        reply = self.client.post('/tools/test_user_error', json={})
        self.assertEqual((reply.status_code, reply.json), (400, {'error': 'No entries match those filters.'}))

        with mock.patch('logging.Logger.critical') as critical:
            reply = self.client.post('/tools/test_crash', json={})
        self.assertEqual(reply.status_code, 500)
        self.assertNotIn('boom', reply.json['error'])
        self.assertIn('test_crash', critical.call_args[0])

    def test_timeout_is_504(self):
        from bmrbapi.mcp import tool

        @tool('test_slow', 'Slow', 'Times out.', {'type': 'object'})
        def slow(arguments):
            raise psycopg.errors.QueryCanceled('canceling statement due to statement timeout')

        reply = self.client.get('/tools/test_slow')
        self.assertEqual(reply.status_code, 504)
        self.assertIn('was stopped', reply.json['error'])


@unittest.skipUnless(fakeredis, 'fakeredis is not installed')
class TestLimits(unittest.TestCase):
    """ REST calls count against the same cap as MCP calls. """

    def setUp(self):
        self.tools_before = dict(TOOLS)
        _register_test_tools()
        self.redis_patch = mock.patch.object(connections, '_redis', fakeredis.FakeStrictRedis())
        self.redis_patch.start()

    def tearDown(self):
        TOOLS.clear()
        TOOLS.update(self.tools_before)
        self.redis_patch.stop()

    def test_busy_is_503(self):
        with mock.patch.object(database, 'DEFAULT_MAX_CONCURRENT_CALLS', 1):
            with database.call_slot():
                reply = application.test_client().post('/tools/test_echo', json={'word': 'hi'})
        self.assertEqual(reply.status_code, 503)
        self.assertEqual(reply.headers['Retry-After'], '5')
        self.assertIn('try again', reply.json['error'])


class TestQueryArguments(unittest.TestCase):
    """ How GET query parameters become arguments (views.tools.QUERY_RULES). """

    SCHEMA = {'type': 'object', 'properties': {
        'text': {'type': 'string'},
        'either': {'type': ['integer', 'string']},
        'maybe': {'type': ['string', 'null']},
        'count': {'type': 'integer'},
        'flag': {'type': 'boolean'},
        'words': {'type': 'array', 'items': {'type': 'string'}},
        'range': {'type': 'array', 'items': {'type': 'number'}},
        'objects': {'type': 'array', 'items': {'type': 'object'}},
        'pairs': {'type': 'array', 'items': {'type': 'array', 'items': {'type': 'string'}}},
    }}

    def parse(self, pairs):
        return query_arguments(MultiDict(pairs), self.SCHEMA)

    def test_scalars(self):
        self.assertEqual(self.parse([('text', '15000'), ('either', '1'), ('count', '3'), ('flag', 'true')]),
                         {'text': '15000', 'either': '1', 'count': 3, 'flag': True})
        self.assertEqual(self.parse([('maybe', 'null')]), {'maybe': None})
        self.assertEqual(self.parse([('maybe', 'pisces')]), {'maybe': 'pisces'})
        self.assertEqual(self.parse([('text', 'null')]), {'text': 'null'})
        # Not JSON: left as text for validation to report
        self.assertEqual(self.parse([('count', 'three'), ('unknown', '[1]')]), {'count': 'three', 'unknown': '[1]'})

    def test_arrays(self):
        self.assertEqual(self.parse([('words', 'PHE'), ('words', 'TYR')]), {'words': ['PHE', 'TYR']})
        self.assertEqual(self.parse([('words', '["PHE", "TYR"]')]), {'words': ['PHE', 'TYR']})
        self.assertEqual(self.parse([('words', 'PHE')]), {'words': ['PHE']})
        self.assertEqual(self.parse([('range', '6'), ('range', '7.5')]), {'range': [6, 7.5]})
        self.assertEqual(self.parse([('range', '[6, 7.5]')]), {'range': [6, 7.5]})
        self.assertEqual(self.parse([('objects', '{"tag": "Type"}'), ('objects', '{"tag": "Name"}')]),
                         {'objects': [{'tag': 'Type'}, {'tag': 'Name'}]})
        self.assertEqual(self.parse([('objects', '[{"tag": "Type"}]')]), {'objects': [{'tag': 'Type'}]})

    def test_arrays_of_arrays(self):
        self.assertEqual(self.parse([('pairs', '["HD1","HD2"]')]), {'pairs': [['HD1', 'HD2']]})
        self.assertEqual(self.parse([('pairs', '["HD1","HD2"]'), ('pairs', '["HE1","HE2"]')]),
                         {'pairs': [['HD1', 'HD2'], ['HE1', 'HE2']]})
        self.assertEqual(self.parse([('pairs', '[["HD1","HD2"],["HE1","HE2"]]')]),
                         {'pairs': [['HD1', 'HD2'], ['HE1', 'HE2']]})

    def test_echo_schema(self):
        self.assertEqual(query_arguments(MultiDict([('word', 'hi'), ('times', '2')]), ECHO_SCHEMA),
                         {'word': 'hi', 'times': 2})


class RestMatchesMcp:
    """ Mixed into fixture test cases: a tool gives the same result by POST, by GET and by MCP. """

    def assert_same(self, name, arguments, query=None):
        mcp = mcp_call(self.client, name, arguments)
        self.assertFalse(mcp['isError'], mcp['content'][0]['text'])
        post = self.client.post('/tools/%s' % name, json=arguments)
        self.assertEqual(post.status_code, 200, post.json)
        self.assertEqual(without_times(post.get_json()), without_times(mcp['structuredContent']))
        if query is not None:
            got = self.client.get('/tools/%s?%s' % (name, urlencode(query)))
            self.assertEqual(got.status_code, 200, got.json)
            self.assertEqual(without_times(got.get_json()), without_times(post.get_json()))
        return post.get_json()

    def assert_same_error(self, name, arguments, status=400):
        mcp = mcp_call(self.client, name, arguments)
        self.assertTrue(mcp['isError'])
        reply = self.client.post('/tools/%s' % name, json=arguments)
        self.assertEqual((reply.status_code, reply.json), (status, {'error': mcp['content'][0]['text']}))
        return reply.json['error']


class TestShiftToolsOverRest(RestMatchesMcp, FixtureTestCase):

    DATABASE = 'bmrbapi_tools_shift_tests'
    TABLES = test_shift_tools.TABLES
    ROWS = test_shift_tools.ROWS

    def test_aggregate_shifts(self):
        result = self.assert_same(
            'aggregate_shifts', {'residue_types': ['PHE', 'TYR'], 'pairs': [['HD1', 'HD2'], ['HE1', 'HE2']],
                                 'group_by': []},
            query=[('residue_types', 'PHE'), ('residue_types', 'TYR'), ('pairs', '["HD1","HD2"]'),
                   ('pairs', '["HE1","HE2"]'), ('group_by', '[]')])
        self.assertEqual({g['pair'] for g in self.records(result)}, {'HD1/HD2', 'HE1/HE2'})
        self.assertEqual(result['provenance']['tool'], 'aggregate_shifts')
        self.assert_same('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature'],
                                              'temperature_range_k': [290, 320]},
                         query=[('atom_names', 'CA'), ('group_by', 'temperature'), ('temperature_range_k', '290'),
                                ('temperature_range_k', '320')])

    def test_shift_records_and_conditions(self):
        self.assert_same('get_shift_records', {'residue_types': ['tyr'], 'atom_names': ['HD*']},
                         query=[('residue_types', 'tyr'), ('atom_names', 'HD*')])
        self.assert_same('get_experimental_conditions', {
            'shift_lists': [{'entry_id': '103', 'assigned_chem_shift_list_id': 2}], 'include_experiments': True},
            query=[('shift_lists', '{"entry_id": "103", "assigned_chem_shift_list_id": 2}'),
                   ('include_experiments', 'true')])

    def test_errors_from_the_tool(self):
        self.assertIn('at least one of', self.assert_same_error('get_shift_records', {'atom_types': ['H']}))
        self.assertIn('either', self.assert_same_error('aggregate_shifts', {'residue_types': ['PHE']}))


class TestMoleculeToolsOverRest(RestMatchesMcp, FixtureTestCase):

    DATABASE = 'bmrbapi_tools_molecule_tests'
    TABLES = test_molecule_entry_tools.TABLES
    ROWS = test_molecule_entry_tools.ROWS
    WEB_ROWS = test_molecule_entry_tools.WEB_ROWS

    def test_query_nmrstar(self):
        result = self.assert_same(
            'query_nmrstar', {'category': '_entity', 'tags': ['entry_id', 'Name', 'Number_of_monomers'],
                              'filters': [{'tag': 'Number_of_monomers', 'op': 'gt', 'value': 100}]},
            query=[('category', '_entity'), ('tags', 'entry_id'), ('tags', 'Name'), ('tags', 'Number_of_monomers'),
                   ('filters', '{"tag": "Number_of_monomers", "op": "gt", "value": 100}')])
        self.assertEqual(result['rows'], [['204', 'lysozyme', '129']])
        self.assert_same('query_nmrstar', {'category': 'Entity', 'count_by': ['Type']},
                         query=[('category', 'Entity'), ('count_by', 'Type')])
        self.assertIn('Did you mean: NMR_spectrometer',
                      self.assert_same_error('query_nmrstar', {'category': 'NMR_spectromter'}))

    def test_entity_sequences(self):
        self.assert_same('get_entity_sequences', {'entry_ids': ['201', '202', '999']},
                         query=[('entry_ids', '201'), ('entry_ids', '202'), ('entry_ids', '999')])


if __name__ == '__main__':
    unittest.main()
