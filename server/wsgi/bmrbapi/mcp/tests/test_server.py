#!/usr/bin/env python3
""" Tests for the MCP transport, argument validation, call limits and read-only database access.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

The database tests need a PostgreSQL server: set PGHOST/PGPORT/PGUSER/PGDATABASE (claude-box:
eval "$(pg-tmp)"). The call-limit tests need fakeredis. Both are skipped when unavailable.
"""

import base64
import contextlib
import json
import os
import time
import unittest
from unittest import mock

import psycopg

from bmrbapi import application
from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import TOOLS, tool
from bmrbapi.mcp import database
from bmrbapi.mcp.server import HANDSHAKE_PROTOCOL_VERSIONS, ICONS, META, SUPPORTED_PROTOCOL_VERSIONS
from bmrbapi.mcp.validation import apply_defaults, validate
from bmrbapi.utils import connections
from bmrbapi.utils.configuration import configuration

try:
    import fakeredis
except ImportError:
    fakeredis = None

ECHO_SCHEMA = {
    'type': 'object',
    'properties': {
        'word': {'type': 'string', 'maxLength': 10},
        'times': {'type': 'integer', 'minimum': 1, 'maximum': 3, 'default': 1},
    },
    'required': ['word'],
    'additionalProperties': False,
}


def _register_test_tools():
    """ Registers tools used only by these tests; removed again in tearDown. """

    @tool('test_echo', 'Echo', 'Repeats a word.', ECHO_SCHEMA)
    def echo(arguments):
        return {'echo': [arguments['word']] * arguments['times']}

    @tool('test_user_error', 'User error', 'Always raises a RequestException.', {'type': 'object'})
    def user_error(arguments):
        raise RequestException('No entries match those filters.')

    @tool('test_crash', 'Crash', 'Always raises an unexpected exception.', {'type': 'object'})
    def crash(arguments):
        raise ZeroDivisionError('boom')


class McpTestCase(unittest.TestCase):

    def setUp(self):
        self.tools_before = dict(TOOLS)
        _register_test_tools()
        self.client = application.test_client()
        if fakeredis:
            self.redis_patch = mock.patch.object(connections, '_redis', fakeredis.FakeStrictRedis())
        else:
            # Without a Redis to talk to, every call would wait for redis-py's retries to give up
            self.redis_patch = mock.patch('bmrbapi.mcp.server.call_slot', contextlib.nullcontext)
        self.redis_patch.start()

    def tearDown(self):
        TOOLS.clear()
        TOOLS.update(self.tools_before)
        self.redis_patch.stop()

    def rpc(self, method, params=None, request_id=1, headers=None):
        message = {'jsonrpc': '2.0', 'id': request_id, 'method': method}
        if params is not None:
            message['params'] = params
        return self.client.post('/mcp', json=message, headers=headers or {})

    def call(self, name, arguments=None):
        response = self.rpc('tools/call', {'name': name, 'arguments': arguments or {}})
        self.assertEqual(response.status_code, 200)
        return response.json


class TestProtocol(McpTestCase):

    def test_initialize_echoes_a_supported_version(self):
        for version in HANDSHAKE_PROTOCOL_VERSIONS:
            result = self.rpc('initialize', {'protocolVersion': version, 'capabilities': {},
                                             'clientInfo': {'name': 'test', 'version': '1'}}).json['result']
            self.assertEqual(result['protocolVersion'], version)
            self.assertEqual(result['capabilities'], {'tools': {'listChanged': False}})
            self.assertEqual(result['serverInfo']['name'], 'bmrb')
            self.assertEqual([icon['sizes'] for icon in result['serverInfo']['icons']], [['128x128'], ['512x512']])
            self.assertIn('Assigned_chem_shift_list_ID', result['instructions'])

    def test_icons_are_served(self):
        for icon in ICONS:
            path = icon['src'].replace('https://api.bmrb.io/v2', '')
            response = self.client.get(path)
            self.assertEqual(response.status_code, 200, path)
            self.assertEqual(response.mimetype, icon['mimeType'])
            response.close()

    def test_initialize_offers_newest_for_an_unknown_version(self):
        # 2026-07-28 has no initialize, so it can't be agreed on by one
        for version in ('1999-01-01', '2026-07-28'):
            result = self.rpc('initialize', {'protocolVersion': version}).json['result']
            self.assertEqual(result['protocolVersion'], HANDSHAKE_PROTOCOL_VERSIONS[0])

    def test_notification_gets_202_and_no_body(self):
        response = self.client.post('/mcp', json={'jsonrpc': '2.0', 'method': 'notifications/initialized'})
        self.assertEqual(response.status_code, 202)
        self.assertEqual(response.data, b'')

    def test_ping(self):
        self.assertEqual(self.rpc('ping', request_id='abc').json, {'jsonrpc': '2.0', 'id': 'abc', 'result': {}})

    def test_unknown_method(self):
        self.assertEqual(self.rpc('resources/list').json['error']['code'], -32601)

    def test_malformed_requests(self):
        response = self.client.post('/mcp', data='{not json', content_type='application/json')
        self.assertEqual((response.status_code, response.json['error']['code']), (400, -32700))
        response = self.client.post('/mcp', json=[{'jsonrpc': '2.0', 'id': 1, 'method': 'ping'}])
        self.assertEqual((response.status_code, response.json['error']['code']), (400, -32600))
        response = self.client.post('/mcp', json={'id': 1, 'method': 'ping'})
        self.assertEqual((response.status_code, response.json['error']['code']), (400, -32600))
        self.assertEqual(self.rpc('ping', params=[1, 2]).json['error']['code'], -32602)

    def test_protocol_version_header(self):
        for version in HANDSHAKE_PROTOCOL_VERSIONS:
            response = self.rpc('ping', headers={'MCP-Protocol-Version': version})
            self.assertEqual((response.status_code, response.json['result']), (200, {}))
        response = self.rpc('ping', headers={'MCP-Protocol-Version': '1999-01-01'})
        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.json['error']['data'],
                         {'supported': list(SUPPORTED_PROTOCOL_VERSIONS), 'requested': '1999-01-01'})

    def test_get(self):
        response = self.client.get('/mcp', headers={'Accept': 'text/event-stream'})
        self.assertEqual((response.status_code, response.headers['Allow']), (405, 'POST'))
        response = self.client.get('/mcp', headers={'Accept': 'text/html'})
        self.assertEqual((response.status_code, response.headers['Location']), (302, 'mcp/status'))
        self.assertEqual(self.client.delete('/mcp').status_code, 405)

    def test_status_page_lists_registered_tools_as_available(self):
        self.assertEqual(self.client.get('/mcp/status').status_code, 200)
        with mock.patch('bmrbapi.mcp.progress.TOOLS', [{'name': 'test_echo', 'status': 'next', 'summary': 'x'}]):
            progress = self.client.get('/mcp/status?format=json').json
        self.assertEqual([t['name'] for t in progress['available']], ['test_echo'])


class TestTools(McpTestCase):

    def test_list(self):
        listed = {t['name']: t for t in self.rpc('tools/list').json['result']['tools']}
        self.assertEqual(listed['test_echo']['inputSchema'], ECHO_SCHEMA)
        self.assertTrue(listed['test_echo']['annotations']['readOnlyHint'])

    def test_call_returns_structured_and_text_content(self):
        result = self.call('test_echo', {'word': 'shift', 'times': 2})['result']
        self.assertFalse(result['isError'])
        self.assertEqual(result['structuredContent'], {'echo': ['shift', 'shift']})
        self.assertEqual(result['content'], [{'type': 'text', 'text': '{"echo":["shift","shift"]}'}])

    def test_text_has_no_escapes(self):
        result = self.call('test_echo', {'word': 'Å °C'})['result']
        self.assertEqual(result['content'][0]['text'], '{"echo":["Å °C"]}')

    def test_defaults_are_applied(self):
        self.assertEqual(self.call('test_echo', {'word': 'a'})['result']['structuredContent'], {'echo': ['a']})

    def test_invalid_arguments_are_a_tool_error(self):
        result = self.call('test_echo', {'word': 'a', 'times': 9, 'colour': 'red'})['result']
        self.assertTrue(result['isError'])
        self.assertIn('arguments.times must be at most 3', result['content'][0]['text'])
        self.assertIn('arguments.colour is not a recognized argument', result['content'][0]['text'])

    def test_unknown_tool_is_a_protocol_error(self):
        self.assertEqual(self.call('no_such_tool')['error']['code'], -32602)

    def test_request_exception_message_reaches_the_model(self):
        result = self.call('test_user_error')['result']
        self.assertTrue(result['isError'])
        self.assertEqual(result['content'][0]['text'], 'No entries match those filters.')

    def test_unexpected_exception_is_reported_but_hidden(self):
        with self.assertLogs('bmrbapi', level='CRITICAL'):
            result = self.call('test_crash')['result']
        self.assertTrue(result['isError'])
        self.assertNotIn('boom', result['content'][0]['text'])

    def test_recovery_conflict_is_retried_once(self):
        attempts = []

        @tool('test_conflict', 'Conflict', 'Fails once like a hot standby would.', {'type': 'object'})
        def conflict(arguments):
            attempts.append(1)
            if len(attempts) == 1:
                raise psycopg.errors.SerializationFailure(
                    'canceling statement due to conflict with recovery')
            return {'attempts': len(attempts)}

        self.assertEqual(self.call('test_conflict')['result']['structuredContent'], {'attempts': 2})

    def test_timeout_is_a_tool_error(self):
        @tool('test_slow', 'Slow', 'Times out.', {'type': 'object'})
        def slow(arguments):
            raise psycopg.errors.QueryCanceled('canceling statement due to statement timeout')

        result = self.call('test_slow')['result']
        self.assertTrue(result['isError'])
        self.assertIn('was stopped', result['content'][0]['text'])
        self.assertNotIn('aggregate', result['content'][0]['text'])

    def test_calls_are_logged_without_their_arguments(self):
        def logged(call):
            with self.assertLogs('bmrbapi.mcp_calls', level='INFO') as logs:
                call()
            record, = [json.loads(entry.getMessage()) for entry in logs.records]
            self.assertGreaterEqual(record.pop('ms'), 0)
            record.pop('time')
            self.assertEqual(record.pop('event'), 'mcp_tool_call')
            return record

        text = '{"echo":["shift"]}'
        self.assertEqual(logged(lambda: self.call('test_echo', {'word': 'shift'})),
                         {'tool': 'test_echo', 'via': 'mcp', 'status': 200, 'chars': len(text)})
        self.assertEqual(logged(lambda: self.client.get('/tools/test_echo?word=shift')),
                         {'tool': 'test_echo', 'via': 'rest', 'status': 200, 'chars': len('{"echo": ["shift"]}')})
        self.assertEqual(logged(lambda: self.call('test_echo', {})),
                         {'tool': 'test_echo', 'via': 'mcp', 'status': 400})
        self.assertEqual(logged(lambda: self.call('secret text')), {'tool': 'unknown', 'via': 'mcp', 'status': 404})


class TestStatelessProtocol(McpTestCase):
    """ Version 2026-07-28: no handshake; every request says what it is in _meta and in headers. """

    VERSION = '2026-07-28'

    def send(self, method, params=None, meta=None, headers=None, without=()):
        """ A request as the specification wants it, with the changes asked for. """

        params = dict(params or {})
        params['_meta'] = {META + 'protocolVersion': self.VERSION, META + 'clientCapabilities': {}, **(meta or {})}
        sent = {'MCP-Protocol-Version': self.VERSION, 'Mcp-Method': method}
        if 'name' in params:
            sent['Mcp-Name'] = params['name']
        sent.update(headers or {})
        for name in without:
            sent.pop(name, None)
            params['_meta'].pop(META + name, None)
        return self.rpc(method, params, headers=sent)

    def assert_error(self, response, status, code):
        self.assertEqual((response.status_code, response.json['error']['code'], response.json['id']), (status, code, 1),
                         response.json)

    def test_discover(self):
        response = self.send('server/discover')
        result = response.json['result']
        self.assertEqual((response.status_code, result['resultType'], result['cacheScope']), (200, 'complete', 'public'))
        self.assertEqual(result['supportedVersions'], list(SUPPORTED_PROTOCOL_VERSIONS))
        self.assertIn('tools', result['capabilities'])
        self.assertIn('Assigned_chem_shift_list_ID', result['instructions'])
        self.assertGreater(result['ttlMs'], 0)
        self.assertEqual(result['_meta'][META + 'serverInfo']['name'], 'bmrb')

    def test_tools(self):
        result = self.send('tools/list').json['result']
        self.assertEqual((result['resultType'], result['cacheScope']), ('complete', 'public'))
        self.assertIn('test_echo', [t['name'] for t in result['tools']])
        result = self.send('tools/call', {'name': 'test_echo', 'arguments': {'word': 'hi'}}).json['result']
        self.assertEqual((result['resultType'], result['structuredContent']), ('complete', {'echo': ['hi']}))
        # A tool's own errors are still results
        result = self.send('tools/call', {'name': 'test_user_error'}).json['result']
        self.assertEqual((result['resultType'], result['isError']), ('complete', True))

    def test_older_clients_get_what_they_did(self):
        self.assertEqual(set(self.rpc('tools/list').json['result']), {'tools'})
        self.assertEqual(self.rpc('server/discover').json['error']['code'], -32601)

    def test_methods_that_are_gone(self):
        for method in ('initialize', 'ping', 'resources/list'):
            self.assert_error(self.send(method), 404, -32601)

    def test_versions(self):
        response = self.send('tools/list', meta={META + 'protocolVersion': '2099-01-01'},
                             headers={'MCP-Protocol-Version': '2099-01-01'})
        self.assert_error(response, 400, -32022)
        self.assertEqual(response.json['error']['data'],
                         {'supported': list(SUPPORTED_PROTOCOL_VERSIONS), 'requested': '2099-01-01'})

    def test_headers_must_match_the_body(self):
        call = ('tools/call', {'name': 'test_echo', 'arguments': {'word': 'hi'}})
        for header, wrong in (('MCP-Protocol-Version', '2025-11-25'), ('Mcp-Method', 'tools/list'), ('Mcp-Name', 'other'),
                              ('Mcp-Name', '=?base64?!!?=')):
            self.assert_error(self.send(*call, headers={header: wrong}), 400, -32020)
            self.assert_error(self.send(*call, without=[header]), 400, -32020)
        encoded = '=?base64?%s?=' % base64.b64encode(b'test_echo').decode()
        self.assertEqual(self.send(*call, headers={'Mcp-Name': encoded}).status_code, 200)

    def test_required_meta(self):
        self.assert_error(self.send('tools/list', without=['clientCapabilities']), 400, -32602)
        self.assert_error(self.send('tools/list', without=['protocolVersion']), 400, -32602)
        # Values of the wrong type are refused, not a crash
        self.assert_error(self.send('tools/list', meta={META + 'protocolVersion': ['2026-07-28']}), 400, -32020)


class TestValidation(unittest.TestCase):

    def test_types(self):
        self.assertEqual(validate(True, {'type': 'integer'}), ['arguments must be of type integer'])
        self.assertEqual(validate(3, {'type': 'number'}), [])
        self.assertEqual(validate(None, {'type': ['string', 'null']}), [])

    def test_nested(self):
        schema = {'type': 'object', 'properties': {
            'atoms': {'type': 'array', 'maxItems': 2, 'items': {'type': 'string', 'pattern': '^[A-Z0-9]+$'}}}}
        self.assertEqual(validate({'atoms': ['HD1', 'hd2', 'HE1']}, schema),
                         ['arguments.atoms must have at most 2 items',
                          'arguments.atoms[1] does not match the pattern ^[A-Z0-9]+$'])

    def test_enum_and_required(self):
        schema = {'type': 'object', 'required': ['database'],
                  'properties': {'database': {'enum': ['macromolecules', 'metabolomics']}}}
        self.assertEqual(validate({}, schema), ['arguments.database is required'])
        self.assertEqual(len(validate({'database': 'other'}, schema)), 1)

    def test_apply_defaults(self):
        self.assertEqual(apply_defaults({'word': 'a'}, ECHO_SCHEMA), {'word': 'a', 'times': 1})
        self.assertEqual(apply_defaults({'word': 'a', 'times': 3}, ECHO_SCHEMA), {'word': 'a', 'times': 3})


@unittest.skipUnless(fakeredis, 'fakeredis is not installed')
class TestCallLimit(McpTestCase):

    def test_limit(self):
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1, 'max_wait': 0}}):
            with database.call_slot():
                with self.assertRaises(database.ServerBusy):
                    with database.call_slot():
                        pass
                # The refused call must not take up a slot
                self.assertEqual(connections._redis.zcard('mcp:active_calls'), 1)
            # Released afterwards
            self.assertEqual(connections._redis.zcard('mcp:active_calls'), 0)
            with database.call_slot():
                pass

    def test_busy_is_a_tool_error(self):
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1, 'max_wait': 0}}):
            with database.call_slot():
                result = self.call('test_echo', {'word': 'a'})['result']
        self.assertTrue(result['isError'])
        self.assertIn('try again', result['content'][0]['text'])

    def test_waits_for_a_slot(self):
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1, 'max_wait': 5}}):
            first = database.call_slot()
            first.__enter__()
            # Released by the third try
            tries = []

            def sleep(seconds):
                tries.append(connections._redis.zcard('mcp:waiting_calls'))
                if len(tries) == 3:
                    first.__exit__(None, None, None)
            with mock.patch('bmrbapi.mcp.database.time.sleep', sleep):
                with database.call_slot():
                    self.assertEqual(connections._redis.zcard('mcp:active_calls'), 1)
            self.assertEqual(tries, [1, 1, 1])
        self.assertEqual(connections._redis.zcard('mcp:active_calls'), 0)
        self.assertEqual(connections._redis.zcard('mcp:waiting_calls'), 0)

    def test_gives_up_waiting(self):
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1, 'max_wait': 0.25}}):
            with database.call_slot():
                started = time.monotonic()
                with self.assertRaises(database.ServerBusy):
                    with database.call_slot():
                        pass
                self.assertGreaterEqual(time.monotonic() - started, 0.25)
                self.assertEqual(connections._redis.zcard('mcp:waiting_calls'), 0)
                self.assertEqual(connections._redis.zcard('mcp:active_calls'), 1)

    def test_only_so_many_wait(self):
        connections._redis.zadd('mcp:waiting_calls', {'another': time.time()})
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1, 'max_waiting_calls': 1}}):
            with database.call_slot(), mock.patch('bmrbapi.mcp.database.time.sleep') as sleep:
                with self.assertRaises(database.ServerBusy):
                    with database.call_slot():
                        pass
                sleep.assert_not_called()

    def test_slots_of_killed_workers_expire(self):
        connections._redis.zadd('mcp:active_calls', {'killed-worker': time.time() - 3600})
        with mock.patch.dict(configuration, {'mcp': {'max_concurrent_calls': 1}}):
            with database.call_slot():
                pass

    def test_redis_down_does_not_block_calls(self):
        with mock.patch.object(connections, '_redis', mock.Mock(pipeline=mock.Mock(
                side_effect=database.redis.ConnectionError('down')))):
            with database.call_slot():
                pass


@unittest.skipUnless(os.environ.get('PGHOST'), 'PGHOST is not set')
class TestReadOnlyCursor(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.postgres_patch = mock.patch.dict(configuration['postgres'], {
            'host': os.environ['PGHOST'], 'port': int(os.environ.get('PGPORT', 5432)),
            'user': os.environ.get('PGUSER', 'postgres'), 'database': os.environ.get('PGDATABASE', 'postgres')})
        cls.postgres_patch.start()
        connections.reset_pools()

    @classmethod
    def tearDownClass(cls):
        connections.reset_pools()
        cls.postgres_patch.stop()

    def test_transaction_settings(self):
        with database.read_only_cursor() as cur:
            cur.execute('SHOW transaction_isolation')
            self.assertEqual(cur.fetchone()['transaction_isolation'], 'repeatable read')
            cur.execute('SHOW transaction_read_only')
            self.assertEqual(cur.fetchone()['transaction_read_only'], 'on')
            cur.execute('SHOW statement_timeout')
            self.assertEqual(cur.fetchone()['statement_timeout'], '%ds' % database.DEFAULT_STATEMENT_TIMEOUT)

    def test_writes_are_refused(self):
        with database.read_only_cursor() as cur:
            with self.assertRaises(psycopg.errors.ReadOnlySqlTransaction):
                cur.execute('CREATE TEMP TABLE mcp_test (id int)')

    def test_timeout(self):
        with mock.patch.dict(configuration, {'mcp': {'statement_timeout': 0.2}}):
            with database.read_only_cursor() as cur:
                with self.assertRaises(psycopg.errors.QueryCanceled):
                    cur.execute('SELECT pg_sleep(2)')

    def test_settings_do_not_leak_to_the_next_user_of_the_connection(self):
        with database.read_only_cursor():
            pass
        with connections.PostgresConnection(real_dict_cursor=True) as cur:
            cur.execute('SHOW transaction_read_only')
            self.assertEqual(cur.fetchone()['transaction_read_only'], 'off')
            cur.execute('SHOW statement_timeout')
            self.assertEqual(cur.fetchone()['statement_timeout'], '0')


if __name__ == '__main__':
    unittest.main()
