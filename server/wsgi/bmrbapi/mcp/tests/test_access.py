""" Endpoints that aren't public yet: local addresses, or another of our services with its key. """

import unittest
from unittest import mock

from flask import Flask, jsonify

from bmrbapi.exceptions import RequestException
from bmrbapi.utils.configuration import configuration
from bmrbapi.utils.decorators import API_KEY_HEADER, require_local_or_key

KEYS = {'internal-api-keys': {'reboxitory': 'a-long-random-key', 'other': 'another-key'}}


def _app() -> Flask:
    app = Flask(__name__)

    @app.route('/internal')
    @require_local_or_key('reboxitory')
    def internal():
        return jsonify({'ok': True})

    @app.errorhandler(RequestException)
    def refused(error):
        return jsonify({'error': str(error)}), error.status_code

    return app


class ServiceKeyTest(unittest.TestCase):

    def setUp(self):
        self.client = _app().test_client()

    def get(self, address: str, key: str = None):
        headers = {API_KEY_HEADER: key} if key is not None else {}
        return self.client.get('/internal', headers=headers, environ_overrides={'REMOTE_ADDR': address}).status_code

    def test_local_addresses_need_no_key(self):
        with mock.patch.dict(configuration, KEYS):
            self.assertEqual(self.get('127.0.0.1'), 200)

    def test_elsewhere_needs_the_services_key(self):
        with mock.patch.dict(configuration, KEYS):
            self.assertEqual(self.get('203.0.113.9', 'a-long-random-key'), 200)
            self.assertEqual(self.get('203.0.113.9'), 401)
            self.assertEqual(self.get('203.0.113.9', ''), 401)
            self.assertEqual(self.get('203.0.113.9', 'a-long-random-ke'), 401)
            # Another service's key doesn't open this endpoint
            self.assertEqual(self.get('203.0.113.9', 'another-key'), 401)

    def test_no_keys_configured(self):
        with mock.patch.dict(configuration, {'internal-api-keys': {}}):
            self.assertEqual(self.get('203.0.113.9', ''), 401)
            self.assertEqual(self.get('203.0.113.9', 'a-long-random-key'), 401)
        with mock.patch.dict(configuration):
            configuration.pop('internal-api-keys', None)
            self.assertEqual(self.get('203.0.113.9', 'a-long-random-key'), 401)
