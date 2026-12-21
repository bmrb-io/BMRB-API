""" A base class for tool tests that run against a small fixture database with known answers.

Needs a PostgreSQL server where the PG* user may create databases (claude-box: eval "$(pg-tmp)").
Each test class creates a database of its own and drops it afterwards, so the tests never touch the
database PGDATABASE names. Skipped when PGHOST is not set.
"""

import contextlib
import os
import unittest
from unittest import mock

import psycopg

from bmrbapi import application
from bmrbapi.mcp.tests.build_test_database import AROMATIC_RING_PAIRS, CHEM_SHIFTS, CONVERT_TO_NUMERIC, MAPPING_TABLES
from bmrbapi.utils import connections
from bmrbapi.utils.configuration import configuration

SAMPLE_COLUMNS = {
    'Entry': ['ID', 'Experimental_method_subtype'], 'Entity': ['Entry_ID', 'ID', 'Paramagnetic'],
    'Entity_assembly': ['Entry_ID', 'ID', 'Physical_state'], 'Assembly': ['Entry_ID', 'ID', 'Paramagnetic'],
    'Sample': ['Entry_ID', 'ID', 'Type'], 'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Sample_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID'],
}


@unittest.skipUnless(os.environ.get('PGHOST'), 'PGHOST is not set')
class FixtureTestCase(unittest.TestCase):
    """ Subclasses set DATABASE, and TABLES ({table: [columns]}) and ROWS ({table: [tuples]}) for the
    macromolecules schema. Every column is text, as dbloader loads that archive. web.chem_shifts,
    web.aromatic_ring_pairs (when the shift list and sample condition tables are there too),
    web.pdb_link and web.uniprot_mappings are built too; WEB_ROWS fills the last two. """

    DATABASE = None
    TABLES = {}
    ROWS = {}
    WEB_ROWS = {}

    @classmethod
    def setUpClass(cls):
        with psycopg.connect(autocommit=True) as conn:
            conn.execute('DROP DATABASE IF EXISTS %s' % cls.DATABASE)
            conn.execute("CREATE DATABASE %s ENCODING 'UTF8' TEMPLATE template0" % cls.DATABASE)
        with psycopg.connect(dbname=cls.DATABASE) as conn:
            conn.execute('CREATE SCHEMA macromolecules')
            conn.execute('CREATE SCHEMA web')
            conn.execute(CONVERT_TO_NUMERIC)
            for table, columns in cls.TABLES.items():
                conn.execute('CREATE TABLE macromolecules."%s" (%s)' % (table, ', '.join('"%s" text' % c for c in columns)))
                with conn.cursor() as cur:
                    cur.executemany('INSERT INTO macromolecules."%s" VALUES (%s)' % (table, ', '.join(['%s'] * len(columns))),
                                    cls.ROWS.get(table, []))
            # Read for what kind of sample a shift list is from; empty unless the test fills them
            for table, columns in SAMPLE_COLUMNS.items():
                conn.execute('CREATE TABLE IF NOT EXISTS macromolecules."%s" ()' % table)
                for column in columns:
                    conn.execute('ALTER TABLE macromolecules."%s" ADD COLUMN IF NOT EXISTS "%s" text' % (table, column))
            # Built as dbloader builds them
            conn.execute('CREATE EXTENSION IF NOT EXISTS pg_trgm SCHEMA public')
            if 'Atom_chem_shift' in cls.TABLES:
                conn.execute(CHEM_SHIFTS)
                if {'Assigned_chem_shift_list', 'Sample_condition_variable'} <= set(cls.TABLES):
                    conn.execute(AROMATIC_RING_PAIRS)
            conn.execute(MAPPING_TABLES)
            with conn.cursor() as cur:
                cur.executemany('INSERT INTO web.pdb_link (bmrb_id, pdb_id) VALUES (%s, %s)',
                                cls.WEB_ROWS.get('pdb_link', []))
                cur.executemany('INSERT INTO web.uniprot_mappings (bmrb_id, entity_id, link_type, uniprot_id) '
                                'VALUES (%s, %s, %s, %s)', cls.WEB_ROWS.get('uniprot_mappings', []))

        cls.patches = [
            mock.patch.dict(configuration['postgres'], {
                'host': os.environ['PGHOST'], 'port': int(os.environ.get('PGPORT', 5432)),
                'user': os.environ.get('PGUSER', 'postgres'), 'database': cls.DATABASE}),
            # No Redis needed: the call limit and the snapshot time are tested elsewhere
            mock.patch('bmrbapi.mcp.server.call_slot', contextlib.nullcontext),
            mock.patch('bmrbapi.mcp.provenance._entries_loaded', return_value='2026-11-19T00:00:00+00:00'),
        ]
        for patch in cls.patches:
            patch.start()
        connections.reset_pools()
        cls.client = application.test_client()

    @classmethod
    def tearDownClass(cls):
        connections.reset_pools()
        for patch in cls.patches:
            patch.stop()
        with psycopg.connect(autocommit=True) as conn:
            conn.execute('DROP DATABASE IF EXISTS %s' % cls.DATABASE)

    def _call(self, name, arguments):
        response = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/call',
                                                  'params': {'name': name, 'arguments': arguments}})
        return response.json['result']

    def call(self, name, arguments):
        result = self._call(name, arguments)
        self.assertFalse(result['isError'], result['content'][0]['text'])
        return result['structuredContent']

    @staticmethod
    def records(result):
        """ The columns and rows of a result, as a dict per row. """

        return [dict(zip(result['columns'], row)) for row in result['rows']]

    def error(self, name, arguments):
        result = self._call(name, arguments)
        self.assertTrue(result['isError'])
        return result['content'][0]['text']
