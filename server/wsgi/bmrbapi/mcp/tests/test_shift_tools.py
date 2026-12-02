#!/usr/bin/env python3
""" Tests for the chemical shift tools, against a small fixture with known answers.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

Needs a PostgreSQL server where the PG* user may create databases (claude-box: eval "$(pg-tmp)").
The tests create a database of their own, bmrbapi_mcp_tool_tests, and drop it afterwards, so they
never touch the database PGDATABASE names. Skipped when PGHOST is not set.
"""

import contextlib
import os
import unittest
from unittest import mock

import psycopg

from bmrbapi import application
from bmrbapi.mcp.tests.build_test_database import CHEM_SHIFTS, CONVERT_TO_NUMERIC
from bmrbapi.utils import connections
from bmrbapi.utils.configuration import configuration

TEST_DATABASE = 'bmrbapi_mcp_tool_tests'

TABLES = {
    'Atom_chem_shift': ['Entry_ID', 'Entity_ID', 'Entity_assembly_ID', 'Comp_index_ID', 'Comp_ID', 'Atom_ID',
                        'Atom_type', 'Val', 'Val_err', 'Ambiguity_code', 'Assigned_chem_shift_list_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID'],
    'Sample_condition_variable': ['Entry_ID', 'Sample_condition_list_ID', 'Type', 'Val', 'Val_units'],
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_state'],
    'Experiment': ['Entry_ID', 'ID', 'Name', 'NMR_spectrometer_ID'],
    'NMR_spectrometer': ['Entry_ID', 'ID', 'Field_strength', 'Manufacturer', 'Model'],
}

ROWS = {
    'Assigned_chem_shift_list': [
        ('101', '1', '1'),
        ('102', '1', '1'),
        ('103', '1', '1'),
        ('103', '2', '2'),
    ],
    'Sample_condition_variable': [
        # 25 °C -> 298.15 K
        ('101', '1', 'pH', '7.0', 'pH'), ('101', '1', 'temperature', '25', 'C'),
        # A unit inside the value, in lower case
        ('102', '1', 'pH', '4.5', 'pH'), ('102', '1', 'temperature', '298k', 'K'),
        # Recorded in K, but almost certainly °C: kept, and flagged
        ('103', '1', 'pH', '6.0', 'pH'), ('103', '1', 'temperature', '25', 'K'),
        ('103', '2', 'pH', '6.0', 'pH'), ('103', '2', 'temperature', '310', 'K'),
    ],
    # Entry 102 links no experiments to its shift list
    'Chem_shift_experiment': [
        ('101', '1', '1', 'isotropic'), ('101', '1', '2', 'isotropic'),
        ('103', '1', '1', 'isotropic'), ('103', '2', '1', 'isotropic'),
    ],
    'Experiment': [
        ('101', '1', '2D 1H-15N HSQC', '1'), ('101', '2', '3D HNCO', '2'),
        ('103', '1', '2D 1H-15N HSQC', '1'),
    ],
    'NMR_spectrometer': [
        ('101', '1', '600 MHz', 'Bruker', 'Avance'), ('101', '2', '18.8 T', 'Bruker', 'Avance'),
        ('102', '1', '800MHz', 'Varian', 'Inova'),
        ('103', '1', '600, 800', 'Bruker', 'Avance'),
    ],
    'Atom_chem_shift': [
        # PHE 10: both ring sides assigned the same value (ambiguity 3)
        ('101', '1', '1', '10', 'PHE', 'HD1', 'H', '7.10', '0.01', '3', '1'),
        ('101', '1', '1', '10', 'PHE', 'HD2', 'H', '7.10', '0.01', '3', '1'),
        # TYR 20: distinct values, 0.10 ppm apart
        ('101', '1', '1', '20', 'TYR', 'HD1', 'H', '6.90', '0.01', '1', '1'),
        ('101', '1', '1', '20', 'TYR', 'HD2', 'H', '6.80', '0.01', '1', '1'),
        # TYR 21: only one side assigned
        ('101', '1', '1', '21', 'TYR', 'HD1', 'H', '6.95', '0.01', '3', '1'),
        # PHE 30: HE1 deposited twice with the same value -> counted once
        ('101', '1', '1', '30', 'PHE', 'HE1', 'H', '7.30', '0.01', '1', '1'),
        ('101', '1', '1', '30', 'PHE', 'HE1', 'H', '7.30', '0.01', '1', '1'),
        ('101', '1', '1', '30', 'PHE', 'HE2', 'H', '7.20', '0.01', '1', '1'),
        # PHE 31: HE1 deposited twice with different values -> left out
        ('101', '1', '1', '31', 'PHE', 'HE1', 'H', '7.30', '0.01', '1', '1'),
        ('101', '1', '1', '31', 'PHE', 'HE1', 'H', '7.40', '0.01', '1', '1'),
        ('101', '1', '1', '31', 'PHE', 'HE2', 'H', '7.25', '0.01', '1', '1'),
        ('101', '1', '1', '10', 'PHE', 'CA', 'C', '58.0', '0.1', '1', '1'),
        ('102', '1', '1', '5', 'GLY', 'CA', 'C', '45.0', '0.1', '1', '1'),
        ('102', '1', '1', '6', 'ALA', 'CA', 'C', '52.0', '0.1', None, '1'),
        ('103', '1', '1', '7', 'ALA', 'CA', 'C', '53.0', '0.1', '1', '1'),
        ('103', '1', '1', '7', 'ALA', 'CA', 'C', '53.2', '0.1', '1', '2'),
    ],
}


@unittest.skipUnless(os.environ.get('PGHOST'), 'PGHOST is not set')
class ShiftToolTests(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        with psycopg.connect(autocommit=True) as conn:
            conn.execute('DROP DATABASE IF EXISTS %s' % TEST_DATABASE)
            conn.execute("CREATE DATABASE %s ENCODING 'UTF8' TEMPLATE template0" % TEST_DATABASE)
        with psycopg.connect(dbname=TEST_DATABASE) as conn:
            conn.execute('CREATE SCHEMA macromolecules')
            conn.execute('CREATE SCHEMA web')
            conn.execute(CONVERT_TO_NUMERIC)
            for table, columns in TABLES.items():
                conn.execute('CREATE TABLE macromolecules."%s" (%s)' % (table, ', '.join('"%s" text' % c for c in columns)))
                placeholders = ', '.join(['%s'] * len(columns))
                with conn.cursor() as cur:
                    cur.executemany('INSERT INTO macromolecules."%s" VALUES (%s)' % (table, placeholders),
                                    ROWS.get(table, []))
            # The view the shift tools read, built as dbloader builds it
            conn.execute('CREATE EXTENSION IF NOT EXISTS pg_trgm SCHEMA public')
            conn.execute(CHEM_SHIFTS)

        cls.patches = [
            mock.patch.dict(configuration['postgres'], {
                'host': os.environ['PGHOST'], 'port': int(os.environ.get('PGPORT', 5432)),
                'user': os.environ.get('PGUSER', 'postgres'), 'database': TEST_DATABASE}),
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
            conn.execute('DROP DATABASE IF EXISTS %s' % TEST_DATABASE)

    def call(self, name, arguments):
        response = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/call',
                                                  'params': {'name': name, 'arguments': arguments}})
        result = response.json['result']
        self.assertFalse(result['isError'], result['content'][0]['text'])
        return result['structuredContent']

    def error(self, name, arguments):
        response = self.client.post('/mcp', json={'jsonrpc': '2.0', 'id': 1, 'method': 'tools/call',
                                                  'params': {'name': name, 'arguments': arguments}})
        result = response.json['result']
        self.assertTrue(result['isError'])
        return result['content'][0]['text']

    # get_experimental_conditions

    def test_conditions(self):
        lists = {(s['entry_id'], s['assigned_chem_shift_list_id']): s for s in
                 self.call('get_experimental_conditions', {'entry_ids': ['101', '102', '103']})['shift_lists']}
        self.assertEqual(len(lists), 4)

        first = lists[('101', 1)]
        self.assertEqual((first['ph'], first['temperature_k'], first['temperature_raw']), (7.0, 298.15, '25 C'))
        # 600 MHz, and 18.8 T converted to the 1H frequency
        self.assertEqual(first['field_strengths_mhz'], [600, 800])
        self.assertEqual((first['field_strength_source'], first['experiment_count']), ('shift list experiments', 2))

        # No linked experiments: falls back to the entry's spectrometers, and says so
        second = lists[('102', 1)]
        self.assertEqual((second['temperature_k'], second['field_strengths_mhz']), (298, [800]))
        self.assertEqual(second['field_strength_source'], 'all spectrometers in the entry')

        # "600, 800" can't be attributed to one experiment
        flagged = lists[('103', 1)]
        self.assertEqual((flagged['temperature_k'], flagged['field_strengths_mhz']), (25, []))
        self.assertIn('probably °C', flagged['temperature_flag'])
        self.assertIsNone(lists[('103', 2)]['temperature_flag'])

    def test_conditions_for_specific_lists(self):
        result = self.call('get_experimental_conditions', {
            # As returned by get_shift_records (an integer), or as a string
            'shift_lists': [{'entry_id': '103', 'assigned_chem_shift_list_id': 2},
                            {'entry_id': '103', 'assigned_chem_shift_list_id': '9'}],
            'include_experiments': True})
        self.assertEqual([(s['entry_id'], s['assigned_chem_shift_list_id']) for s in result['shift_lists']],
                         [('103', 2)])
        self.assertEqual(result['shift_lists_not_found'], [{'entry_id': '103', 'assigned_chem_shift_list_id': 9}])
        self.assertEqual(result['shift_lists'][0]['experiments'][0]['name'], '2D 1H-15N HSQC')
        self.assertEqual(result['provenance']['snapshot']['entries_loaded_at'], '2026-11-19T00:00:00+00:00')

    # get_shift_records

    def test_records_wildcards_and_conditions(self):
        result = self.call('get_shift_records', {'residue_types': ['tyr'], 'atom_names': ['HD*']})
        self.assertEqual(result['summary']['matching_records'], 3)
        self.assertEqual(result['summary']['matched_atom_names'],
                         [{'comp_id': 'TYR', 'atom_id': 'HD1', 'records': 2},
                          {'comp_id': 'TYR', 'atom_id': 'HD2', 'records': 1}])
        record = result['records'][0]
        self.assertEqual((record['comp_index_id'], record['atom_id'], record['value'], record['ambiguity_code']),
                         (20, 'HD1', 6.9, 1))
        # Entry 101's temperature was deposited in °C, which web.chem_shifts leaves out
        self.assertEqual((record['ph'], record['temperature_k'], record['field_strengths_mhz']), (7.0, None, [600, 800]))

    def test_records_condition_filters(self):
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'ph_range': [4, 6.5]})
        self.assertEqual([(r['entry_id'], r['comp_index_id']) for r in result['records']],
                         [('102', 5), ('102', 6), ('103', 7), ('103', 7)])
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'field_strength_range_mhz': [790, 810]})
        self.assertEqual({r['entry_id'] for r in result['records']}, {'101', '102'})
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'field_strength_range_mhz': [790, 810],
                                                 'require_linked_experiments': True})
        self.assertEqual({r['entry_id'] for r in result['records']}, {'101'})

    def test_records_paging(self):
        first = self.call('get_shift_records', {'atom_names': ['CA'], 'limit': 3})
        self.assertEqual((first['returned'], first['truncated'], first['next_offset']), (3, True, 3))
        rest = self.call('get_shift_records', {'atom_names': ['CA'], 'limit': 3, 'offset': 3})
        self.assertEqual((rest['returned'], rest['truncated'], rest['next_offset']), (2, False, None))
        self.assertEqual(len({(r['entry_id'], r['comp_index_id'], r['assigned_chem_shift_list_id'])
                              for r in first['records'] + rest['records']}), 5)

    def test_records_need_a_filter(self):
        self.assertIn('at least one of', self.error('get_shift_records', {'atom_types': ['H']}))

    # aggregate_shifts

    def test_pairs(self):
        result = self.call('aggregate_shifts', {'residue_types': ['PHE', 'TYR'],
                                                'pairs': [['HD1', 'HD2'], ['HE1', 'HE2']], 'group_by': []})
        groups = {g['pair']: g for g in result['groups']}

        delta = groups['HD1/HD2']
        # PHE 10 (identical) and TYR 20 (0.10 apart); TYR 21 has only HD1
        self.assertEqual((delta['residues_with_both'], delta['identical'], delta['different']), (2, 1, 1))
        self.assertEqual((delta['residues_with_only_first'], delta['residues_with_only_second']), (1, 0))
        self.assertEqual((delta['max_abs_difference'], delta['mean_abs_difference']), (0.1, 0.05))
        self.assertEqual(delta['by_ambiguity_code'], {'1/1': 1, '3/3': 1})

        epsilon = groups['HE1/HE2']
        # PHE 30's duplicate HE1 is merged; PHE 31's conflicting HE1 removes the residue
        self.assertEqual((epsilon['residues_with_both'], epsilon['residues_excluded_for_conflicts']), (1, 1))
        self.assertEqual(epsilon['max_abs_difference'], 0.1)

    def test_pairs_tolerance_and_grouping(self):
        result = self.call('aggregate_shifts', {'pairs': [['HD1', 'HD2']], 'group_by': ['residue_type'],
                                                'identical_tolerance_ppm': 0.1})
        self.assertEqual({g['residue_type']: g['identical'] for g in result['groups']}, {'PHE': 1, 'TYR': 1})

    def test_distribution(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['residue_type']})
        groups = {g['residue_type']: g for g in result['groups']}
        # Entry 103 has ALA 7 in two shift lists: two atoms
        self.assertEqual((groups['ALA']['atoms'], groups['ALA']['shift_lists'], groups['ALA']['entries']), (3, 3, 2))
        self.assertEqual((groups['ALA']['min'], groups['ALA']['max'], groups['ALA']['median']), (52.0, 53.2, 53.0))
        self.assertEqual(groups['ALA']['by_ambiguity_code'], {'1': 2, 'none': 1})
        self.assertEqual(result['groups'][0]['residue_type'], 'ALA')

    def test_distribution_by_conditions(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['field_strength']})
        self.assertEqual({tuple(g['field_strengths_mhz'] or ()): g['atoms'] for g in result['groups']},
                         {(600, 800): 1, (800,): 2, (): 2})
        # Only 103's second list: 101 (in °C) and 102 ("298k") have no temperature in web.chem_shifts,
        #  and 103's first list is at "25 K"
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature'],
                                                'temperature_range_k': [290, 320]})
        self.assertEqual({g['temperature_k']: g['atoms'] for g in result['groups']}, {310: 1})
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature']})
        self.assertEqual({g['temperature_k']: g['atoms'] for g in result['groups']}, {None: 3, 25: 1, 310: 1})

    def test_mode_must_be_clear(self):
        self.assertIn('either', self.error('aggregate_shifts', {'atom_names': ['CA'], 'pairs': [['HD1', 'HD2']]}))
        self.assertIn('either', self.error('aggregate_shifts', {'residue_types': ['PHE']}))


if __name__ == '__main__':
    unittest.main()
