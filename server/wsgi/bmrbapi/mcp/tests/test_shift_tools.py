#!/usr/bin/env python3
""" Tests for the chemical shift tools, against a small fixture with known answers.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what they need.
"""

import unittest

from bmrbapi.mcp.tests.fixture import FixtureTestCase

TABLES = {
    'Atom_chem_shift': ['Entry_ID', 'Entity_ID', 'Entity_assembly_ID', 'Comp_index_ID', 'Comp_ID', 'Atom_ID',
                        'Atom_type', 'Val', 'Val_err', 'Ambiguity_code', 'Assigned_chem_shift_list_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID'],
    'Sample_condition_variable': ['Entry_ID', 'Sample_condition_list_ID', 'Type', 'Val', 'Val_units'],
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_state', 'Sample_ID'],
    'Sample': ['Entry_ID', 'ID', 'Solvent_system'],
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
        ('101', '1', '1', 'isotropic', '1'), ('101', '1', '2', 'isotropic', '1'),
        ('103', '1', '1', 'isotropic', '1'), ('103', '2', '1', 'isotropic', '1'),
    ],
    # In H2O: the pH is used as deposited (the pH conversion is tested in test_ph.py)
    'Sample': [('101', '1', '90% H2O/10% D2O'), ('103', '1', '95% H2O/5% D2O')],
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


class ShiftToolTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_shift_tool_tests'
    TABLES = TABLES
    ROWS = ROWS

    # get_experimental_conditions

    def test_conditions(self):
        lists = {(s['entry_id'], s['assigned_chem_shift_list_id']): s for s in
                 self.call('get_experimental_conditions', {'entry_ids': ['101', '102', '103']})['shift_lists']}
        self.assertEqual(len(lists), 4)

        first = lists[('101', 1)]
        self.assertEqual((first['ph'], first['temperature_k'], first['temperature_raw']), (7.0, 298.15, '25 C'))
        self.assertEqual((first['ph_deposited'], first['ph_scale'], first['ph_conversion']), (7.0, 'pH', 'as deposited'))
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
        record = self.records(result)[0]
        self.assertEqual((record['comp_index_id'], record['atom_id'], record['value'], record['ambiguity_code']),
                         (20, 'HD1', 6.9, 1))
        # Entry 101's temperature was deposited in °C
        self.assertEqual((record['ph'], record['temperature_k'], record['field_strengths_mhz']), (7.0, 298.15, [600, 800]))

    def test_records_condition_filters(self):
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'ph_range': [4, 6.5]})
        self.assertEqual([(r['entry_id'], r['comp_index_id']) for r in self.records(result)],
                         [('102', 5), ('102', 6), ('103', 7), ('103', 7)])
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'field_strength_range_mhz': [790, 810]})
        self.assertEqual({r['entry_id'] for r in self.records(result)}, {'101', '102'})
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'field_strength_range_mhz': [790, 810],
                                                 'require_linked_experiments': True})
        self.assertEqual({r['entry_id'] for r in self.records(result)}, {'101'})

    def test_records_paging(self):
        first = self.call('get_shift_records', {'atom_names': ['CA'], 'limit': 3})
        self.assertEqual((first['returned'], first['truncated'], first['next_offset']), (3, True, 3))
        rest = self.call('get_shift_records', {'atom_names': ['CA'], 'limit': 3, 'offset': 3})
        self.assertEqual((rest['returned'], rest['truncated'], rest['next_offset']), (2, False, None))
        self.assertEqual(len({(r['entry_id'], r['comp_index_id'], r['assigned_chem_shift_list_id'])
                              for r in self.records(first) + self.records(rest)}), 5)

    def test_records_need_a_filter(self):
        self.assertIn('at least one of', self.error('get_shift_records', {'atom_types': ['H']}))

    # aggregate_shifts

    def test_pairs(self):
        result = self.call('aggregate_shifts', {'residue_types': ['PHE', 'TYR'],
                                                'pairs': [['HD1', 'HD2'], ['HE1', 'HE2']], 'group_by': []})
        groups = {g['pair']: g for g in self.records(result)}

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
        self.assertEqual({g['residue_type']: g['identical'] for g in self.records(result)}, {'PHE': 1, 'TYR': 1})

    def test_pairs_with_the_default_grouping(self):
        result = self.call('aggregate_shifts', {'pairs': [['HD1', 'HD2']]})
        self.assertEqual({(g['pair'], g['residue_type']) for g in self.records(result)},
                         {('HD1/HD2', 'PHE'), ('HD1/HD2', 'TYR')})
        self.assertIn('pair mode', self.error('aggregate_shifts', {'pairs': [['HD1', 'HD2']],
                                                                   'group_by': ['ambiguity_code']}))

    def test_distribution_by_ambiguity_code(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'residue_types': ['ALA'],
                                                'group_by': ['ambiguity_code']})
        self.assertEqual({g['ambiguity_code']: g['atoms'] for g in self.records(result)}, {1: 2, None: 1})

    def test_distribution(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['residue_type']})
        groups = {g['residue_type']: g for g in self.records(result)}
        # Entry 103 has ALA 7 in two shift lists: two atoms
        self.assertEqual((groups['ALA']['atoms'], groups['ALA']['shift_lists'], groups['ALA']['entries']), (3, 3, 2))
        self.assertEqual((groups['ALA']['min'], groups['ALA']['max'], groups['ALA']['median']), (52.0, 53.2, 53.0))
        # Of 52.0, 53.0 and 53.2, interpolated
        self.assertEqual([groups['ALA'][name] for name in ('p05', 'p25', 'p75', 'p95')], [52.1, 52.5, 53.1, 53.18])
        self.assertNotIn('percentiles', groups['ALA'])
        self.assertEqual(groups['ALA']['by_ambiguity_code'], {'1': 2, 'none': 1})
        self.assertEqual(self.records(result)[0]['residue_type'], 'ALA')

    def test_distribution_by_conditions(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['field_strength']})
        self.assertEqual({tuple(g['field_strengths_mhz'] or ()): g['atoms'] for g in self.records(result)},
                         {(600, 800): 1, (800,): 2, (): 2})
        # Bins of 5 K from 0 °C. 101 (25 °C = 298.15 K, on an edge) and 102 ("298k") share the 25-30 °C bin;
        #  103's second list (310 K) is in 35-40 °C; its first, at "25 K", is outside the range
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature'],
                                                'temperature_range_k': [290, 320]})
        self.assertEqual({(g['temperature_c_from'], g['temperature_c_to']): g['atoms'] for g in self.records(result)},
                         {(25, 30): 3, (35, 40): 1})
        self.assertEqual({(g['temperature_k_from'], g['temperature_k_to']) for g in self.records(result)},
                         {(298.15, 303.15), (308.15, 313.15)})
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature']})
        self.assertEqual({g['temperature_k_from']: g['atoms'] for g in self.records(result)},
                         {298.15: 3, 23.15: 1, 308.15: 1})
        # Bins of 10 K from 0 K instead: 290-300 K and 310-320 K
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['temperature'],
                                                'temperature_range_k': [290, 320], 'temperature_bin_k': 10,
                                                'temperature_bin_origin_k': 0})
        self.assertEqual({g['temperature_k_from']: g['atoms'] for g in self.records(result)}, {290: 3, 310: 1})

    def test_mode_must_be_clear(self):
        self.assertIn('either', self.error('aggregate_shifts', {'atom_names': ['CA'], 'pairs': [['HD1', 'HD2']]}))
        self.assertIn('either', self.error('aggregate_shifts', {'residue_types': ['PHE']}))


if __name__ == '__main__':
    unittest.main()
