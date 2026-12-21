#!/usr/bin/env python3
""" Tests for aromatic_ring_flip_stats and web.aromatic_ring_pairs, against a small fixture with known answers.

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
    # Read for the pH conversion (none here, so the pH is as deposited)
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_state', 'Sample_ID'],
    'Sample': ['Entry_ID', 'ID', 'Solvent_system'],
}


def shift(entry, shift_list, index, comp, atom, value, code='1'):
    return entry, '1', '1', str(index), comp, atom, atom[0], value, None, code, shift_list


ROWS = {
    'Assigned_chem_shift_list': [('201', '1', '1'), ('201', '2', '2'), ('202', '1', '1')],
    'Sample_condition_variable': [
        ('201', '1', 'pH', '6.5', 'pH'), ('201', '1', 'temperature', '10', 'C'),  # 283.15 K
        ('201', '2', 'pH', '7.0', 'pH'), ('201', '2', 'temperature', '25', 'C'),  # 298.15 K
        ('202', '1', 'temperature', '298', 'K'),
    ],
    'Atom_chem_shift': [
        # Entry 201, list 1 (10 °C), which assigns ring 1H and 13C
        # PHE 5: 1H sides split, 13C sides equal -> slow with require "any", fast with "all"; mixed
        shift('201', '1', 5, 'PHE', 'HD1', '7.10', '3'), shift('201', '1', 5, 'PHE', 'HD2', '6.80', '3'),
        shift('201', '1', 5, 'PHE', 'CD1', '131.0', '3'), shift('201', '1', 5, 'PHE', 'CD2', '131.0', '3'),
        # TYR 6: everything equal -> fast
        shift('201', '1', 6, 'TYR', 'HD1', '7.00', '3'), shift('201', '1', 6, 'TYR', 'HD2', '7.00', '3'),
        shift('201', '1', 6, 'TYR', 'HE1', '6.70', '3'), shift('201', '1', 6, 'TYR', 'HE2', '6.70', '3'),
        shift('201', '1', 6, 'TYR', 'CD1', '132.5', '3'), shift('201', '1', 6, 'TYR', 'CD2', '132.5', '3'),
        # PHE 7: one atom per pair -> one_value_only
        shift('201', '1', 7, 'PHE', 'HD1', '7.20', '3'), shift('201', '1', 7, 'PHE', 'CD1', '131.5', '3'),
        # TYR 8: no ring shifts -> not_reported
        shift('201', '1', 8, 'TYR', 'HA', '4.50'),
        # PHE 9: 0.01 ppm apart -> equal (fast) at the default 0.02 ppm, split below it
        shift('201', '1', 9, 'PHE', 'HD1', '7.30'), shift('201', '1', 9, 'PHE', 'HD2', '7.31'),
        # TYR 10: HE1 deposited twice with different values -> conflicting; the HD pair is equal
        shift('201', '1', 10, 'TYR', 'HE1', '6.80'), shift('201', '1', 10, 'TYR', 'HE1', '6.90'),
        shift('201', '1', 10, 'TYR', 'HE2', '6.60'),
        shift('201', '1', 10, 'TYR', 'HD1', '7.00'), shift('201', '1', 10, 'TYR', 'HD2', '7.00'),
        # Entry 201, list 2 (25 °C), with no ring 13C
        shift('201', '2', 5, 'PHE', 'HD1', '7.00', '3'), shift('201', '2', 5, 'PHE', 'HD2', '7.00', '3'),
        shift('201', '2', 6, 'TYR', 'HD1', '7.00'), shift('201', '2', 6, 'TYR', 'HD2', '6.90'),
        # Entry 202 (298 K, no pH): PHE 3 split, TYR 4 without ring shifts; no 13C
        shift('202', '1', 3, 'PHE', 'HD1', '7.10', None), shift('202', '1', 3, 'PHE', 'HD2', '6.90', None),
        shift('202', '1', 4, 'TYR', 'CA', '58.0'),
    ],
}

ZERO = {'slow': 0, 'fast': 0, 'one_value_only': 0, 'not_reported': 0, 'conflicting': 0, 'not_measured': 0}


class RingFlipToolTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_ring_flip_tool_tests'
    TABLES = TABLES
    ROWS = ROWS

    def counts(self, arguments: dict) -> dict:
        totals = self.call('aromatic_ring_flip_stats', dict({'group_by': []}, **arguments))['totals']
        return {name: totals[name] for name in ZERO}

    def test_defaults(self):
        result = self.call('aromatic_ring_flip_stats', {})
        totals = result['totals']
        self.assertEqual({name: totals[name] for name in ZERO},
                         {'slow': 3, 'fast': 3, 'one_value_only': 1, 'not_reported': 2, 'conflicting': 1,
                          'not_measured': 0})
        self.assertEqual((totals['rings'], totals['mixed'], totals['entries'], totals['distinct_residues']),
                         (10, 1, 2, 8))
        self.assertEqual(totals['fraction_slow'], 0.5)
        by_residue = {g['residue_type']: g for g in result['groups']}
        self.assertEqual((by_residue['PHE']['slow'], by_residue['PHE']['fast']), (2, 2))
        self.assertEqual((by_residue['TYR']['slow'], by_residue['TYR']['fast']), (1, 1))
        self.assertIn('provenance', result)

    def test_temperature_split(self):
        groups = {g['temperature_split']: g for g in self.call('aromatic_ring_flip_stats', {
            'group_by': ['temperature_split']})['groups']}
        self.assertEqual(set(groups), {'below', 'at_or_above'})
        self.assertEqual((groups['below']['rings'], groups['below']['slow'], groups['below']['fast']), (6, 1, 2))
        self.assertEqual(groups['below']['fraction_slow'], 0.3333)
        self.assertEqual((groups['at_or_above']['slow'], groups['at_or_above']['fast']), (2, 1))
        # A threshold below every list puts them all at or above it
        groups = self.call('aromatic_ring_flip_stats', {'group_by': ['temperature_split'],
                                                        'temperature_split_k': 270})['groups']
        self.assertEqual([(g['temperature_split'], g['rings']) for g in groups], [('at_or_above', 10)])

    def test_temperature_bins(self):
        # The question as asked: rings per decade of temperature in °C
        groups = self.call('aromatic_ring_flip_stats', {'group_by': ['temperature'], 'temperature_bin_k': 10})['groups']
        self.assertEqual({(g['temperature_c_from'], g['temperature_c_to']): g['rings'] for g in groups},
                         {(10, 20): 6, (20, 30): 4})
        # 5 K bins: 25 °C (298.15 K, on the edge) and 298 K both fall in 25-30 °C, not either side of it
        groups = self.call('aromatic_ring_flip_stats', {'group_by': ['temperature']})['groups']
        self.assertEqual({(g['temperature_c_from'], g['temperature_c_to']): g['rings'] for g in groups},
                         {(10, 15): 6, (25, 30): 4})
        self.assertIn('lower edge', ' '.join(self.call('aromatic_ring_flip_stats', {
            'group_by': ['temperature']})['provenance']['notes']))

    def test_criteria(self):
        # Every two-valued pair must be split: PHE 5 at 10 °C (equal 13C) becomes fast
        self.assertEqual(self.counts({'require': 'all'}), dict(ZERO, slow=2, fast=4, one_value_only=1,
                                                               not_reported=2, conflicting=1))
        # A smaller 1H threshold makes PHE 9 (0.01 ppm) slow
        self.assertEqual(self.counts({'min_difference_h_ppm': 0.005})['slow'], 4)
        # One value per pair counted as fast
        totals = self.call('aromatic_ring_flip_stats', {'single_value': 'fast', 'group_by': []})['totals']
        self.assertEqual((totals['fast'], totals['one_value_only'], totals['fast_from_single_value']), (4, 0, 1))

    def test_nuclei_and_not_measured(self):
        # 13C only: list 201/2 and entry 202 assign no ring 13C at all
        self.assertEqual(self.counts({'nuclei': ['C']}), dict(ZERO, fast=2, one_value_only=1, not_reported=3,
                                                              not_measured=4))

    def test_filters(self):
        self.assertEqual(self.counts({'entry_ids': ['202']}), dict(ZERO, slow=1, not_reported=1))
        self.assertEqual(self.counts({'temperature_range_k': [280, 290]})['slow'], 1)
        self.assertEqual(self.counts({'ph_range': [6.9, 7.1]}), dict(ZERO, slow=1, fast=1))
        self.assertEqual(self.counts({'residues': ['TYR'], 'positions': ['epsilon'], 'nuclei': ['H']}),
                         dict(ZERO, fast=1, not_reported=3, conflicting=1))
        self.assertIn('min <= max', self.error('aromatic_ring_flip_stats', {'ph_range': [8, 6]}))

    def test_ambiguity_codes(self):
        # Code 3 only: the code-1 and code-less values count as not deposited
        self.assertEqual(self.counts({'entry_ids': ['201'], 'ambiguity_codes': [3],
                                      'include_missing_ambiguity_code': False}),
                         dict(ZERO, slow=1, fast=2, one_value_only=1, not_reported=3, conflicting=1))
        self.assertEqual(self.counts({'entry_ids': ['202'], 'ambiguity_codes': [3]})['slow'], 1)

    def test_rings(self):
        result = self.call('aromatic_ring_flip_stats', {'include_rings': True, 'group_by': []})
        rings = result['rings']
        self.assertEqual([(r['entry_id'], r['assigned_chem_shift_list_id'], r['comp_index_id'], r['comp_id'])
                          for r in rings], [('201', 1, 5, 'PHE'), ('201', 2, 6, 'TYR'), ('202', 1, 3, 'PHE')])
        self.assertFalse(result['rings_truncated'])
        first = rings[0]
        self.assertEqual(first['temperature_k'], 283.15)
        self.assertEqual([(p['position'], p['nucleus'], p['state']) for p in first['pairs']],
                         [('delta', 'H', 'split'), ('delta', 'C', 'equal'),
                          ('epsilon', 'H', 'none'), ('epsilon', 'C', 'none')])
        self.assertAlmostEqual(first['pairs'][0]['val1'], 7.10)
        self.assertAlmostEqual(first['pairs'][0]['val2'], 6.80)

        result = self.call('aromatic_ring_flip_stats', {'include_rings': True, 'rings_limit': 1,
                                                        'ring_categories': ['conflicting', 'slow']})
        self.assertEqual(len(result['rings']), 1)
        self.assertTrue(result['rings_truncated'])


if __name__ == '__main__':
    unittest.main()
