#!/usr/bin/env python3
""" Tests for the pH every tool reports: the H2O equivalent, with the deposited value beside it
(semantics.shift_list_ph_sql), and that its constants are the structure geometry database's.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what the fixture tests need.
"""

import ast
import pathlib
import unittest

from bmrbapi.mcp import semantics
from bmrbapi.mcp.tests.fixture import FixtureTestCase

# geometry/reboxitory/stages/bmrb_shifts.py, which builds bmrb_shift_lists with the same rule
GEOMETRY_SHIFTS = pathlib.Path(__file__).resolve().parents[5] / 'geometry' / 'reboxitory' / 'stages' / 'bmrb_shifts.py'


def _geometry_constants() -> dict:
    """ The literal assignments of PH_CONVERSIONS and D2O_ONLY_PERCENT in the geometry module, read
    without importing it (it needs pyarrow and the rest of reboxitory). """

    constants = {}
    for node in ast.parse(GEOMETRY_SHIFTS.read_text()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and \
                node.targets[0].id in ('PH_CONVERSIONS', 'D2O_ONLY_PERCENT'):
            constants[node.targets[0].id] = ast.literal_eval(node.value)
    return constants


@unittest.skipUnless(GEOMETRY_SHIFTS.exists(), 'the geometry source is not next to the API (as in the image)')
class SameRuleAsGeometryTests(unittest.TestCase):

    def test_constants(self):
        geometry = _geometry_constants()
        self.assertEqual(geometry['D2O_ONLY_PERCENT'], semantics.D2O_ONLY_PERCENT)
        keys = ('conversion', 'from_scale', 'to_scale', 'slope', 'intercept')
        self.assertEqual([{k: c[k] for k in keys} for c in geometry['PH_CONVERSIONS']],
                         [{k: c[k] for k in keys} for c in semantics.PH_CONVERSIONS])


def shift(entry):
    return entry, '1', '1', '5', 'ALA', 'CA', 'C', '52.0', None, '1', '1'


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

ENTRIES = [str(e) for e in range(301, 310)]

ROWS = {
    'Assigned_chem_shift_list': [(entry, '1', '1') for entry in ENTRIES],
    'Sample_condition_variable': [
        # 301: a pH in H2O, as deposited
        ('301', '1', 'pH', '7.0', 'pH'),
        # 302: labelled pH*
        ('302', '1', 'pH*', '6.0', 'pH'),
        # 303: type pH, unit pD
        ('303', '1', 'pH', '7.4', 'pD'),
        # 304: labelled pH, no experiments linked, and every sample of the entry D2O
        ('304', '1', 'pH', '7.0', 'pH'),
        # 305: labelled pH; the list's own sample is D2O, another sample of the entry isn't
        ('305', '1', 'pH', '7.0', 'pH'),
        # 306: a solvent naming two D2O fractions doesn't count as D2O
        ('306', '1', 'pH', '7.0', 'pH'),
        # 307: no number
        ('307', '1', 'pH', 'n/a', 'pH'),
        # 308: a pH and a pD: the pH is used
        ('308', '1', 'pD', '7.4', 'pD'), ('308', '1', 'pH', '7.0', 'pH'),
        # 309: the type in lower case, with spaces
        ('309', '1', ' pd ', '5.4', 'n/a'),
    ],
    'Chem_shift_experiment': [('301', '1', '1', 'isotropic', '1'), ('305', '1', '1', 'isotropic', '1'),
                              ('306', '1', '1', 'isotropic', '1')],
    'Sample': [('301', '1', '90% H2O/10% D2O'),
               ('304', '1', '100% D2O'), ('304', '2', 'D2O'),
               ('305', '1', '99.9% D2O'), ('305', '2', '90% H2O/10% D2O'),
               ('306', '1', '10% D2O or 100% D2O')],
    'Atom_chem_shift': [shift(entry) for entry in ENTRIES],
}

PH_STAR = lambda value: 0.929 * value + 0.42  # noqa: E731 (Krężel & Bal 2004)

# entry: (ph, ph_deposited, ph_scale, ph_scale_assumed, ph_conversion)
EXPECTED = {
    '301': (7.0, 7.0, 'pH', False, 'as deposited'),
    '302': (PH_STAR(6.0), 6.0, 'pH*', False, 'krezel_bal_2004'),
    '303': (PH_STAR(7.0), 7.4, 'pD', False, 'glasoe_long_1960+krezel_bal_2004'),
    '304': (PH_STAR(7.0), 7.0, 'pH*', True, 'krezel_bal_2004'),
    '305': (PH_STAR(7.0), 7.0, 'pH*', True, 'krezel_bal_2004'),
    '306': (7.0, 7.0, 'pH', False, 'as deposited'),
    '307': (None, None, None, False, None),
    '308': (7.0, 7.0, 'pH', False, 'as deposited'),
    '309': (PH_STAR(5.0), 5.4, 'pD', False, 'glasoe_long_1960+krezel_bal_2004'),
}


class PhTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_ph_tests'
    TABLES = TABLES
    ROWS = ROWS

    def assert_ph(self, got, expected, entry):
        if expected is None:
            self.assertIsNone(got, entry)
        else:
            self.assertAlmostEqual(got, expected, places=6, msg=entry)

    def test_conditions(self):
        lists = {s['entry_id']: s for s in self.call('get_experimental_conditions', {'entry_ids': ENTRIES})['shift_lists']}
        self.assertEqual(set(lists), set(ENTRIES))
        for entry, (ph, deposited, scale, assumed, conversion) in EXPECTED.items():
            got = lists[entry]
            self.assert_ph(got['ph'], ph, entry)
            self.assert_ph(got['ph_deposited'], deposited, entry)
            self.assertEqual((got['ph_scale'], got['ph_scale_assumed'], got['ph_conversion']),
                             (scale, assumed, conversion), entry)
        self.assertEqual((lists['303']['ph_deposited_type'], lists['303']['ph_deposited_units']), ('pH', 'pD'))
        self.assertEqual(lists['309']['ph_deposited_type'], 'pd')

    def test_records_filter_and_report_the_converted_ph(self):
        # 6.923: the pD of 303 and the D2O readings of 304 and 305; not the 7.0 of 301, 306 and 308
        result = self.call('get_shift_records', {'atom_names': ['CA'], 'ph_range': [6.9, 6.95]})
        self.assertEqual([r['entry_id'] for r in self.records(result)], ['303', '304', '305'])
        record = self.records(result)[0]
        self.assert_ph(record['ph'], PH_STAR(7.0), '303')
        self.assertEqual((record['ph_deposited'], record['ph_scale']), (7.4, 'pD'))
        self.assertTrue(any('H2O equivalent' in note for note in result['provenance']['notes']))

    def test_statistics_group_by_the_converted_ph(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'group_by': ['ph'], 'ph_bin': 0.1})
        atoms = {None if g['ph'] is None else round(g['ph'], 1): g['atoms'] for g in self.records(result)}
        self.assertEqual(atoms, {7.0: 3, 6.9: 3, 6.0: 1, 5.1: 1, None: 1})


if __name__ == '__main__':
    unittest.main()
