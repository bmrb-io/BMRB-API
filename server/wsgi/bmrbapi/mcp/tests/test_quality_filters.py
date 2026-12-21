#!/usr/bin/env python3
""" Tests for the filters on the kind of data (bmrbapi.mcp.quality), against a small fixture with known answers.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what they need.
"""

import unittest

import psycopg

from bmrbapi.mcp.tests.fixture import FixtureTestCase

# One ALA CA per molecule. Entry: (value, method, sample type, physical state, paramagnetic)
ENTRIES = {
    '401': (51.0, 'solution', 'solution', 'native', 'no'),
    '402': (52.0, 'SOLID-STATE', 'microcrystalline', None, None),
    '403': (53.0, 'solid-state', 'bicelle', 'denatured', 'no'),        # the method decides for a bicelle
    '404': (54.0, None, 'bicelle', 'intrinsically disordered', 'yes'),  # nothing decides
    '405': (55.0, 'SOLUTION', None, 'molten globule', 'no'),
    '406': (56.0, None, None, 'na', None),
}
TABLES = {
    'Atom_chem_shift': ['Entry_ID', 'Entity_ID', 'Entity_assembly_ID', 'Comp_index_ID', 'Comp_ID', 'Atom_ID',
                        'Atom_type', 'Val', 'Val_err', 'Ambiguity_code', 'Assigned_chem_shift_list_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID'],
    'Sample_condition_variable': ['Entry_ID', 'Sample_condition_list_ID', 'Type', 'Val', 'Val_units'],
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_state', 'Sample_ID'],
    'Sample': ['Entry_ID', 'ID', 'Solvent_system', 'Type'],
    'Experiment': ['Entry_ID', 'ID', 'Name', 'NMR_spectrometer_ID'],
    'NMR_spectrometer': ['Entry_ID', 'ID', 'Field_strength', 'Manufacturer', 'Model'],
    'Entry': ['ID', 'Experimental_method_subtype'],
    'Entity': ['Entry_ID', 'ID', 'Paramagnetic'],
    'Assembly': ['Entry_ID', 'ID', 'Paramagnetic'],
    'Entity_assembly': ['Entry_ID', 'ID', 'Physical_state'],
}
ROWS = {
    'Atom_chem_shift': [(e, '1', '1', '7', 'ALA', 'CA', 'C', str(v[0]), '0.1', '1', '1') for e, v in ENTRIES.items()] + [
        # A second list of 401, from its solid sample; a nucleotide and a non-standard residue in 402
        ('401', '1', '1', '7', 'ALA', 'CA', 'C', '51.5', '0.1', '1', '2'),
        ('402', '2', '2', '1', 'DA', "C1'", 'C', '85', '0.1', '1', '1'),
        ('402', '1', '1', '8', 'MSE', 'CA', 'C', '57', '0.1', '1', '1')],
    'Assigned_chem_shift_list': [(e, '1', '1') for e in ENTRIES] + [('401', '2', '1')],
    'Sample': [(e, '1', None, v[2]) for e, v in ENTRIES.items()] + [('401', '2', None, 'fibrils')],
    'Chem_shift_experiment': [('401', '1', '1', None, '1'), ('401', '2', '2', None, '2')],
    'Entry': [(e, v[1]) for e, v in ENTRIES.items()],
    'Entity': [(e, '1', v[4]) for e, v in ENTRIES.items()],
    'Entity_assembly': [(e, '1', v[3]) for e, v in ENTRIES.items()],
}
RELOADED = """
CREATE TABLE web.cs_stat_excluded_entries (entry_id text, applies_to text, reason text);
INSERT INTO web.cs_stat_excluded_entries VALUES ('402', 'aa', 'shift beyond 8 SD'),
    ('404', 'aa', 'paramagnetic'), ('404', 'dna', 'paramagnetic'), ('404', 'rna', 'paramagnetic'),
    ('404', 'aa', 'shift beyond 8 SD');
CREATE TABLE web.shift_referencing (entry_id text, assigned_chem_shift_list_id text, entity_assembly_id text,
    status text, offset_c numeric, offset_ca numeric, offset_cb numeric, offset_n numeric, flagged boolean);
INSERT INTO web.shift_referencing VALUES ('401', '1', '1', 'ok', NULL, 0.1, 0.2, NULL, false),
    ('401', '2', '1', 'ok', NULL, 2.5, 2.4, NULL, true), ('402', '1', '1', 'ok', NULL, 0.1, NULL, NULL, false);
"""


class QualityFilterTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_quality_tests'
    TABLES = TABLES
    ROWS = ROWS

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        with psycopg.connect(dbname=cls.DATABASE) as conn:
            conn.execute(RELOADED)

    def kept(self, **filters):
        """ The entry/list of the ALA CA shifts that pass, and what the result says of the filters. """

        result = self.call('get_shift_records', dict({'residue_types': ['ALA'], 'atom_names': ['CA']}, **filters))
        return (['%s/%s' % (r['entry_id'], r['assigned_chem_shift_list_id']) for r in self.records(result)],
                result.get('filters_applied'))

    def test_nothing_is_left_out_by_default(self):
        kept, report = self.kept()
        self.assertEqual((len(kept), report), (7, None))

    def test_filtered_entries(self):
        kept, report = self.kept(entry_set='filtered')
        self.assertEqual(kept, ['401/1', '401/2', '403/1', '405/1', '406/1'])
        self.assertEqual(report, {'before': {'entries': 6, 'shift_lists': 7},
                                  'entry_set': {'entries_left_out': 2,
                                                'by_reason': {'shift beyond 8 SD': 2, 'paramagnetic': 1}}})

    def test_filtered_goes_by_the_kind_of_residue(self):
        # 402 is off for amino acids only: its nucleotide stays, and so does a residue no table covers
        for residue, atom in (('DA', "C1'"), ('MSE', 'CA')):
            result = self.call('get_shift_records', {'residue_types': [residue], 'atom_names': [atom],
                                                     'entry_set': 'filtered'})
            self.assertEqual(result['returned'], 1, residue)
            self.assertEqual(result['filters_applied']['entry_set'], {'entries_left_out': 0, 'by_reason': {}})

    def test_misreferenced(self):
        kept, report = self.kept(exclude_misreferenced=True)
        self.assertEqual(kept, ['401/1', '402/1', '403/1', '404/1', '405/1', '406/1'])
        self.assertEqual(report['exclude_misreferenced'], {'shift_lists_left_out': 1, 'shift_lists_not_assessed': 4})

    def test_sample_states(self):
        kept, report = self.kept(sample_states=['solid'])
        self.assertEqual(kept, ['401/2', '402/1', '403/1'])
        self.assertEqual(report['sample_states'], {'kept': ['solid'], 'shift_lists_by_class': {
            'solid': 3, 'solution': 2, 'unknown': 2}})
        self.assertEqual(self.kept(sample_states=['solution'])[0], ['401/1', '405/1'])
        self.assertEqual(self.kept(sample_states=['solution', 'unknown'])[0], ['401/1', '404/1', '405/1', '406/1'])

    def test_folding_states(self):
        self.assertEqual(self.kept(folding_states=['native'])[0], ['401/1', '401/2'])
        self.assertEqual(self.kept(folding_states=['unfolded', 'disordered'])[0], ['403/1', '404/1'])
        self.assertEqual(self.kept(folding_states=['partly_folded', 'unknown'])[0], ['402/1', '405/1', '406/1'])

    def test_paramagnetic(self):
        self.assertEqual(self.kept(paramagnetic=['yes'])[0], ['404/1'])
        self.assertEqual(self.kept(paramagnetic=['unknown'])[0], ['402/1', '406/1'])
        self.assertEqual(len(self.kept(paramagnetic=['no', 'unknown'])[0]), 6)

    def test_together_and_with_other_filters(self):
        kept, report = self.kept(entry_set='filtered', exclude_misreferenced=True, sample_states=['solution'],
                                 paramagnetic=['no'], entry_ids=['401', '404', '405'])
        self.assertEqual(kept, ['401/1', '405/1'])
        self.assertEqual(report['before'], {'entries': 3, 'shift_lists': 4})
        # Nothing selected at all is an empty result, not an error
        self.assertEqual(self.kept(entry_ids=['999'], entry_set='filtered', sample_states=['solid'])[0], [])

    def test_statistics(self):
        result = self.call('aggregate_shifts', {'atom_names': ['CA'], 'residue_types': ['ALA'], 'group_by': [],
                                                'sample_states': ['solid']})
        group, = self.records(result)
        self.assertEqual((group['atoms'], group['min'], group['max']), (3, 51.5, 53.0))
        self.assertEqual(result['filters_applied']['before']['shift_lists'], 7)
        self.assertIn('Sample', result['provenance']['tables'])

    def test_conditions_describe_the_lists(self):
        result = self.call('get_experimental_conditions', {'entry_ids': ['401', '406']})
        first, second, third = result['shift_lists']
        self.assertEqual((first['sample_state'], first['sample_types'], first['paramagnetic'], first['folding_states']),
                         ('solution', ['solution'], 'no', {'1': 'native'}))
        self.assertEqual(second['referencing'], [{'entity_assembly_id': '1', 'flagged': True, 'offset_c': None,
                                                  'offset_ca': 2.5, 'offset_cb': 2.4, 'offset_n': None}])
        self.assertEqual((third['sample_state'], third['paramagnetic'], third['folding_states'], third['referencing']),
                         ('unknown', 'unknown', {'1': 'unknown'}, []))


class BeforeTheReloadTests(FixtureTestCase):
    """ A database built by a dbloader without the two tables. """

    DATABASE = 'bmrbapi_mcp_no_quality_tests'
    TABLES = TABLES
    ROWS = ROWS

    def test_filters_say_they_are_not_available(self):
        for tool, arguments in (('get_shift_records', {'atom_names': ['CA']}), ('aggregate_shifts', {'atom_names': ['CA']}),
                                ('aromatic_ring_flip_stats', {})):
            for name, value in (('entry_set', 'filtered'), ('exclude_misreferenced', True)):
                self.assertIn('not available yet', self.error(tool, dict(arguments, **{name: value})))
            self.call(tool, dict(arguments, sample_states=['solution'], paramagnetic=['no', 'unknown']))

    def test_conditions_still_work(self):
        result = self.call('get_experimental_conditions', {'entry_ids': ['401']})
        self.assertIsNone(result['shift_lists'][0]['referencing'])
        self.assertTrue(any('next database reload' in note for note in result['provenance']['notes']))


if __name__ == '__main__':
    unittest.main()
