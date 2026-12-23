#!/usr/bin/env python3
""" Tests for compare_shifts, against a small fixture with known answers.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what the ones that read the database need.
"""

import unittest

from bmrbapi.mcp.tests.fixture import FixtureTestCase
from bmrbapi.mcp.tools.compare import align

PROTEIN = ['MET', 'LYS', 'THR', 'ALA', 'TYR', 'ILE', 'ALA', 'LYS', 'GLN', 'ARG', 'GLN', 'ILE', 'SER', 'PHE', 'VAL', 'LYS']
TAG = ['GLY', 'SER', 'HIS', 'HIS']
RNA = ['G', 'G', 'C', 'A', 'C', 'U', 'U', 'C', 'G', 'G', 'U', 'G', 'C', 'C']


def _residues(entry_id, entity_id, comp_ids, auth_start=None):
    return [(entry_id, entity_id, str(i), comp_id, None if auth_start is None else str(auth_start + i - 1))
            for i, comp_id in enumerate(comp_ids, start=1)]


def _shift(entry_id, entity_id, index, comp_id, atom, value, ambiguity='1', shift_list='1'):
    return entry_id, entity_id, entity_id, str(index), comp_id, atom, atom[0], '%.3f' % value, None, ambiguity, shift_list


def _amides(entry_id, comp_ids, first, changes, offset=(0.0, 0.0), missing=(), shift_list='1'):
    """ H and N of every residue; `first` is where residue 1 of PROTEIN is in this entry's numbering. """

    rows = []
    for i, comp_id in enumerate(comp_ids, start=1):
        if i in missing:
            continue
        d_h, d_n = changes.get(i, (0.0, 0.0))
        # A small scatter, so that no two values are the same
        rows.append(_shift(entry_id, '1', first + i - 1, comp_id, 'H', 8 + 0.01 * i + d_h + offset[0], shift_list=shift_list))
        rows.append(_shift(entry_id, '1', first + i - 1, comp_id, 'N', 120 + 0.1 * i + d_n + offset[1], shift_list=shift_list))
    return rows


TABLES = {
    'Entry': ['ID', 'Title'],
    'Entity': ['Entry_ID', 'ID', 'Name', 'Polymer_type', 'Nonpolymer_comp_ID'],
    'Entity_comp_index': ['Entry_ID', 'Entity_ID', 'ID', 'Comp_ID', 'Auth_seq_ID'],
    'Atom_chem_shift': ['Entry_ID', 'Entity_ID', 'Entity_assembly_ID', 'Comp_index_ID', 'Comp_ID', 'Atom_ID',
                        'Atom_type', 'Val', 'Val_err', 'Ambiguity_code', 'Assigned_chem_shift_list_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID'],
    'Sample_condition_variable': ['Entry_ID', 'Sample_condition_list_ID', 'Type', 'Val', 'Val_units'],
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_state', 'Sample_ID'],
    'Sample': ['Entry_ID', 'ID', 'Solvent_system'],
    'Experiment': ['Entry_ID', 'ID', 'Name', 'NMR_spectrometer_ID'],
    'NMR_spectrometer': ['Entry_ID', 'ID', 'Field_strength', 'Manufacturer', 'Model'],
}
MUTANT = PROTEIN[:4] + ['PHE'] + PROTEIN[5:]
ROWS = {
    'Entry': [('301', 'Free protein'), ('302', 'Protein with\n RNA'), ('303', 'Mutant'), ('304', 'Copy of 301'),
              ('305', 'Free RNA'), ('306', 'Something else')],
    'Entity': [('301', '1', 'protein', 'polypeptide(L)', None),
               ('302', '1', 'protein', 'polypeptide(L)', None), ('302', '2', 'hairpin', 'polyribonucleotide', None),
               ('303', '1', 'mutant', 'polypeptide(L)', None), ('303', '2', None, None, 'ZN'),
               ('304', '1', 'protein', 'polypeptide(L)', None), ('305', '1', 'hairpin', 'polyribonucleotide', None),
               ('306', '1', 'other', 'polypeptide(L)', None)],
    'Entity_comp_index': _residues('301', '1', PROTEIN, 101) + _residues('302', '1', TAG + PROTEIN) + _residues('302', '2', RNA)
    + _residues('303', '1', MUTANT) + _residues('304', '1', PROTEIN) + _residues('305', '1', RNA)
    + _residues('306', '1', ['TRP', 'GLY', 'PRO', 'ASP'] * 5),
    'Atom_chem_shift':
        _amides('301', PROTEIN, 1, {})
        # In the complex: numbered from the tag; residue 5 moves, 9 is not assigned; every N is 0.6 lower
        + _amides('302', PROTEIN, 5, {5: (0.30, 1.0), 6: (0.0, 0.05), 7: (0.01, -0.05)}, offset=(0.0, -0.6), missing=(9,))
        # A conflict: two values of one atom
        + [_shift('302', '1', 20, 'LYS', 'CA', 56.0), _shift('302', '1', 20, 'LYS', 'CA', 57.0), _shift('301', '1', 16, 'LYS', 'CA', 56.0)]
        + [_shift('302', '2', i, comp, 'H8' if comp in 'AG' else 'H6', 7.5 + 0.01 * i + (0.2 if i == 6 else 0))
           for i, comp in enumerate(RNA, start=1)]
        + _amides('303', MUTANT, 1, {5: (0.1, 0.5)})
        + _amides('304', PROTEIN, 1, {})
        # The same protein's second list, at another pH
        + _amides('304', PROTEIN[:6], 1, {}, offset=(0.02, 0.0), shift_list='2')
        + [_shift('305', '1', i, comp, 'H8' if comp in 'AG' else 'H6', 7.5 + 0.01 * i) for i, comp in enumerate(RNA, start=1)]
        + [_shift('306', '1', 1, 'TRP', 'H', 8.0)],
    'Assigned_chem_shift_list': [('301', '1', '1'), ('302', '1', '1'), ('303', '1', '1'), ('304', '1', '1'), ('304', '2', '2'),
                                 ('305', '1', '1'), ('306', '1', '1')],
    'Sample_condition_variable': [(entry, '1', 'pH', '7.0', 'pH') for entry in ('301', '302', '303', '304')]
    + [('304', '2', 'pH', '5.0', 'pH')]
    + [(entry, '1', 'temperature', '298', 'K') for entry in ('301', '303', '304', '305')]
    + [('302', '1', 'temperature', '308', 'K'), ('304', '2', 'temperature', '298', 'K')],
}


class TestAlign(unittest.TestCase):
    def test_alignments(self):
        self.assertEqual(align(PROTEIN, PROTEIN), [(i, i) for i in range(16)])
        self.assertEqual(align(PROTEIN, TAG + PROTEIN), [(i, i + 4) for i in range(16)])
        self.assertEqual(align(TAG + PROTEIN, PROTEIN), [(i + 4, i) for i in range(16)])
        self.assertEqual(align(PROTEIN, MUTANT), [(i, i) for i in range(16)])
        # Two residues missing in the middle; one inserted
        self.assertEqual(align(PROTEIN, PROTEIN[:7] + PROTEIN[9:]),
                         [(i, i) for i in range(7)] + [(i, i - 2) for i in range(9, 16)])
        self.assertEqual(align(PROTEIN, PROTEIN[:8] + ['TRP'] + PROTEIN[8:]),
                         [(i, i) for i in range(8)] + [(i, i + 1) for i in range(8, 16)])
        self.assertEqual(align(['ALA'], ['GLY']), [])


class TestCompareShifts(FixtureTestCase):
    DATABASE = 'mcp_compare_test'
    TABLES = TABLES
    ROWS = ROWS

    def compare(self, reference, compared, **more):
        ids = [{'entry_id': side} if isinstance(side, str) else side for side in (reference, compared)]
        return self.call('compare_shifts', dict(more, reference=ids[0], compared=ids[1]))

    def test_binding(self):
        result = self.compare('301', '302')
        rows = {row['reference_comp_index_id']: row for row in self.records(result)}
        # The tag shifts the numbering by four, and residue 9 is not assigned in the complex
        self.assertEqual((rows[5]['compared_comp_index_id'], rows[5]['reference_auth_seq_id'], rows[5]['compared_auth_seq_id']),
                         (9, 105, None))
        self.assertNotIn(9, rows)
        self.assertEqual((result['assigned_only_in_reference'], result['assigned_only_in_compared']), ([9], []))
        self.assertEqual((rows[5]['d_H'], rows[5]['d_N']), (0.3, 0.4))
        self.assertAlmostEqual(rows[5]['csp'], ((0.3 ** 2 + (0.14 * 0.4) ** 2) / 2) ** 0.5, places=4)
        # The offset of N is found, and taken out of csp_offset_removed
        self.assertEqual(result['differences_by_atom']['N']['median'], -0.6)
        self.assertTrue(result['differences_by_atom']['N']['looks_offset'])
        self.assertFalse(result['differences_by_atom']['H']['looks_offset'])
        self.assertAlmostEqual(rows[5]['csp_offset_removed'], ((0.3 ** 2 + 0.14 ** 2) / 2) ** 0.5, places=4)
        self.assertEqual(rows[1]['csp_offset_removed'], 0)
        self.assertEqual(result['csp_statistics']['csp']['residues'], 15)
        # CA of the last residue has two values in one list
        self.assertEqual(result['conflicting_atoms'], 1)
        self.assertNotIn('d_CA', result['columns'])
        self.assertEqual(result['alignment'], {'aligned_residues': 16, 'identical_residues': 16, 'substitutions': []})
        self.assertEqual(result['compared']['other_molecules_in_entry'], ['hairpin'])
        self.assertEqual(result['compared']['title'], 'Protein with RNA')
        warnings = ' '.join(result['warnings'])
        self.assertIn('median N -0.600 ppm', warnings)
        self.assertIn('temperature differs: 298 K and 308 K', warnings)
        self.assertNotIn('exactly the same', warnings)

    def test_rna(self):
        """ The RNA of the complex is compared when the reference is RNA. """

        result = self.compare('305', '302')
        self.assertEqual((result['compared']['entity_id'], result['reference']['entity_name']), (2, 'hairpin'))
        self.assertIsNone(result['csp_statistics'])
        moved = [(r['reference_comp_index_id'], r['d_H6']) for r in self.records(result) if abs(r['d_H6'] or 0) > 0.01]
        self.assertEqual(moved, [(6, 0.2)])
        self.assertEqual([c for c in result['columns'] if c.startswith('d_')], ['d_H6', 'd_H8'])

    def test_mutant(self):
        result = self.compare('301', '303')
        self.assertEqual(result['alignment']['substitutions'], [
            {'reference_comp_index_id': 5, 'reference_comp_id': 'TYR', 'compared_comp_index_id': 5, 'compared_comp_id': 'PHE'}])
        self.assertIn('sequences differ at 1', ' '.join(result['warnings']))
        self.assertEqual(result['compared']['other_molecules_in_entry'], ['ZN'])

    def test_copied_shifts_and_other_lists(self):
        result = self.compare('301', '304', include_shifts=True)
        self.assertIn('exactly the same value', ' '.join(result['warnings']))
        self.assertEqual(result['compared']['assigned_chem_shift_list_id'], 1)
        self.assertEqual(result['compared']['other_shifts_of_molecule'],
                         [{'assigned_chem_shift_list_id': 2, 'entity_assembly_id': 1, 'shifts': 12}])
        self.assertEqual(result['shifts']['rows'][0], [1, 1, 'H', 8.01, 8.01, 1, 1])

    def test_two_lists_of_an_entry(self):
        result = self.compare({'entry_id': '304', 'assigned_chem_shift_list_id': 1},
                              {'entry_id': '304', 'assigned_chem_shift_list_id': '2'}, atom_names=['H*'])
        self.assertEqual({row['d_H'] for row in self.records(result)}, {0.02})
        self.assertIn('pH differs: 7 and 5', ' '.join(result['warnings']))

    def test_errors(self):
        for sides, message in ((('301', '306'), 'no molecule in common'), (('301', '305'), 'no molecule in common'),
                               (('301', '999'), 'no macromolecule entry 999'),
                               (('301', {'entry_id': '302', 'entity_id': 3}), 'with those IDs'),
                               (({'entry_id': '301', 'entity_id': 1},) * 2, 'the same shifts')):
            reference, compared = [{'entry_id': s} if isinstance(s, str) else s for s in sides]
            self.assertIn(message, self.error('compare_shifts', {'reference': reference, 'compared': compared}))


if __name__ == '__main__':
    unittest.main()
