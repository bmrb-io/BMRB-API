#!/usr/bin/env python3
""" Tests for the molecule and entry tools, against a small fixture with known answers.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what they need. The get_entry tests also need fakeredis. The sequence similarity
test needs a fasta36 binary: set FASTA36 to its path (the server builds it from the fasta36 submodule).
"""

import json
import os
import unittest
import zlib
from unittest import mock

import pynmrstar

from bmrbapi.mcp.tests.fixture import FixtureTestCase
from bmrbapi.utils import connections

try:
    import fakeredis
except ImportError:
    fakeredis = None

UBIQUITIN = 'MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG'
L8A = UBIQUITIN[:7] + 'A' + UBIQUITIN[8:]
LYSOZYME = ('KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSD'
            'GNGMNAWVAWRNRCKGTDVQAWIRGCRL')


def wrapped(sequence):
    """ As deposited: one-letter sequences come wrapped over several lines. """
    return '\n'.join(sequence[i:i + 20] for i in range(0, len(sequence), 20))


TABLES = {
    'Entry': ['ID', 'Title', 'Original_release_date'],
    'Entity': ['Entry_ID', 'ID', 'Name', 'Type', 'Polymer_type', 'Polymer_seq_one_letter_code',
               'Polymer_seq_one_letter_code_can', 'Number_of_monomers', 'Nonpolymer_comp_ID', 'Mutation', 'Fragment',
               'EC_number', 'Formula_weight'],
    'Entity_assembly': ['Entry_ID', 'ID', 'Entity_ID'],
    'Entity_poly_seq': ['Entry_ID', 'Entity_ID', 'Comp_index_ID', 'Mon_ID'],
    'Related_entries': ['Entry_ID', 'Database_name', 'Database_accession_code', 'Relationship'],
    'Entity_db_link': ['Entry_ID', 'Entity_ID', 'Database_code', 'Accession_code', 'Author_supplied', 'Entry_mol_code',
                       'Seq_identity', 'Seq_query_to_submitted_percent', 'Entry_details'],
    'Assembly_db_link': ['Entry_ID', 'Database_code', 'Accession_code', 'Author_supplied', 'Entry_details'],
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
    'Entry': [('201', 'Ubiquitin at pH 7', '2026-01-01'), ('202', 'Ubiquitin at pH 4', '2026-02-01'),
              ('203', 'Ubiquitin L8A', '2026-03-01'), ('204', 'Hen egg white lysozyme', '2026-04-01')],
    'Entity': [
        ('201', '1', 'ubiquitin', 'polymer', 'polypeptide(L)', wrapped(UBIQUITIN), wrapped(UBIQUITIN), '76', None, None,
         None, None, '8565'),
        ('201', '2', 'zinc', 'non-polymer', None, None, None, None, 'ZN', None, None, None, None),
        # No canonical sequence: compared by the deposited one
        ('202', '1', 'ubiquitin', 'polymer', 'polypeptide(L)', UBIQUITIN, None, '76', None, None, None, None, None),
        ('203', '1', 'ubiquitin L8A', 'polymer', 'polypeptide(L)', L8A, L8A, '76', None, 'L8A', None, None, None),
        ('204', '1', 'lysozyme', 'polymer', 'polypeptide(L)', LYSOZYME, LYSOZYME, '129', None, None, None, '3.2.1.17',
         '14313'),
    ],
    # A dimer: two copies of entity 1, and the zinc
    'Entity_assembly': [('201', '1', '1'), ('201', '2', '1'), ('201', '3', '2'), ('202', '1', '1'), ('203', '1', '1'),
                        ('204', '1', '1')],
    'Entity_poly_seq': [('201', '1', '1', 'MET'), ('201', '1', '2', 'GLN'), ('201', '1', '3', 'ILE')],
    'Related_entries': [('202', 'PDB', '1ubq', 'Same protein'),
                        # Tracking system rows duplicate web.pdb_link and are left out
                        ('202', 'PDB', '9XYZ', 'BMRB Entry Tracking System')],
    'Entity_db_link': [
        ('201', '1', 'PDB', '1UBQ', 'yes', 'A', None, None, 'Ubiquitin'),
        ('201', '1', 'PDB', '3ABC', 'no', 'B', '98.0', '100', 'Ubiquitin fusion'),
        # No Author_supplied flag: a sequence match when it has an identity...
        ('203', '1', 'PDB', '1UBQ', None, 'A', '98.7', '100', None),
        # ... and author supplied when it hasn't
        ('204', '1', 'PDB', '4LYZ', None, None, None, None, None),
        ('201', '1', 'SP', 'P0CG48', 'no', None, '100', '100', None),
    ],
    'Assembly_db_link': [('204', 'PDB', '4LYZ', 'yes', 'Lysozyme crystal structure')],
    'Atom_chem_shift': [
        ('201', '1', '1', '1', 'MET', 'CA', 'C', '54.5', None, '1', '1'),
        ('201', '1', '1', '1', 'MET', 'HA', 'H', '4.2', None, '1', '1'),
        ('202', '1', '1', '1', 'MET', 'CA', 'C', '54.6', None, '1', '1'),
    ],
    'Assigned_chem_shift_list': [('201', '1', '1'), ('202', '1', '1')],
    'Sample_condition_variable': [('201', '1', 'pH', '7.0', 'pH'), ('201', '1', 'temperature', '298', 'K'),
                                  ('202', '1', 'pH', '4.0', 'pH'), ('202', '1', 'temperature', '25', 'C')],
    'Chem_shift_experiment': [('201', '1', '1', 'isotropic', '1')],
    'Experiment': [('201', '1', '2D 1H-15N HSQC', '1')],
    'NMR_spectrometer': [('201', '1', '600', 'Bruker', 'Avance'), ('202', '1', '800', 'Varian', 'Inova'),
                         ('204', '1', '500', 'Bruker', 'DRX')],
}

WEB_ROWS = {
    'pdb_link': [('201', '1UBQ')],
    'uniprot_mappings': [('201', 1, 'author', 'P0CG48'), ('203', 1, 'blast', 'P0CG48'), ('204', 1, 'pdb', 'P00698')],
}

ENTRY_201 = '''data_201
save_entry_information
   _Entry.Sf_category entry_information
   _Entry.Sf_framecode entry_information
   _Entry.ID 201
   _Entry.Title 'Ubiquitin at pH 7'
   _Entry.Original_release_date 2026-01-01
   loop_
      _Entry_author.Ordinal
      _Entry_author.Family_name
      _Entry_author.Entry_ID
      1 Smith 201
      2 Jones 201
   stop_
save_
save_assigned_chem_shift_list_1
   _Assigned_chem_shift_list.Sf_category assigned_chemical_shifts
   _Assigned_chem_shift_list.Sf_framecode assigned_chem_shift_list_1
   _Assigned_chem_shift_list.Entry_ID 201
   _Assigned_chem_shift_list.ID 1
   loop_
      _Atom_chem_shift.ID
      _Atom_chem_shift.Comp_ID
      _Atom_chem_shift.Atom_ID
      _Atom_chem_shift.Val
      _Atom_chem_shift.Entry_ID
      _Atom_chem_shift.Assigned_chem_shift_list_ID
      1 MET CA 54.5 201 1
      2 MET HA 4.2  201 1
      3 GLN CA 55.1 201 1
   stop_
save_
'''


class MoleculeAndEntryToolTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_molecule_tool_tests'
    TABLES = TABLES
    ROWS = ROWS
    WEB_ROWS = WEB_ROWS

    # get_entity_sequences

    def test_sequences(self):
        result = self.call('get_entity_sequences', {'entry_ids': ['201', '202', '999']})
        self.assertEqual(result['entries_not_found'], ['999'])
        first = result['entries'][0]
        self.assertEqual((first['entry_id'], first['title']), ('201', 'Ubiquitin at pH 7'))
        protein, zinc = first['entities']
        # Line breaks removed; the canonical sequence is left out when it's the same
        self.assertEqual((protein['sequence'], protein['length']), (UBIQUITIN, 76))
        self.assertNotIn('sequence_canonical', protein)
        self.assertEqual(protein['entity_assembly_ids'], [1, 2])
        self.assertEqual(protein['uniprot'], [{'accession': 'P0CG48', 'link_type': 'author'}])
        # Empty fields are left out
        self.assertEqual(zinc, {'entity_id': 2, 'name': 'zinc', 'type': 'non-polymer', 'nonpolymer_comp_id': 'ZN',
                                'entity_assembly_ids': [3], 'uniprot': []})
        self.assertNotIn('sequence_canonical', result['entries'][1]['entities'][0])

    def test_residues(self):
        result = self.call('get_entity_sequences', {'entry_ids': ['201'], 'include_residues': True})
        self.assertEqual(result['entries'][0]['entities'][0]['residues'], [[1, 'MET'], [2, 'GLN'], [3, 'ILE']])

    # get_pdb_links

    def test_pdb_links_for_entries(self):
        links = self.call('get_pdb_links', {'entry_ids': ['201', '204']})['links']
        # Exact and author links first, then sequence matches
        self.assertEqual([(l['entry_id'], l['pdb_id'], l['match_types']) for l in links],
                         [('201', '1UBQ', ['author', 'exact']), ('204', '4LYZ', ['author']),
                          ('201', '3ABC', ['blast'])])
        self.assertEqual((links[0]['entity_ids'], links[0]['pdb_chains']), ([1], ['A']))
        self.assertEqual((links[2]['sequence_identity'], links[2]['coverage']), (98.0, 100))

    def test_pdb_links_for_structures(self):
        result = self.call('get_pdb_links', {'pdb_ids': ['1ubq', '9XYZ']})
        self.assertEqual({l['entry_id']: l['match_types'] for l in result['links']},
                         {'201': ['author', 'exact'], '202': ['author'], '203': ['blast']})
        self.assertEqual(result['not_linked'], ['9XYZ'])

    def test_query_nmrstar_inputs_that_used_to_fail(self):
        base = {'category': 'Entity', 'tags': ['Entry_ID', 'ID']}
        # Mixed numbers, and numbers given as text, compare as numbers or as text without an error
        self.call('query_nmrstar', dict(base, filters=[{'tag': 'ID', 'op': 'in', 'value': [1, 2.5]}]))
        self.call('query_nmrstar', dict(base, filters=[{'tag': 'ID', 'op': 'between', 'value': [1, '2']}]))
        self.assertIn('strings or numbers', self.error('query_nmrstar', dict(
            base, filters=[{'tag': 'ID', 'op': 'between', 'value': [None, 2]}])))
        self.assertIn('order_by can only name tags that are returned', self.error('query_nmrstar', dict(
            base, tags=['ID'], distinct=True, order_by=['Entry_ID'])))
        self.call('query_nmrstar', dict(base, distinct=True, order_by=['ID']))
        # A metabolomics ID is a valid entry ID (there is no metabolomics schema in the fixture)
        self.assertNotIn('pattern', self.error('query_nmrstar', {
            'category': 'Entity', 'database': 'metabolomics', 'entry_ids': ['bmse000001']}))

    def test_temperature_and_field_parsing(self):
        from bmrbapi.mcp.database import read_only_cursor
        from bmrbapi.mcp.semantics import field_strength_mhz, temperature_k
        with read_only_cursor() as cur:
            def value_of(expression, **params):
                cur.execute('SELECT ' + expression + ' AS v', params)
                return float(cur.fetchone()['v'])

            temperature = temperature_k('%(v)s::text', '%(u)s::text')
            # A unit written in the value wins over the units tag
            self.assertEqual(value_of(temperature, v='298 K', u='C'), 298.0)
            self.assertEqual(value_of(temperature, v='25 C', u='K'), 298.15)
            self.assertEqual(value_of(temperature, v='25', u='C'), 298.15)
            self.assertEqual(value_of(temperature, v='298', u='K'), 298.0)
            self.assertEqual(value_of(field_strength_mhz('%(v)s::text'), v='600,13 MHz'), 600.13)
            self.assertEqual(value_of(field_strength_mhz('%(v)s::text'), v='14.1 T'), 600.0)

    def test_not_linked_looks_past_the_limit(self):
        result = self.call('get_pdb_links', {'entry_ids': ['201', '204'], 'limit': 1})
        self.assertEqual((len(result['links']), result['truncated'], result['not_linked']), (1, True, []))

    def test_pdb_link_filters(self):
        result = self.call('get_pdb_links', {'entry_ids': ['201', '203'], 'min_sequence_identity': 99})
        self.assertEqual([l['pdb_id'] for l in result['links']], ['1UBQ'])
        self.assertEqual(result['not_linked'], ['203'])
        result = self.call('get_pdb_links', {'pdb_ids': ['1UBQ'], 'match_types': ['blast']})
        self.assertEqual([l['entry_id'] for l in result['links']], ['203'])
        self.assertIn('either', self.error('get_pdb_links', {'entry_ids': ['201'], 'pdb_ids': ['1UBQ']}))

    # find_related_entries

    def test_related_to_an_entry(self):
        with mock.patch('bmrbapi.views.search.FASTA_BINARY', '/nonexistent/fasta36'):
            result = self.call('find_related_entries', {'entry_id': '201'})
        related = {r['entry_id']: r for r in result['related']}
        # 202 has the same sequence (deposited only, no canonical); 203 shares the UniProt accession
        self.assertEqual({e: r['matches'] for e, r in related.items()},
                         {'202': ['identical_sequence'], '203': ['same_uniprot']})
        self.assertEqual(related['203']['mutation'], 'L8A')
        self.assertEqual(related['202']['shift_lists'], [{'ph': 4.0, 'ph_deposited': 4.0, 'ph_scale': 'pH',
                                                          'temperature_k': 298.15, 'field_strengths_mhz': [800],
                                                          'shifts': 1, 'assigned_chem_shift_list_id': 1,
                                                          'sample_state': 'unknown'}])
        self.assertEqual(result['query'][0]['shift_lists'][0]['field_strengths_mhz'], [600])
        self.assertIn('Sequence similarity search is not available on this server.', result['notes'])

    def test_related_to_a_uniprot_accession(self):
        result = self.call('find_related_entries', {'uniprot_id': 'p0cg48', 'methods': ['same_uniprot', 'identical_sequence'],
                                                    'include_conditions': False})
        # The mapped entities are the answer (so their shift lists aren't given with the query too), and 202 has the same sequence as one of them
        self.assertEqual({r['entry_id']: r['matches'] for r in result['related']},
                         {'201': ['identical_sequence', 'same_uniprot'], '203': ['identical_sequence', 'same_uniprot'],
                          '202': ['identical_sequence']})

    def test_shift_lists_are_given_once(self):
        result = self.call('find_related_entries', {'uniprot_id': 'P0CG48', 'methods': ['same_uniprot']})
        self.assertTrue(result['query'])
        self.assertFalse(any('shift_lists' in query for query in result['query']))
        self.assertTrue(all('shift_lists' in related for related in result['related']))

    def test_related_to_a_sequence(self):
        result = self.call('find_related_entries', {'sequence': UBIQUITIN.lower(), 'methods': ['identical_sequence'],
                                                    'include_conditions': False})
        self.assertEqual([r['entry_id'] for r in result['related']], ['201', '202'])

    @unittest.skipUnless(os.environ.get('FASTA36'), 'FASTA36 is not set')
    def test_similar_sequences(self):
        with mock.patch('bmrbapi.views.search.FASTA_BINARY', os.environ['FASTA36']):
            result = self.call('find_related_entries', {'entry_id': '201', 'methods': ['similar_sequence'],
                                                        'include_conditions': False})
        related = {r['entry_id']: r for r in result['related']}
        self.assertEqual(set(related), {'202', '203'})
        self.assertEqual(related['203']['percent_identity'], 98.684)

    def test_related_errors(self):
        self.assertIn('exactly one', self.error('find_related_entries', {'entry_id': '201', 'uniprot_id': 'P0CG48'}))
        self.assertIn('only goes with', self.error('find_related_entries', {'uniprot_id': 'P0CG48', 'entity_id': 1}))
        self.assertIn('no polymer entity 2', self.error('find_related_entries', {'entry_id': '201', 'entity_id': 2}))
        self.assertIn('No BMRB entity', self.error('find_related_entries', {'uniprot_id': 'Q99999'}))

    # query_nmrstar

    def test_query_rows(self):
        result = self.call('query_nmrstar', {'category': '_entity', 'tags': ['entry_id', 'Name', 'Number_of_monomers'],
                                             'filters': [{'tag': 'Number_of_monomers', 'op': 'gt', 'value': 100}]})
        self.assertEqual((result['category'], result['tags']), ('Entity', ['Entry_ID', 'Name', 'Number_of_monomers']))
        self.assertEqual(result['rows'], [['204', 'lysozyme', '129']])

        result = self.call('query_nmrstar', {'category': 'Entry', 'tags': ['ID'], 'entry_ids': ['204', '201'],
                                             'filters': [{'tag': 'Title', 'op': 'like', 'value': '*ubiquitin*'}]})
        self.assertEqual(result['rows'], [['201']])

        result = self.call('query_nmrstar', {'category': 'Entity', 'tags': ['Entry_ID', 'ID'],
                                             'filters': [{'tag': 'Mutation', 'op': 'is_null'},
                                                         {'tag': 'Type', 'op': 'in', 'value': ['polymer']}]})
        self.assertEqual(result['rows'], [['201', '1'], ['202', '1'], ['204', '1']])

    def test_query_paging_order_and_distinct(self):
        first = self.call('query_nmrstar', {'category': 'NMR_spectrometer', 'tags': ['Entry_ID'], 'limit': 2})
        self.assertEqual((first['rows'], first['total'], first['next_offset']), ([['201'], ['202']], 3, 2))
        result = self.call('query_nmrstar', {'category': 'NMR_spectrometer', 'tags': ['Manufacturer'],
                                             'distinct': True, 'order_by': ['Manufacturer']})
        self.assertEqual(result['rows'], [['Bruker'], ['Varian']])
        result = self.call('query_nmrstar', {'category': 'NMR_spectrometer', 'tags': ['Entry_ID'],
                                             'filters': [{'tag': 'Field_strength', 'op': 'between', 'value': [550, 900]}]})
        self.assertEqual(result['rows'], [['201'], ['202']])

    def test_query_counts(self):
        result = self.call('query_nmrstar', {'category': 'Entity', 'count_by': ['Type']})
        self.assertEqual(result['counts'], [['polymer', 4], ['non-polymer', 1]])

    def test_query_names_are_checked(self):
        self.assertIn('Did you mean: NMR_spectrometer', self.error('query_nmrstar', {'category': 'NMR_spectromter'}))
        message = self.error('query_nmrstar', {'category': 'Entity', 'tags': ['Polymer_typ']})
        self.assertIn('Unknown tag "Polymer_typ" in Entity. Did you mean: Polymer_type', message)
        # Words of the name, whatever their order or ending
        self.assertRegex(self.error('query_nmrstar', {'category': 'Assemblies'}), 'Did you mean: .*Entity_assembly')
        message = self.error('query_nmrstar', {'category': 'Nonsense'})
        self.assertIn('describe_nmrstar', message)
        self.assertNotIn('Did you mean', message)
        self.assertIn('Unknown category "pg_authid"', self.error('query_nmrstar', {'category': 'pg_authid'}))
        self.assertIn('does not match the pattern', self.error('query_nmrstar', {'category': 'Entity"; --'}))
        self.assertIn('needs a list', self.error('query_nmrstar', {'category': 'Entity', 'filters': [
            {'tag': 'ID', 'op': 'between', 'value': 5}]}))


@unittest.skipUnless(fakeredis, 'fakeredis is not installed')
class GetEntryTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_entry_tool_tests'

    def setUp(self):
        redis = fakeredis.FakeStrictRedis()
        entry = pynmrstar.Entry.from_string(ENTRY_201)
        redis.set('macromolecules:entry:201', zlib.compress(json.dumps(entry.get_json(serialize=False)).encode()))
        self.redis_patch = mock.patch.object(connections, '_redis', redis)
        self.redis_patch.start()

    def tearDown(self):
        self.redis_patch.stop()

    def test_summary(self):
        result = self.call('get_entry', {'entry_id': '201'})
        self.assertEqual((result['title'], result['original_release_date']), ('Ubiquitin at pH 7', '2026-01-01'))
        self.assertEqual(result['saveframes'][1], {'name': 'assigned_chem_shift_list_1',
                                                   'category': 'assigned_chemical_shifts', 'tags': 4,
                                                   'loops': [{'category': 'Atom_chem_shift', 'rows': 3}]})

    def test_saveframes_and_loops(self):
        result = self.call('get_entry', {'entry_id': '201', 'saveframe_categories': ['entry_information'],
                                         'loop_categories': ['_atom_chem_shift', 'Nonexistent'], 'max_loop_rows': 2})
        saveframe = result['saveframes'][0]
        self.assertEqual(saveframe['tags']['Title'], 'Ubiquitin at pH 7')
        self.assertEqual(saveframe['loops'][0]['rows'], [['1', 'Smith', '201'], ['2', 'Jones', '201']])
        loop = result['loops'][0]
        self.assertEqual((loop['category'], loop['saveframe'], loop['total_rows'], loop['truncated']),
                         ('Atom_chem_shift', 'assigned_chem_shift_list_1', 3, True))
        self.assertEqual(len(loop['rows']), 2)
        self.assertEqual(result['not_in_entry'], ['nonexistent'])

    def test_nmrstar_format(self):
        result = self.call('get_entry', {'entry_id': '201', 'loop_categories': ['Atom_chem_shift'], 'format': 'nmrstar',
                                         'max_loop_rows': 1})
        self.assertTrue(result['truncated'])
        self.assertIn('_Atom_chem_shift.Val', result['nmrstar'])
        self.assertIn('54.5', result['nmrstar'])
        self.assertNotIn('55.1', result['nmrstar'])

    def test_missing_entry(self):
        self.assertIn("'999' does not exist", self.error('get_entry', {'entry_id': '999'}))


if __name__ == '__main__':
    unittest.main()
