#!/usr/bin/env python3
""" Tests for search_entries and describe_nmrstar, against small tables built as dbloader (webapi.sql) and
the dictionary's scripts (sql_dictionary_tables.sql) build them.

Run from server/wsgi:  python -m unittest discover -s bmrbapi/mcp/tests -t .

See fixture.py for what they need.
"""

import json
import unittest

import psycopg

from bmrbapi.mcp.tests.fixture import FixtureTestCase

EXTRA_TABLES = """
CREATE TABLE web.instant_cache (id varchar(12) PRIMARY KEY, title text, citations text[], authors text[], link text,
                                sub_date date, is_metab boolean, data_types jsonb, tsv tsvector);
CREATE TABLE web.instant_extra_search_terms (id varchar(12), term text, termname text, identical_term tsvector);
CREATE SCHEMA dict;
CREATE TABLE dict.adit_item_tbl (dictionaryseq integer PRIMARY KEY, originalcategory text, tagcategory text,
                                 tagfield text, loopflag text, internalflag text, description text, definition text);
CREATE TABLE dict.enumerations (seq integer, val text);
"""
# id, title, citations, authors, date, metabolomics, data types
ENTRIES = [
    ('501', 'Ubiquitin at pH 7', ['Dynamics of ubiquitin'], ['Ann Smith'], '2001-01-01', False,
     [{'type': 'assigned_chemical_shifts', 'count': '1'}, {'type': 'order_parameters', 'count': '2'}]),
    ('502', 'A complex', ['Binding'], ['Bo Jones'], '2010-01-01', False, [{'type': None, 'count': None}]),
    ('503', 'Lysozyme and ubiquitin', None, ['Ann Smith'], '2005-01-01', False, None),
    ('bmse000001', 'Ubiquitin-like metabolite', None, None, '2006-01-01', True, None),
]
TERMS = [('502', 'ubiquitin', 'Entity name', True), ('501', 'ubiquitin', 'Entity name', True),
         ('503', 'calmodulin', 'Entity name', False)]
# seq, saveframe category, category, tag, loop, internal, description, definition
TAGS = [
    (1, 'sample', 'Sample', 'ID', 'N', '', '', 'Identifier of the sample.'),
    (2, 'sample', 'Sample_component', 'Isotopic_labeling', 'Y', None, '', 'The isotope labeling pattern.'),
    (3, 'sample', 'Sample_component', 'Type', 'Y', '', 'Role in the sample.', 'not this one'),
    (4, 'sample', 'Sample_component', 'Sf_ID', 'Y', 'Y', '', 'Internal isotope thing.'),
    (5, 'sample', 'Isotope_label', 'Pattern', 'Y', '', '', 'In a category without rows.'),
    (6, 'sample', 'Not_a_table', 'Isotope', 'Y', '', '', 'Not in the database.'),
]


class DiscoveryTests(FixtureTestCase):

    DATABASE = 'bmrbapi_mcp_discovery_tests'
    TABLES = {'Sample': ['ID'], 'Sample_component': ['Isotopic_labeling', 'Type', 'Sf_ID'], 'Isotope_label': ['Pattern']}
    ROWS = {'Sample': [('1',)], 'Sample_component': [('[U-13C]', 'protein', '7'), ('none', 'buffer', '7')]}

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        with psycopg.connect(dbname=cls.DATABASE) as conn, conn.cursor() as cur:
            cur.execute(EXTRA_TABLES)
            cur.executemany("INSERT INTO web.instant_cache VALUES (%s, %s, %s, %s, 'link', %s, %s, %s)",
                            [entry[:6] + (json.dumps(entry[6]) if entry[6] else None,) for entry in ENTRIES])
            cur.execute("""UPDATE web.instant_cache SET tsv = setweight(to_tsvector(id), 'A') ||
                setweight(to_tsvector(coalesce(array_to_string(authors, ' '), '')), 'B') ||
                setweight(to_tsvector(title), 'C') ||
                setweight(to_tsvector(coalesce(array_to_string(citations, ' '), '')), 'D')""")
            cur.executemany('INSERT INTO web.instant_extra_search_terms VALUES '
                            '(%s, %s, %s, CASE WHEN %s THEN to_tsvector(%s) END)',
                            [(i, term, name, exact, term) for i, term, name, exact in TERMS])
            cur.executemany('INSERT INTO dict.adit_item_tbl VALUES (%s, %s, %s, %s, %s, %s, %s, %s)', TAGS)
            cur.executemany('INSERT INTO dict.enumerations VALUES (3, %s)', [('v%02d' % n,) for n in range(30)])
            cur.execute('ANALYZE')

    # search_entries

    def test_search(self):
        result = self.call('search_entries', {'query': 'ubiquitin'})
        found = self.records(result)
        # Title and citation, then title, then only an entity name; each entry once; not the metabolite
        self.assertEqual([r['entry_id'] for r in found], ['501', '503', '502'])
        self.assertEqual((found[0]['submission_date'], found[0]['data_types'], found[0]['matched_text']),
                         ('2001-01-01', ['assigned_chemical_shifts', 'order_parameters'], None))
        self.assertEqual((found[2]['matched_in'], found[2]['matched_text'], found[2]['data_types']),
                         ('Entity name', 'ubiquitin', None))
        self.assertEqual((result['total'], result['truncated'], result['matched_by_spelling']), (3, False, False))

    def test_search_syntax_ids_and_databases(self):
        def ids(query, **more):
            return [r['entry_id'] for r in self.records(self.call('search_entries', dict(more, query=query)))]

        self.assertEqual(ids('ubiquitin smith -lysozyme'), ['501'])
        self.assertEqual(ids(' 502 '), ['502'])
        self.assertEqual(ids('ubiquitin', database='metabolomics'), ['bmse000001'])
        self.assertEqual(ids('nothing like it'), [])
        # Characters that mean something to SQL, LIKE or a text search
        for query in ("it's 100% (a|b) & \\ :*", '""', '%s %(x)s'):
            ids(query)

    def test_search_paging(self):
        first = self.call('search_entries', {'query': 'ubiquitin', 'limit': 2})
        self.assertEqual((first['returned'], first['total'], first['next_offset']), (2, 3, 2))
        rest = self.call('search_entries', {'query': 'ubiquitin', 'limit': 2, 'offset': 2})
        self.assertEqual((self.records(rest)[0]['entry_id'], rest['next_offset']), ('502', None))

    def test_search_by_spelling_when_nothing_matches(self):
        result = self.call('search_entries', {'query': 'calmodulim'})
        self.assertEqual([(r['entry_id'], r['matched_text']) for r in self.records(result)], [('503', 'calmodulin')])
        self.assertTrue(result['matched_by_spelling'])

    # describe_nmrstar

    def test_search_tags(self):
        result = self.call('describe_nmrstar', {'search': 'isotop label'})
        # One category has no rows, so it comes last; internal tags and tags without a table are left out
        self.assertEqual([(r['category'], r['tag'], r['approximate_rows']) for r in self.records(result)],
                         [('Sample_component', 'Isotopic_labeling', 2), ('Isotope_label', 'Pattern', 0)])
        self.assertEqual(self.call('describe_nmrstar', {'search': '100%'})['total'], 0)

    def test_describe_a_category(self):
        result = self.call('describe_nmrstar', {'category': '_sample_COMPONENT'})
        self.assertEqual((result['category'], result['saveframe_category'], result['is_loop'], result['approximate_rows']),
                         ('Sample_component', 'sample', True, 2))
        labeling, role = result['tags']
        self.assertEqual(labeling, {'tag': 'Isotopic_labeling', 'definition': 'The isotope labeling pattern.'})
        self.assertEqual((role['definition'], len(role['common_values']), role['common_values_total']),
                         ('Role in the sample.', 25, 30))
        self.assertIn('Did you mean: Sample_component', self.error('describe_nmrstar', {'category': 'Sample_components'}))

    def test_list_categories(self):
        result = self.call('describe_nmrstar', {})
        self.assertEqual(result['saveframe_categories'], {'sample': {'Sample': 1, 'Sample_component': 2}})
        self.assertEqual(result['categories_left_out_as_empty'], 1)
        self.assertIn('either', self.error('describe_nmrstar', {'search': 'isotope', 'category': 'Sample'}))


if __name__ == '__main__':
    unittest.main()
