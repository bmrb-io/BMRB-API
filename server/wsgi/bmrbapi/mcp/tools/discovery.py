""" The tools for finding things: entries by what they are about, and the NMR-STAR categories and tags
that hold a kind of information. """

from collections import defaultdict

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.tools.entries import CATEGORY_NAME, resolve_name

# --------------------------------------------------------------------------------------------------------------
# search_entries
# --------------------------------------------------------------------------------------------------------------

# How alike a term must be to the query for the fallback on spelling, as the website's instant search has it
SIMILARITY = 0.5

# Each branch gives: id, tier (lower is better), rank (higher is better), matched_in, matched_text
_TEXT_MATCHES = """
SELECT c.id, 0 AS tier, ts_rank_cd(c.tsv, q.query)::float8 AS rank,
       'ID, title, citation or author' AS matched_in, NULL::text AS matched_text
FROM web.instant_cache AS c, (SELECT websearch_to_tsquery(%(query)s) AS query) AS q
WHERE c.tsv @@ q.query
UNION ALL
SELECT t.id, 1, 0, t.termname, t.term
FROM web.instant_extra_search_terms AS t, (SELECT websearch_to_tsquery(%(query)s) AS query) AS q
WHERE t.identical_term @@ q.query"""
_SPELLING_MATCHES = """
SELECT t.id, 2 AS tier, similarity(t.term, %(query)s)::float8 AS rank, t.termname AS matched_in, t.term AS matched_text
FROM web.instant_extra_search_terms AS t
WHERE t.term %% %(query)s"""

_SEARCH = """
WITH matches AS ({matches}),
     best AS (SELECT DISTINCT ON (id) * FROM matches ORDER BY id, tier, rank DESC, length(matched_text), matched_text)
SELECT c.id AS entry_id, c.title, c.sub_date::text AS submission_date,
       (SELECT array_agg(DISTINCT d->>'type' ORDER BY d->>'type')
          FROM jsonb_array_elements(CASE WHEN jsonb_typeof(c.data_types) = 'array' THEN c.data_types ELSE '[]' END) AS d
         WHERE d->>'type' IS NOT NULL) AS data_types,
       b.matched_in, left(b.matched_text, 200) AS matched_text, count(*) OVER () AS total
FROM best AS b JOIN web.instant_cache AS c ON c.id = b.id
WHERE c.is_metab = %(metabolomics)s
ORDER BY c.id = lower(%(query)s) DESC, b.tier, b.rank DESC, c.sub_date DESC NULLS LAST, length(c.id), c.id
LIMIT %(limit)s OFFSET %(offset)s"""


@tool(
    name='search_entries',
    title='Search for entries',
    description=(
        'Finds BMRB entries by free text: a protein or compound name, an author, words of a title or citation, a '
        'PubMed ID, a DOI and so on, as the search box of the BMRB website does. Every word must match; "quoted '
        'phrases", or, and -word to leave out also work. Titles, citations and authors come first, by relevance, '
        'then other fields such as molecule names; when nothing matches, terms spelled like the query are tried. '
        'Returns entry IDs with their title, submission date and kinds of data. A text match is not a list of all '
        'entries for a molecule: for that, take an entry from here to find_related_entries.'),
    input_schema={
        'type': 'object',
        'properties': {
            'query': {'type': 'string', 'minLength': 2, 'maxLength': 200, 'pattern': r'\S',
                      'description': 'What to look for, such as "ubiquitin" or "calmodulin -peptide".'},
            'database': {'type': 'string', 'enum': ['macromolecules', 'metabolomics'], 'default': 'macromolecules'},
            'limit': {'type': 'integer', 'minimum': 1, 'maximum': 200, 'default': 25},
            'offset': {'type': 'integer', 'minimum': 0, 'default': 0},
        },
        'required': ['query'],
        'additionalProperties': False,
    })
def search_entries(arguments: dict) -> dict:
    params = {'query': arguments['query'].strip(), 'metabolomics': arguments['database'] == 'metabolomics',
              'limit': arguments['limit'], 'offset': arguments['offset']}
    if '\x00' in params['query']:
        raise RequestException('The query cannot contain null characters.')

    with read_only_cursor() as cur:
        cur.execute(_SEARCH.format(matches=_TEXT_MATCHES), params)
        rows = cur.fetchall()
        by_spelling = False
        if not rows and not arguments['offset']:
            cur.execute("SELECT set_config('pg_trgm.similarity_threshold', %s, true)", [str(SIMILARITY)])
            cur.execute(_SEARCH.format(matches=_SPELLING_MATCHES), params)
            rows = cur.fetchall()
            by_spelling = bool(rows)

        total = rows[0]['total'] if rows else 0
        through = arguments['offset'] + len(rows)
        columns = ['entry_id', 'title', 'submission_date', 'data_types', 'matched_in', 'matched_text']
        result = {
            'columns': columns, 'rows': [[row[name] for name in columns] for row in rows],
            'returned': len(rows), 'total': total, 'truncated': through < total,
            # Spelling matches aren't paged: a next page would look for text matches again
            'next_offset': through if through < total and not by_spelling else None,
            'matched_by_spelling': by_spelling,
        }
        notes = ['matched_in says which field matched, and matched_text its text when it isn\'t the title, a '
                 'citation or an author.']
        if by_spelling:
            notes.append('Nothing contains the query, so these are entries with a term spelled like it: check that '
                         'they are what was meant.')
        result['provenance'] = provenance(
            cur, 'search_entries', arguments, ['web.instant_cache', 'web.instant_extra_search_terms'],
            counting_unit='one row per entry', database=arguments['database'], notes=notes)
    return result


# --------------------------------------------------------------------------------------------------------------
# describe_nmrstar
# --------------------------------------------------------------------------------------------------------------

MAX_VALUES = 25
MAX_FOUND = 60

# The dictionary's tags that the archive's tables have as columns. approximate_rows is the planner's estimate:
#  negative when a table was never analyzed, which is given as null
_TAGS = """
SELECT i.tagcategory, i.tagfield, i.originalcategory, i.dictionaryseq, i.loopflag,
       coalesce(nullif(i.description, ''), i.definition, '') AS definition,
       CASE WHEN c.reltuples >= 0 THEN c.reltuples::bigint END AS approximate_rows
FROM dict.adit_item_tbl AS i
JOIN pg_namespace AS n ON n.nspname = %(schema)s
JOIN pg_class AS c ON c.relnamespace = n.oid AND c.relname = i.tagcategory AND c.relkind = 'r'
JOIN pg_attribute AS a ON a.attrelid = c.oid AND a.attname = i.tagfield AND a.attnum > 0 AND NOT a.attisdropped
WHERE coalesce(i.internalflag, '') <> 'Y'"""


def _search_tags(cur, schema: str, words: list) -> dict:
    params = {'schema': schema, 'limit': MAX_FOUND}
    conditions, in_name = [], []
    for position, word in enumerate(words):
        key = 'word%d' % position
        params[key] = '%' + word.replace('\\', '\\\\').replace('%', r'\%').replace('_', r'\_') + '%'
        name = "(t.tagcategory || '.' || t.tagfield) ILIKE %({0})s".format(key)
        in_name.append(name)
        conditions.append('({0} OR t.definition ILIKE %({1})s)'.format(name, key))
    cur.execute("""
WITH t AS ({tags})
SELECT t.tagcategory, t.tagfield, t.definition, t.approximate_rows, count(*) OVER () AS total
FROM t WHERE {where}
ORDER BY coalesce(t.approximate_rows, 1) > 0 DESC, ({in_name}) DESC, t.approximate_rows DESC NULLS LAST, t.dictionaryseq
LIMIT %(limit)s""".format(tags=_TAGS, where=' AND '.join(conditions), in_name=' AND '.join(in_name)), params)
    rows = cur.fetchall()
    total = rows[0]['total'] if rows else 0
    return {'columns': ['category', 'tag', 'approximate_rows', 'definition'],
            'rows': [[r['tagcategory'], r['tagfield'], r['approximate_rows'], r['definition']] for r in rows],
            'total': total, 'truncated': total > len(rows)}


def _describe_category(cur, schema: str, name: str) -> dict:
    cur.execute('SELECT DISTINCT tagcategory FROM (%s) AS t ORDER BY 1' % _TAGS, {'schema': schema})
    category = resolve_name(name.lstrip('_'), [row['tagcategory'] for row in cur.fetchall()], 'category')
    cur.execute("""
WITH t AS ({tags})
SELECT t.*, v.allowed FROM t
LEFT JOIN LATERAL (SELECT array_agg(DISTINCT e.val ORDER BY e.val) AS allowed
                     FROM dict.enumerations AS e WHERE e.seq = t.dictionaryseq AND e.val IS NOT NULL) AS v ON true
WHERE t.tagcategory = %(category)s ORDER BY t.dictionaryseq""".format(tags=_TAGS),
                {'schema': schema, 'category': category})
    rows = cur.fetchall()
    tags = []
    for row in rows:
        described = {'tag': row['tagfield'], 'definition': row['definition']}
        if row['allowed']:
            described['common_values'] = row['allowed'][:MAX_VALUES]
            if len(row['allowed']) > MAX_VALUES:
                described['common_values_total'] = len(row['allowed'])
        tags.append(described)
    return {'category': category, 'saveframe_category': rows[0]['originalcategory'],
            'is_loop': rows[0]['loopflag'] == 'Y', 'approximate_rows': rows[0]['approximate_rows'], 'tags': tags}


def _list_categories(cur, schema: str) -> dict:
    cur.execute("""
SELECT tagcategory, (array_agg(originalcategory ORDER BY dictionaryseq))[1] AS saveframe,
       max(approximate_rows) AS approximate_rows
FROM ({tags}) AS t GROUP BY tagcategory ORDER BY min(dictionaryseq)""".format(tags=_TAGS), {'schema': schema})
    listed, empty = defaultdict(dict), 0
    for row in cur.fetchall():
        if row['approximate_rows'] == 0:
            empty += 1
        else:
            listed[row['saveframe']][row['tagcategory']] = row['approximate_rows']
    return {'saveframe_categories': listed, 'categories_left_out_as_empty': empty}


@tool(
    name='describe_nmrstar',
    title='Find NMR-STAR categories and tags',
    description=(
        'Looks up the NMR-STAR dictionary, to find which category (table) and tags (columns) hold something '
        'before calling query_nmrstar. Give search for the tags whose name or definition has all of its words, '
        'such as "isotope label"; or category for every tag of one category, with its definition and the values '
        'the dictionary lists for it; or neither for all categories that have data, by saveframe category, with '
        'their approximate numbers of rows. Search tries the words as they are, so use word stems ("label" also '
        'finds "labeling").'),
    input_schema={
        'type': 'object',
        'properties': {
            'search': {'type': 'string', 'minLength': 2, 'maxLength': 100, 'pattern': r'\S',
                       'description': 'Words to look for in tag names and definitions.'},
            'category': {'type': 'string', 'pattern': CATEGORY_NAME,
                         'description': 'An NMR-STAR category, such as "Sample_component".'},
            'database': {'type': 'string', 'enum': ['macromolecules', 'metabolomics'], 'default': 'macromolecules'},
        },
        'additionalProperties': False,
    })
def describe_nmrstar(arguments: dict) -> dict:
    if 'search' in arguments and 'category' in arguments:
        raise RequestException('Give either search or category, not both.')
    schema = arguments['database']
    with read_only_cursor() as cur:
        if 'search' in arguments:
            if '\x00' in arguments['search']:
                raise RequestException('The search cannot contain null characters.')
            result = _search_tags(cur, schema, arguments['search'].split()[:10])
            unit = 'one row per tag'
        elif 'category' in arguments:
            result = _describe_category(cur, schema, arguments['category'])
            unit = 'one item per tag of the category'
        else:
            result = _list_categories(cur, schema)
            unit = 'one item per category'
        result['provenance'] = provenance(
            cur, 'describe_nmrstar', arguments, ['dict.adit_item_tbl', 'dict.enumerations'],
            counting_unit=unit, database=schema,
            notes=['Definitions are the NMR-STAR dictionary\'s. Depositors\' values don\'t always follow it: count '
                   'the values a tag really has with query_nmrstar\'s count_by before filtering on one.',
                   'approximate_rows is the database\'s estimate of the rows in the category; null is unknown.'])
    return result
