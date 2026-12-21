""" The entry tools: parts of one NMR-STAR entry, and any NMR-STAR category across the archive. """

import copy
import decimal
import difflib

from psycopg import sql

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.tools.common import ENTRY_IDS
from bmrbapi.utils.querymod import get_database_from_entry_id, get_valid_entries_from_redis

CATEGORY_NAME = r'^_?[A-Za-z][A-Za-z0-9_]{0,79}$'
TAG_NAME = r'^[A-Za-z][A-Za-z0-9_]{0,79}$'


def _normalize_category(name: str) -> str:
    """ NMR-STAR categories are written with or without the leading underscore, and are case-insensitive. """

    return name.lstrip('_').lower()


# --------------------------------------------------------------------------------------------------------------
# get_entry
# --------------------------------------------------------------------------------------------------------------

def _loop_json(loop, max_rows: int) -> dict:
    return {'category': loop.category.lstrip('_'), 'tags': loop.tags, 'rows': loop.data[:max_rows],
            'total_rows': len(loop.data), 'truncated': len(loop.data) > max_rows}


def _saveframe_json(saveframe, max_rows: int, loop_filter=None) -> dict:
    return {'name': saveframe.name, 'category': saveframe.category,
            'tag_prefix': saveframe.tag_prefix.lstrip('_'),
            'tags': {name: value for name, value in saveframe.tags},
            'loops': [_loop_json(loop, max_rows) for loop in saveframe.loops
                      if loop_filter is None or _normalize_category(loop.category) in loop_filter]}


def _truncated_copy(item, max_rows: int):
    """ For NMR-STAR output: a saveframe or loop, with its loops cut to max_rows. """

    loops = item.loops if hasattr(item, 'loops') else [item]
    if all(len(loop.data) <= max_rows for loop in loops):
        return item
    item = copy.deepcopy(item)
    for loop in (item.loops if hasattr(item, 'loops') else [item]):
        loop.data = loop.data[:max_rows]
    return item


@tool(
    name='get_entry',
    title='Parts of a BMRB entry',
    description=(
        'Returns parts of one BMRB entry (NMR-STAR). Called with only entry_id, it lists the entry\'s '
        'saveframes and loops, with row counts, so you can choose what to fetch. Then ask for whole '
        'saveframes by category (such as "entry_information", "entity", "sample_conditions", '
        '"experiment_list", "assigned_chemical_shifts") or for individual loops by category (such as '
        '"Atom_chem_shift", "Experiment", "Sample_condition_variable"). Loops are cut to max_loop_rows. '
        'Works for metabolomics entries (bmse...) too. For values across many entries, use query_nmrstar.'),
    input_schema={
        'type': 'object',
        'properties': {
            'entry_id': {'type': 'string', 'pattern': '^([0-9]{1,6}|bm[a-z]{2}[0-9]{6})$',
                         'description': 'A BMRB entry ID, such as "15000" or "bmse000001".'},
            'saveframe_categories': {'type': 'array', 'minItems': 1, 'maxItems': 20,
                                     'items': {'type': 'string', 'pattern': CATEGORY_NAME}},
            'loop_categories': {'type': 'array', 'minItems': 1, 'maxItems': 20,
                                'items': {'type': 'string', 'pattern': CATEGORY_NAME}},
            'format': {'type': 'string', 'enum': ['json', 'nmrstar'], 'default': 'json',
                       'description': 'json gives tags and loops as structured data; nmrstar gives the text.'},
            'max_loop_rows': {'type': 'integer', 'minimum': 1, 'maximum': 5000, 'default': 200},
        },
        'required': ['entry_id'],
        'additionalProperties': False,
    })
def get_entry(arguments: dict) -> dict:
    entry_id = arguments['entry_id']
    entry = next(get_valid_entries_from_redis(entry_id))[1]
    max_rows = arguments['max_loop_rows']

    def first_tag(tag):
        values = entry.get_tag(tag)
        return values[0] if values else None

    result = {'entry_id': entry_id, 'title': first_tag('_Entry.Title'),
              'original_release_date': first_tag('_Entry.Original_release_date')}

    saveframe_filter = {_normalize_category(c) for c in arguments.get('saveframe_categories', [])}
    loop_filter = {_normalize_category(c) for c in arguments.get('loop_categories', [])}
    if not saveframe_filter and not loop_filter:
        result['saveframes'] = [
            {'name': saveframe.name, 'category': saveframe.category, 'tags': len(saveframe.tags),
             'loops': [{'category': loop.category.lstrip('_'), 'rows': len(loop.data)} for loop in saveframe.loops]}
            for saveframe in entry.frame_list]
    else:
        available_saveframes = {_normalize_category(saveframe.category) for saveframe in entry.frame_list}
        available_loops = {_normalize_category(loop.category) for saveframe in entry.frame_list
                           for loop in saveframe.loops}
        result['not_in_entry'] = (sorted(saveframe_filter - available_saveframes) +
                                  sorted(c for c in loop_filter if c not in available_loops))

        saveframes = [sf for sf in entry.frame_list if _normalize_category(sf.category) in saveframe_filter]
        # Loops asked for by themselves, from saveframes not already returned whole
        loop_saveframes = [sf for sf in entry.frame_list if _normalize_category(sf.category) not in saveframe_filter
                           and any(_normalize_category(loop.category) in loop_filter for loop in sf.loops)]
        if arguments['format'] == 'nmrstar':
            text = [str(_truncated_copy(sf, max_rows)) for sf in saveframes]
            text += [str(_truncated_copy(loop, max_rows)) for sf in loop_saveframes for loop in sf.loops
                     if _normalize_category(loop.category) in loop_filter]
            result['nmrstar'] = '\n'.join(text)
            # Of what is returned: every loop of a whole saveframe, only the loops asked for of the others
            result['truncated'] = any(len(loop.data) > max_rows for sf in saveframes for loop in sf.loops) or any(
                len(loop.data) > max_rows for sf in loop_saveframes for loop in sf.loops
                if _normalize_category(loop.category) in loop_filter)
        else:
            result['saveframes'] = [_saveframe_json(sf, max_rows) for sf in saveframes]
            result['loops'] = [dict(_loop_json(loop, max_rows), saveframe=sf.name) for sf in loop_saveframes
                               for loop in sf.loops if _normalize_category(loop.category) in loop_filter]

    result['provenance'] = provenance(
        None, 'get_entry', arguments, ['NMR-STAR entry %s' % entry_id],
        counting_unit='one entry', database=get_database_from_entry_id(entry_id),
        notes=['From the copy of the entry the BMRB API serves, which is reloaded when entries are released.'])
    return result


# --------------------------------------------------------------------------------------------------------------
# query_nmrstar
# --------------------------------------------------------------------------------------------------------------

OPERATORS = ('eq', 'ne', 'in', 'not_in', 'like', 'lt', 'le', 'gt', 'ge', 'between', 'is_null', 'not_null')
COMPARISONS = {'lt': '<', 'le': '<=', 'gt': '>', 'ge': '>='}
FILTER = {
    'type': 'object',
    'properties': {
        'tag': {'type': 'string', 'pattern': TAG_NAME},
        'op': {'type': 'string', 'enum': list(OPERATORS)},
        'value': {'type': ['string', 'number', 'array', 'null'],
                  'description': 'A list for in, not_in and between ([min, max]); nothing for is_null and not_null.'},
    },
    'required': ['tag', 'op'],
    'additionalProperties': False,
}


def _suggestions(name: str, available: list) -> list:
    """ The names most like one that doesn't exist: first those with every word of it (its first letters,
    so that "Shifts" finds Atom_chem_shift), then those spelled like it. """

    def likeness(candidate):
        return difflib.SequenceMatcher(None, name.lower(), candidate.lower()).ratio()

    stems = [word[:4].lower() for word in name.split('_') if len(word) > 2]
    with_words = [a for a in available if stems and all(stem in a.lower() for stem in stems)]
    by_lower = {a.lower(): a for a in available}
    alike = [by_lower[a] for a in difflib.get_close_matches(name.lower(), list(by_lower), n=5, cutoff=0.6)]
    return list(dict.fromkeys(sorted(with_words, key=likeness, reverse=True)[:8] + alike))[:10]


def resolve_name(name: str, available: list, what: str, where: str = '') -> str:
    """ The catalog's spelling of a category or tag name given in any case, or a helpful error. """

    for candidate in available:
        if candidate.lower() == name.lower():
            return candidate
    close = _suggestions(name, available)
    hint = ' Did you mean: %s?' % ', '.join(close) if close else ''
    if what == 'tag':
        listing = ' Its tags are: %s.' % ', '.join(available[:80])
    elif what == 'category':
        listing = ' describe_nmrstar searches the categories and tags by what they hold.'
    else:
        listing = ''
    raise RequestException('Unknown %s "%s"%s.%s%s' % (what, name, where, hint, listing))


def _value_condition(column: sql.Composable, numeric: bool, op: str, value, params: list) -> sql.Composable:
    """ SQL for one filter. Numbers are compared numerically, everything else as text. """

    text = sql.SQL('{}::text').format(column)
    as_number = sql.SQL('web.convert_to_numeric({}::text)').format(column)
    if op == 'is_null':
        return sql.SQL('({c} IS NULL OR {t} = \'\')').format(c=column, t=text)
    if op == 'not_null':
        return sql.SQL('({c} IS NOT NULL AND {t} <> \'\')').format(c=column, t=text)
    if op in ('in', 'not_in', 'between'):
        if not isinstance(value, list) or not value or (op == 'between' and len(value) != 2):
            raise RequestException('%s needs a list of values%s.' % (op, ' [min, max]' if op == 'between' else ''))
    elif value is None or isinstance(value, list):
        raise RequestException('%s needs a single value.' % op)

    values = value if isinstance(value, list) else [value]
    if any(v is None or isinstance(v, (list, dict)) for v in values):
        raise RequestException('The values of %s must be strings or numbers.' % op)
    is_number = all(isinstance(v, (int, float)) and not isinstance(v, bool) for v in values)
    target = as_number if is_number or (numeric and op in COMPARISONS) else text
    if target is as_number:
        # One type for every value (a list of 1 and 2.5 can't be sent as it is), and a clear error
        #  for a value that can't be compared with a number
        try:
            values = [decimal.Decimal(str(v)) for v in values]
        except decimal.InvalidOperation:
            raise RequestException('%s on a numeric tag needs a number, not "%s".' % (op, value))
        if not all(v.is_finite() for v in values):
            raise RequestException('The values of %s must be finite numbers.' % op)
    else:
        values = [str(v) for v in values]
    if op == 'like':
        params.append(str(value).replace('%', r'\%').replace('_', r'\_').replace('*', '%'))
        return sql.SQL('{} ILIKE %s').format(text)
    if op == 'between':
        params.extend(values)
        return sql.SQL('{} BETWEEN %s AND %s').format(target)
    if op in ('in', 'not_in'):
        params.append(values)
        return sql.SQL('{} {} ANY(%s)' if op == 'in' else 'NOT ({} {} ANY(%s))').format(target, sql.SQL('='))
    params.append(values[0])
    symbol = {'eq': '=', 'ne': '<>'}.get(op) or COMPARISONS[op]
    return sql.SQL('{} {} %s').format(target, sql.SQL(symbol))


@tool(
    name='query_nmrstar',
    title='Query any NMR-STAR category',
    description=(
        'Reads any NMR-STAR category (relational table) across the whole BMRB archive, such as "Entity", '
        '"Sample_component", "Experiment", "NMR_spectrometer", "Entity_db_link" or "Citation". Choose the '
        'tags (columns) to return, filter rows (eq, ne, in, not_in, like with * wildcards, lt, le, gt, ge, '
        'between, is_null, not_null; numbers compare numerically), restrict to entries, and page through the '
        'results; or set count_by to count rows per distinct combination of tags. describe_nmrstar finds the '
        'category and tags to use. Values are returned as deposited, as text, so the same thing can be spelled in '
        'several ways: count_by shows which.'),
    input_schema={
        'type': 'object',
        'properties': {
            'category': {'type': 'string', 'pattern': CATEGORY_NAME,
                         'description': 'The NMR-STAR category (table), with or without the leading underscore.'},
            'tags': {'type': 'array', 'minItems': 1, 'maxItems': 40, 'items': {'type': 'string', 'pattern': TAG_NAME},
                     'description': 'Tags (columns) to return. Default: all of them, which can be many: name the '
                                    'ones you need.'},
            'filters': {'type': 'array', 'maxItems': 10, 'items': FILTER},
            'entry_ids': {'type': 'array', 'minItems': 1, 'maxItems': 1000,
                          'items': {'type': 'string', 'pattern': '^(bm[a-z]{2})?[0-9]{1,6}$'},
                          'description': 'Entry IDs to restrict to, such as "15000" (or "bmse000001" with '
                                         'database "metabolomics").'},
            'database': {'type': 'string', 'enum': ['macromolecules', 'metabolomics'], 'default': 'macromolecules'},
            'count_by': {'type': 'array', 'minItems': 1, 'maxItems': 4, 'items': {'type': 'string', 'pattern': TAG_NAME},
                         'description': 'Instead of rows, count the rows per distinct combination of these tags.'},
            'distinct': {'type': 'boolean', 'default': False, 'description': 'Return each distinct row once.'},
            'order_by': {'type': 'array', 'minItems': 1, 'maxItems': 4, 'items': {'type': 'string', 'pattern': TAG_NAME},
                         'description': 'Tags to sort by. Default: entry ID, numerically.'},
            'limit': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 50},
            'offset': {'type': 'integer', 'minimum': 0, 'default': 0},
        },
        'required': ['category'],
        'additionalProperties': False,
    })
def query_nmrstar(arguments: dict) -> dict:
    schema = arguments['database']
    with read_only_cursor() as cur:
        # Names are checked against the catalog before they go anywhere near the SQL, as identifiers
        cur.execute("SELECT table_name FROM information_schema.tables WHERE table_schema = %s "
                    "AND table_type = 'BASE TABLE' ORDER BY 1", [schema])
        category = resolve_name(arguments['category'].lstrip('_'), [row['table_name'] for row in cur.fetchall()],
                            'category')
        cur.execute("SELECT column_name, data_type FROM information_schema.columns WHERE table_schema = %s "
                    "AND table_name = %s ORDER BY ordinal_position", [schema, category])
        columns = {row['column_name']: row['data_type'] for row in cur.fetchall()}
        available = list(columns)

        def tag(name):
            return resolve_name(name, available, 'tag', ' in %s' % category)

        entry_tag = 'Entry_ID' if 'Entry_ID' in columns else ('ID' if category == 'Entry' else None)
        table = sql.Identifier(schema, category)
        params, where = [], []
        if 'entry_ids' in arguments:
            if not entry_tag:
                raise RequestException('%s has no Entry_ID tag to restrict by entry.' % category)
            params.append(arguments['entry_ids'])
            where.append(sql.SQL('{} = ANY(%s)').format(sql.Identifier(entry_tag)))
        for item in arguments.get('filters', []):
            name = tag(item['tag'])
            where.append(_value_condition(sql.Identifier(name), columns[name] != 'text', item['op'],
                                          item.get('value'), params))
        where_sql = sql.SQL(' WHERE ') + sql.SQL(' AND ').join(where) if where else sql.SQL('')

        if 'count_by' in arguments:
            group = [tag(name) for name in arguments['count_by']]
            identifiers = sql.SQL(', ').join(sql.Identifier(name) for name in group)
            cur.execute(sql.SQL('SELECT {g}, count(*) AS row_count, count(*) OVER () AS group_total FROM {t}{w} '
                                'GROUP BY {g} ORDER BY count(*) DESC, {g} LIMIT %s OFFSET %s')
                        .format(g=identifiers, t=table, w=where_sql), params + [arguments['limit'], arguments['offset']])
            rows = cur.fetchall()
            total = rows[0]['group_total'] if rows else 0
            result = {'category': category, 'count_by': group,
                      'counts': [[row[name] for name in group] + [row['row_count']] for row in rows],
                      'total_groups': total}
        else:
            selected = [tag(name) for name in arguments['tags']] if 'tags' in arguments else available
            identifiers = sql.SQL(', ').join(sql.Identifier(name) for name in selected)
            if 'order_by' in arguments:
                order_tags = [tag(name) for name in arguments['order_by']]
                if arguments['distinct'] and not set(order_tags) <= set(selected):
                    raise RequestException('With distinct, order_by can only name tags that are returned (%s).'
                                           % ', '.join(selected[:40]))
                order = [sql.Identifier(name) for name in order_tags]
            elif entry_tag and entry_tag in selected:
                order = [sql.SQL('length({e}::text), {e}').format(e=sql.Identifier(entry_tag))]
            else:
                order = [sql.Identifier(selected[0])]
            # Sort numerically where the values are numbers, without failing on those that aren't
            order_sql = sql.SQL(', ').join(
                o if isinstance(o, sql.Composed) else sql.SQL('web.convert_to_numeric({o}::text), {o}').format(o=o)
                for o in order)
            source = (sql.SQL('(SELECT DISTINCT {c} FROM {t}{w}) AS d').format(c=identifiers, t=table, w=where_sql)
                      if arguments['distinct'] else sql.SQL('{t}{w}').format(t=table, w=where_sql))
            cur.execute(sql.SQL('SELECT {c}, count(*) OVER () AS total FROM {s} ORDER BY {o} LIMIT %s OFFSET %s')
                        .format(c=identifiers, s=source, o=order_sql), params + [arguments['limit'], arguments['offset']])
            rows = cur.fetchall()
            total = rows[0]['total'] if rows else 0
            result = {'category': category, 'tags': selected, 'rows': [[row[name] for name in selected] for row in rows]}

        through = arguments['offset'] + len(rows)
        result.update(returned=len(rows), total=total, truncated=through < total,
                      next_offset=through if through < total else None)
        result['provenance'] = provenance(
            cur, 'query_nmrstar', arguments, [category], database=schema,
            counting_unit=('one count per distinct combination of the count_by tags' if 'count_by' in arguments
                           else 'one row per row of the %s table%s' % (category, ' (distinct)' if arguments['distinct']
                                                                       else '')),
            notes=['Read from the BMRB relational database, which holds every NMR-STAR category of every released '
                   'entry as a table (the same data as the relational CSV files).'])
    return result
