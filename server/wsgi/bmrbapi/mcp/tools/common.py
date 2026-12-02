""" Argument schemas and SQL building blocks shared by the chemical shift tools.

The shift tools read web.chem_shifts, the materialized view the /search/chemical_shifts endpoint
uses (built by dbloader's webapi.sql): Atom_chem_shift with numeric types and the pH and
temperature of each shift list already joined in, and indexes on residue, atom, element, value, pH
and temperature. It covers both archives; every query here keeps to the macromolecules rows.
Field strengths aren't in it, so they are joined in separately (semantics.shift_list_fields_sql).
"""

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp.semantics import IMPLAUSIBLE_TEMPERATURE_K, shift_list_fields_sql

# Macromolecule entries only, for now: the metabolomics archive is a separate schema
ENTRY_IDS = {
    'type': 'array', 'items': {'type': 'string', 'pattern': '^[0-9]{1,6}$'}, 'minItems': 1, 'maxItems': 2000,
    'description': 'BMRB entry IDs, such as "15000". Only macromolecule entries are supported.',
}
RESIDUE_TYPES = {
    'type': 'array', 'items': {'type': 'string', 'pattern': '^[A-Za-z0-9]{1,5}$'}, 'minItems': 1, 'maxItems': 30,
    'description': 'Residue (chemical component) codes, such as "PHE" or "TYR". Matched case-insensitively.',
}
ATOM_NAMES = {
    'type': 'array', 'items': {'type': 'string', 'pattern': r'^[A-Za-z0-9\'"*]{1,8}$'}, 'minItems': 1,
    'maxItems': 40,
    'description': 'Atom names as deposited (IUPAC), such as "HD1" or "CA". "*" matches any characters, so '
                   '"HD*" also finds HD1, HD2 and the pseudo-atom names some depositors use. The results '
                   'report which names matched.',
}
AMBIGUITY_CODES = {
    'type': 'array', 'items': {'type': 'integer', 'enum': [1, 2, 3, 4, 5, 6, 9]}, 'minItems': 1,
    'description': 'Keep only shifts with these ambiguity codes.',
}


def range_schema(description: str) -> dict:
    return {'type': 'array', 'items': {'type': 'number'}, 'minItems': 2, 'maxItems': 2,
            'description': description + ' Given as [min, max], inclusive.'}


FILTER_PROPERTIES = {
    'entry_ids': ENTRY_IDS,
    'residue_types': RESIDUE_TYPES,
    'atom_names': ATOM_NAMES,
    'atom_types': {'type': 'array', 'items': {'type': 'string', 'enum': ['H', 'C', 'N', 'O', 'P', 'F', 'S', 'D']},
                   'minItems': 1, 'description': 'Keep only these elements.'},
    'ambiguity_codes': AMBIGUITY_CODES,
    'shift_range_ppm': range_schema('Keep only shifts in this range, in ppm.'),
    'ph_range': range_schema('Keep only shift lists measured at a pH in this range.'),
    'temperature_range_k': range_schema(
        'Keep only shift lists measured at a temperature in this range, in K. Only temperatures deposited '
        'as a plain number in K are known here; the few given in °C are not converted.'),
    'field_strength_range_mhz': range_schema(
        'Keep only shift lists with an experiment recorded at a field strength (1H frequency, MHz) in this '
        'range. A shift list recorded at several fields matches if any of them is in the range.'),
    'require_linked_experiments': {
        'type': 'boolean', 'default': False,
        'description': 'Field strengths normally come from the experiments linked to each shift list. Many '
                       'older entries link none, and then all spectrometers in the entry are used instead. '
                       'Set this to true to use only shift lists with linked experiments.'},
}

# The filters that need field strengths joined in
FIELD_FILTERS = ('field_strength_range_mhz', 'require_linked_experiments')

DUPLICATE_POLICY = ('Duplicate records of the same atom in the same shift list are counted once when their '
                    'values agree. Atoms with conflicting values in the same shift list are left out, and '
                    'counted under %s.')

SHIFT_TABLES = ['Atom_chem_shift', 'Assigned_chem_shift_list', 'Sample_condition_variable']
FIELD_TABLES = ['Chem_shift_experiment', 'Experiment', 'NMR_spectrometer']
CONDITION_TABLES = ['Assigned_chem_shift_list', 'Sample_condition_variable'] + FIELD_TABLES


def column(name: str, alias: str = 'cs') -> str:
    """ A web.chem_shifts column, named as in Atom_chem_shift: column('Entry_ID'). """

    return '%s."Atom_chem_shift.%s"' % (alias, name)


PH = 'cs."Sample_conditions.pH"'
TEMPERATURE = 'cs."Sample_conditions.Temperature_K"'
TEMPERATURE_FLAG = ("CASE WHEN {t} < {limit} THEN 'recorded in K but below {limit} K; probably °C' END"
                    .format(t=TEMPERATURE, limit=IMPLAUSIBLE_TEMPERATURE_K))

# Joins web.chem_shifts AS cs to the field strengths of its shift list (shift_list_fields_sql AS f)
FIELDS_ON = 'f.entry_id = {entry} AND f.list_id = {list}::text'.format(
    entry=column('Entry_ID'), list=column('Assigned_chem_shift_list_ID'))


def check_range(arguments: dict, name: str) -> None:
    if name in arguments and arguments[name][0] > arguments[name][1]:
        raise RequestException('%s must be [min, max] with min <= max.' % name)


def atom_name_condition(sql_column: str, atom_names: list[str], params: dict, key: str = 'atoms') -> str:
    """ SQL matching a column against atom names, where "*" is a wildcard. web.chem_shifts has a
    trigram index on Atom_ID, which serves the LIKE patterns. """

    exact = [name.upper() for name in atom_names if '*' not in name]
    patterns = [name.upper().replace('_', r'\_').replace('%', r'\%').replace('*', '%')
                for name in atom_names if '*' in name]
    parts = []
    if exact:
        params[key + '_exact'] = exact
        parts.append('%s = ANY(%%(%s_exact)s)' % (sql_column, key))
    if patterns:
        params[key + '_like'] = patterns
        parts.append('%s LIKE ANY(%%(%s_like)s)' % (sql_column, key))
    return '(%s)' % ' OR '.join(parts)


def shift_filters(arguments: dict, params: dict, atom_names: list[str] = None) -> list[str]:
    """ SQL conditions on web.chem_shifts AS cs, for every filter except field strength. """

    conditions = ["cs.database = 'macromolecules'"]
    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        conditions.append('%s = ANY(%%(entry_ids)s)' % column('Entry_ID'))
    if 'residue_types' in arguments:
        params['residue_types'] = [r.upper() for r in arguments['residue_types']]
        conditions.append('%s = ANY(%%(residue_types)s)' % column('Comp_ID'))
    atom_names = atom_names if atom_names is not None else arguments.get('atom_names')
    if atom_names:
        conditions.append(atom_name_condition(column('Atom_ID'), atom_names, params))
    if 'atom_types' in arguments:
        params['atom_types'] = arguments['atom_types']
        conditions.append('%s = ANY(%%(atom_types)s)' % column('Atom_type'))
    if 'ambiguity_codes' in arguments:
        params['ambiguity_codes'] = arguments['ambiguity_codes']
        conditions.append('%s = ANY(%%(ambiguity_codes)s)' % column('Ambiguity_code'))
    for name, sql_column in (('shift_range_ppm', column('Val')), ('ph_range', PH),
                             ('temperature_range_k', TEMPERATURE)):
        if name in arguments:
            check_range(arguments, name)
            params[name + '_min'], params[name + '_max'] = arguments[name]
            conditions.append('%s BETWEEN %%(%s_min)s AND %%(%s_max)s' % (sql_column, name, name))
    return conditions


def field_filters(arguments: dict, params: dict) -> list[str]:
    """ SQL conditions on the field strengths (shift_list_fields_sql AS f). """

    conditions = []
    if 'field_strength_range_mhz' in arguments:
        check_range(arguments, 'field_strength_range_mhz')
        params['field_min'], params['field_max'] = arguments['field_strength_range_mhz']
        conditions.append('EXISTS (SELECT 1 FROM unnest(f.field_strengths_mhz) AS field '
                          'WHERE field BETWEEN %(field_min)s AND %(field_max)s)')
    if arguments.get('require_linked_experiments'):
        conditions.append("f.field_strength_source = 'shift list experiments'")
    return conditions


def needs_field_filter(arguments: dict) -> bool:
    return any(arguments.get(name) for name in FIELD_FILTERS)


def fields_cte(arguments: dict, params: dict) -> str:
    """ Field strengths per shift list, limited to the requested entries when there are any. """

    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        return shift_list_fields_sql('"Entry_ID" = ANY(%(entry_ids)s)')
    return shift_list_fields_sql()


def describe_filters(arguments: dict) -> list[str]:
    """ The filters in words, for the provenance notes. """

    words = []
    labels = {'entry_ids': 'Entry_ID', 'residue_types': 'Comp_ID', 'atom_names': 'Atom_ID',
              'atom_types': 'Atom_type', 'ambiguity_codes': 'Ambiguity_code', 'shift_range_ppm': 'shift (ppm)',
              'ph_range': 'pH', 'temperature_range_k': 'temperature (K)',
              'field_strength_range_mhz': 'field strength (MHz)'}
    for key, label in labels.items():
        if key not in arguments:
            continue
        value = arguments[key]
        if key in ('shift_range_ppm', 'ph_range', 'temperature_range_k', 'field_strength_range_mhz'):
            words.append('%s between %s and %s' % (label, value[0], value[1]))
        elif key == 'entry_ids' and len(value) > 10:
            words.append('%s in %d listed entries' % (label, len(value)))
        else:
            words.append('%s in %s' % (label, ', '.join(str(v).upper() for v in value)))
    if arguments.get('require_linked_experiments'):
        words.append('only shift lists with linked experiments')
    return words
