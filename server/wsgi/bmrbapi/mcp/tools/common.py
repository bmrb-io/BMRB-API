""" Argument schemas and SQL building blocks shared by the chemical shift tools. """

from typing import Optional

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp.semantics import shift_list_conditions_sql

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
    'temperature_range_k': range_schema('Keep only shift lists measured at a temperature in this range, in K.'),
    'field_strength_range_mhz': range_schema(
        'Keep only shift lists with an experiment recorded at a field strength (1H frequency, MHz) in this '
        'range. A shift list recorded at several fields matches if any of them is in the range.'),
    'require_linked_experiments': {
        'type': 'boolean', 'default': False,
        'description': 'Field strengths normally come from the experiments linked to each shift list. Many '
                       'older entries link none, and then all spectrometers in the entry are used instead. '
                       'Set this to true to use only shift lists with linked experiments.'},
}

# The filters that need the shift list conditions joined in
CONDITION_FILTERS = ('ph_range', 'temperature_range_k', 'field_strength_range_mhz', 'require_linked_experiments')

DUPLICATE_POLICY = ('Duplicate records of the same atom in the same shift list are counted once when their '
                    'values agree. Atoms with conflicting values in the same shift list are left out, and '
                    'counted under %s.')

CONDITION_TABLES = ['Assigned_chem_shift_list', 'Sample_condition_variable', 'Chem_shift_experiment',
                    'Experiment', 'NMR_spectrometer']


def check_range(arguments: dict, name: str) -> None:
    if name in arguments and arguments[name][0] > arguments[name][1]:
        raise RequestException('%s must be [min, max] with min <= max.' % name)


def atom_name_condition(column: str, atom_names: list[str], params: dict, key: str = 'atoms') -> str:
    """ SQL matching a column against atom names, where "*" is a wildcard. Exact names use = ANY,
    which the (Comp_ID, Atom_ID) index can serve. """

    exact = [name.upper() for name in atom_names if '*' not in name]
    patterns = [name.upper().replace('_', r'\_').replace('%', r'\%').replace('*', '%')
                for name in atom_names if '*' in name]
    parts = []
    if exact:
        params[key + '_exact'] = exact
        parts.append('%s = ANY(%%(%s_exact)s)' % (column, key))
    if patterns:
        params[key + '_like'] = patterns
        parts.append('%s LIKE ANY(%%(%s_like)s)' % (column, key))
    return '(%s)' % ' OR '.join(parts)


def shift_filters(arguments: dict, params: dict, atom_names: Optional[list[str]] = None) -> list[str]:
    """ SQL conditions on macromolecules."Atom_chem_shift" AS cs for the shift-level filters. """

    conditions = []
    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        conditions.append('cs."Entry_ID" = ANY(%(entry_ids)s)')
    if 'residue_types' in arguments:
        params['residue_types'] = [r.upper() for r in arguments['residue_types']]
        conditions.append('cs."Comp_ID" = ANY(%(residue_types)s)')
    atom_names = atom_names if atom_names is not None else arguments.get('atom_names')
    if atom_names:
        conditions.append(atom_name_condition('cs."Atom_ID"', atom_names, params))
    if 'atom_types' in arguments:
        params['atom_types'] = arguments['atom_types']
        conditions.append('cs."Atom_type" = ANY(%(atom_types)s)')
    if 'ambiguity_codes' in arguments:
        params['ambiguity_codes'] = [str(code) for code in arguments['ambiguity_codes']]
        conditions.append('cs."Ambiguity_code" = ANY(%(ambiguity_codes)s)')
    if 'shift_range_ppm' in arguments:
        check_range(arguments, 'shift_range_ppm')
        params['shift_min'], params['shift_max'] = arguments['shift_range_ppm']
        # Written to match dbloader's index on CAST("Val" AS FLOAT)
        conditions.append('CAST(cs."Val" AS FLOAT) BETWEEN %(shift_min)s AND %(shift_max)s')
    return conditions


def condition_filters(arguments: dict, params: dict, alias: str = 'cond') -> list[str]:
    """ SQL conditions on the shift list conditions (shift_list_conditions_sql) AS `alias`. """

    conditions = []
    for name, column in (('ph_range', 'ph'), ('temperature_range_k', 'temperature_k')):
        if name in arguments:
            check_range(arguments, name)
            params[name + '_min'], params[name + '_max'] = arguments[name]
            conditions.append('%s.%s BETWEEN %%(%s_min)s AND %%(%s_max)s' % (alias, column, name, name))
    if 'field_strength_range_mhz' in arguments:
        check_range(arguments, 'field_strength_range_mhz')
        params['field_min'], params['field_max'] = arguments['field_strength_range_mhz']
        conditions.append('EXISTS (SELECT 1 FROM unnest(%s.field_strengths_mhz) AS f '
                          'WHERE f BETWEEN %%(field_min)s AND %%(field_max)s)' % alias)
    if arguments.get('require_linked_experiments'):
        conditions.append("%s.field_strength_source = 'shift list experiments'" % alias)
    return conditions


def needs_conditions(arguments: dict) -> bool:
    return any(arguments.get(name) for name in CONDITION_FILTERS)


def conditions_cte(arguments: dict, params: dict) -> str:
    """ The shift list conditions, limited to the requested entries when there are any. """

    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        return shift_list_conditions_sql('"Entry_ID" = ANY(%(entry_ids)s)')
    return shift_list_conditions_sql()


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
        if key.endswith('_range') or key.endswith('_ppm') or key.endswith('_k') or key.endswith('_mhz'):
            words.append('%s between %s and %s' % (label, value[0], value[1]))
        elif key == 'entry_ids' and len(value) > 10:
            words.append('%s in %d listed entries' % (label, len(value)))
        else:
            words.append('%s in %s' % (label, ', '.join(str(v).upper() for v in value)))
    if arguments.get('require_linked_experiments'):
        words.append('only shift lists with linked experiments')
    return words
