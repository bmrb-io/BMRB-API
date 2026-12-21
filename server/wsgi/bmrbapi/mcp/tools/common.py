""" Argument schemas and SQL building blocks shared by the chemical shift tools.

The shift tools read web.chem_shifts, the materialized view the /search/chemical_shifts endpoint
uses (built by dbloader's webapi.sql): Atom_chem_shift with numeric types and the pH and
temperature of each shift list already joined in, and indexes on residue, atom, element, value, pH
and temperature. It covers both archives; every query here keeps to the macromolecules rows.
Field strengths aren't in it, so they are joined in separately (semantics.shift_list_fields_sql).
"""

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp.quality import QUALITY_PROPERTIES, quality_conditions
from bmrbapi.mcp.semantics import (D2O_ONLY_PERCENT, GLASOE_LONG, IMPLAUSIBLE_TEMPERATURE_K, KREZEL_BAL,
                                   shift_list_fields_sql, shift_list_ph_sql)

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
    'ph_range': range_schema('Keep only shift lists measured at a pH in this range: the H2O-equivalent pH, with '
                             'pH* and pD values converted (see the notes).'),
    'temperature_range_k': range_schema(
        'Keep only shift lists measured at a temperature in this range, in K (temperatures deposited in °C '
        'are converted).'),
    'field_strength_range_mhz': range_schema(
        'Keep only shift lists with an experiment recorded at a field strength (1H frequency, MHz) in this '
        'range. A shift list recorded at several fields matches if any of them is in the range.'),
    'require_linked_experiments': {
        'type': 'boolean', 'default': False,
        'description': 'Field strengths normally come from the experiments linked to each shift list. Many '
                       'older entries link none, and then all spectrometers in the entry are used instead. '
                       'Set this to true to use only shift lists whose own linked experiments give a field '
                       'strength (lists whose experiments name no readable field are left out too).'},
    **QUALITY_PROPERTIES,
}

# The filters that need field strengths joined in
FIELD_FILTERS = ('field_strength_range_mhz', 'require_linked_experiments')

# Temperature bins, for the tools that group by temperature. Edges are at the origin plus multiples of the
#  width, so with the defaults' origin (0 °C) 10 K bins are the Celsius decades.
CELSIUS_ZERO_K = 273.15
# Temperatures are snapped to this grid (from the origin) before binning. Many are recorded as whole kelvin
#  (303 K) and others in °C (30 °C = 303.15 K): without it the two would fall either side of an edge.
TEMPERATURE_SNAP_K = 0.5
TEMPERATURE_BIN_PROPERTIES = {
    'temperature_bin_k': {
        'type': 'number', 'minimum': TEMPERATURE_SNAP_K, 'maximum': 100, 'default': 5,
        'description': 'For group_by temperature: the width of the temperature bins, in K (= °C). With 10, the '
                       'bins are 0-10 °C, 10-20 °C, 20-30 °C, ...'},
    'temperature_bin_origin_k': {
        'type': 'number', 'minimum': 0, 'maximum': 1000, 'default': CELSIUS_ZERO_K,
        'description': 'For group_by temperature: where the bins start, in K. Bins have edges at this value plus '
                       'multiples of temperature_bin_k, and include their lower edge but not their upper. The '
                       'default, 273.15 K, is 0 °C. Temperatures are first rounded to the nearest %s K from this '
                       'origin, so that one recorded as 303 K and one recorded as 30 °C (303.15 K) fall in the '
                       'same bin.' % TEMPERATURE_SNAP_K},
}
TEMPERATURE_BIN_ALIASES = ('temperature_k_from', 'temperature_k_to', 'temperature_c_from', 'temperature_c_to')


def temperature_bin_columns(temperature_sql: str, arguments: dict) -> list[tuple[str, str]]:
    """ (SQL, alias) for the edges of the temperature bin of `temperature_sql`, in K and in °C. The width
    and origin are written into the SQL as numeric literals (exact, so that 30 °C = 303.15 K lands on an
    edge exactly, and textually identical wherever the expression is repeated). """

    width, origin = (repr(float(arguments[name])) for name in ('temperature_bin_k', 'temperature_bin_origin_k'))
    lower = ('({o}::numeric + floor(round(({t} - {o}::numeric) / {s}::numeric) * {s}::numeric / {w}::numeric) '
             '* {w}::numeric)').format(t=temperature_sql, o=origin, w=width, s=repr(TEMPERATURE_SNAP_K))
    upper = '(%s + %s::numeric)' % (lower, width)
    celsius = repr(CELSIUS_ZERO_K)
    return list(zip((lower, upper, '(%s - %s::numeric)' % (lower, celsius),
                     '(%s - %s::numeric)' % (upper, celsius)), TEMPERATURE_BIN_ALIASES))


def temperature_bin_note(arguments: dict) -> str:
    return ('Temperature bins are %s K wide, from %s K (%s °C), and include their lower edge but not their upper; '
            'temperatures are rounded to the nearest %s K from there first, so that 303 K and 30 °C fall in the '
            'same bin. Each group gives its edges as temperature_k_from/temperature_k_to and '
            'temperature_c_from/temperature_c_to; shift lists without a temperature are grouped under null.'
            % (arguments['temperature_bin_k'], arguments['temperature_bin_origin_k'],
               round(arguments['temperature_bin_origin_k'] - CELSIUS_ZERO_K, 2), TEMPERATURE_SNAP_K))

DUPLICATE_POLICY = ('Duplicate records of the same atom in the same shift list are counted once when their '
                    'values agree. Atoms with conflicting values in the same shift list are left out, and '
                    'counted under %s.')

PH_NOTE = ('pH is the H2O equivalent, which ph_range filters and pH groups use: as deposited for a pH; a pH-meter '
           'reading in D2O (pH*: labelled so, or labelled pH in a shift list whose samples are all at least %d %% '
           'D2O) is converted by Krezel & Bal 2004, pH = %s pH* + %s; a pD is first taken back to its pH*, pD %s '
           '(Glasoe & Long 1960). ph_deposited is the number as deposited and ph_scale what it was read as '
           '(pH, pH* or pD); query_structure_geometry\'s bmrb_shift_lists applies the same rule.'
           % (D2O_ONLY_PERCENT, KREZEL_BAL['slope'], KREZEL_BAL['intercept'], GLASOE_LONG['intercept']))

SHIFT_TABLES = ['Atom_chem_shift', 'Assigned_chem_shift_list', 'Sample_condition_variable']
FIELD_TABLES = ['Chem_shift_experiment', 'Experiment', 'NMR_spectrometer']
# What the pH conversion reads, beyond the sample conditions: the samples' solvents
PH_TABLES = ['Chem_shift_experiment', 'Sample']
CONDITION_TABLES = ['Assigned_chem_shift_list', 'Sample_condition_variable'] + FIELD_TABLES + ['Sample']


def column(name: str, alias: str = 'cs') -> str:
    """ A web.chem_shifts column, named as in Atom_chem_shift: column('Entry_ID'). """

    return '%s."Atom_chem_shift.%s"' % (alias, name)


# The H2O-equivalent pH of a shift list, from shift_list_ph_sql AS p (ph_cte), joined with PH_ON
PH = 'p.ph'
TEMPERATURE = 'cs."Sample_conditions.Temperature_K"'
TEMPERATURE_FLAG = ("CASE WHEN {t} < {limit} THEN 'recorded in K but below {limit} K; probably °C' END"
                    .format(t=TEMPERATURE, limit=IMPLAUSIBLE_TEMPERATURE_K))

# Joins web.chem_shifts AS cs to the field strengths of its shift list (shift_list_fields_sql AS f)
FIELDS_ON = 'f.entry_id = {entry} AND f.list_id = {list}::text'.format(
    entry=column('Entry_ID'), list=column('Assigned_chem_shift_list_ID'))
# ... and to its pH (shift_list_ph_sql AS p)
PH_ON = 'p.entry_id = {entry} AND p.list_id = {list}::text'.format(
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


def shift_filters(arguments: dict, params: dict, atom_names: list[str] = None, quality: bool = True) -> list[str]:
    """ SQL conditions on web.chem_shifts AS cs, for every filter except field strength; without the
    filters on the kind of data (bmrbapi.mcp.quality) if not `quality`. A pH range is a condition on
    the shift list's pH (p, ph_cte), which the caller joins with PH_ON. """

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
    if quality:
        conditions += quality_conditions(arguments, params, column('Entry_ID'), column('Assigned_chem_shift_list_ID'),
                                         column('Entity_assembly_ID'), column('Comp_ID'))
    return conditions


def selected_lists_sql(arguments: dict, params: dict, atom_names: list[str] = None) -> str:
    """ SQL for the shift lists with shifts that pass every filter but those on the kind of data, for
    quality_report. """

    where = shift_filters(arguments, params, atom_names=atom_names, quality=False)
    ctes, joins = [], []
    if needs_field_filter(arguments):
        ctes.append('f AS (%s)' % fields_cte(arguments, params))
        joins.append('JOIN f ON ' + FIELDS_ON)
        where += field_filters(arguments, params)
    if 'ph_range' in arguments:
        ctes.append('p AS (%s)' % ph_cte(arguments, params))
        joins.append('JOIN p ON ' + PH_ON)
    return """{ctes} SELECT DISTINCT {entry}::text AS entry_id, {shift_list}::text AS list_id,
       {assembly}::text AS assembly_id, {comp} AS comp_id
FROM web.chem_shifts AS cs {joins} WHERE {where}""".format(
        ctes='WITH ' + ', '.join(ctes) if ctes else '', entry=column('Entry_ID'),
        shift_list=column('Assigned_chem_shift_list_ID'), assembly=column('Entity_assembly_ID'), comp=column('Comp_ID'),
        joins=' '.join(joins), where=' AND '.join(where))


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


def ph_cte(arguments: dict, params: dict) -> str:
    """ The pH per shift list (shift_list_ph_sql), limited to the requested entries when there are any. """

    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        return shift_list_ph_sql('"Entry_ID" = ANY(%(entry_ids)s)')
    return shift_list_ph_sql()


def describe_filters(arguments: dict) -> list[str]:
    """ The filters in words, for the provenance notes. """

    words = []
    labels = {'entry_ids': 'Entry_ID', 'residue_types': 'Comp_ID', 'atom_names': 'Atom_ID',
              'atom_types': 'Atom_type', 'ambiguity_codes': 'Ambiguity_code', 'shift_range_ppm': 'shift (ppm)',
              'ph_range': 'pH (H2O equivalent)', 'temperature_range_k': 'temperature (K)',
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
