""" The chemical shift tools: records, the conditions behind them, and statistics over them. """

from collections import defaultdict

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import prefer_hash_joins, read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.quality import (REFERENCING, REFERENCING_NOTE, SAMPLE_NOTE, check_available, describe_lists,
                                 needs_quality_filter, quality_notes, quality_report, quality_tables)
from bmrbapi.mcp.semantics import PH_COLUMNS, field_strength_mhz, shift_list_conditions_sql
from bmrbapi.mcp.tools.common import (CONDITION_TABLES, DUPLICATE_POLICY, ENTRY_IDS, FIELD_TABLES, FIELDS_ON,
                                      FILTER_PROPERTIES, PH, PH_NOTE, PH_ON, PH_TABLES, SHIFT_TABLES, TEMPERATURE,
                                      TEMPERATURE_BIN_PROPERTIES, TEMPERATURE_FLAG, column, describe_filters, field_filters, fields_cte,
                                      needs_field_filter, ph_cte, selected_lists_sql, shift_filters,
                                      temperature_bin_note,
                                      temperature_bin_columns)

SHIFT_LIST_KEY = {
    'type': 'object',
    'properties': {'entry_id': {'type': 'string', 'pattern': '^[0-9]{1,6}$'},
                   'assigned_chem_shift_list_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,4}$',
                                                   'minimum': 1}},
    'required': ['entry_id', 'assigned_chem_shift_list_id'],
    'additionalProperties': False,
}

CONDITION_COLUMNS = PH_COLUMNS + ('temperature_k', 'temperature_raw', 'temperature_flag', 'pressure_raw',
                     'ionic_strength_raw', 'field_strengths_mhz', 'field_strengths_raw', 'field_strength_source',
                     'experiment_count')

VIEW_NOTE = ('Read through web.chem_shifts, the BMRB API\'s view of Atom_chem_shift joined to the temperature '
             'of each shift list, which merges identical duplicate rows.')
TEMPERATURE_NOTE = ('Temperatures are in K; those deposited in °C are converted. Temperatures recorded in K but '
                    'below 150 K are flagged as probably °C, and not changed.')


def _require_some_filter(arguments: dict, names: tuple) -> None:
    if not any(arguments.get(name) for name in names):
        raise RequestException('Give at least one of: %s. Without them this would return the whole archive.' %
                               ', '.join(names))


def _as_int(value):
    """ IDs are stored as text; return them as integers where they are integers, as web.chem_shifts does. """

    return int(value) if isinstance(value, str) and value.isdigit() else value


# --------------------------------------------------------------------------------------------------------------
# get_experimental_conditions
# --------------------------------------------------------------------------------------------------------------

@tool(
    name='get_experimental_conditions',
    title='Experimental conditions of shift lists',
    description=(
        'Returns the conditions each assigned chemical shift list was measured under: pH (the H2O equivalent, '
        'with the value as deposited and the scale it was read as: pH, pH* or pD), temperature '
        '(converted to K), pressure, ionic strength, and the field strengths (1H frequency, MHz) of the '
        'experiments behind it. Give either entry_ids (every shift list in those entries) or shift_lists '
        '(specific lists, as returned by get_shift_records). A shift list often comes from several '
        'experiments recorded at different fields, so field_strengths_mhz is a list. Raw values are '
        'included next to the normalized ones, and implausible temperatures are flagged rather than '
        'corrected. Also says what kind of sample it was (solution or solid state, how folded, paramagnetic) and '
        'whether the list looks mis-referenced, with PANAV\'s offsets: check that before comparing shifts between '
        'entries.'),
    input_schema={
        'type': 'object',
        'properties': {
            'entry_ids': dict(ENTRY_IDS, maxItems=500),
            'shift_lists': {'type': 'array', 'items': SHIFT_LIST_KEY, 'minItems': 1, 'maxItems': 2000,
                            'description': 'Specific shift lists, as {entry_id, assigned_chem_shift_list_id}.'},
            'include_experiments': {
                'type': 'boolean', 'default': False,
                'description': 'Also list each experiment behind each shift list, with its spectrometer.'},
        },
        'additionalProperties': False,
    })
def get_experimental_conditions(arguments: dict) -> dict:
    _require_some_filter(arguments, ('entry_ids', 'shift_lists'))

    wanted = None
    entries = set(arguments.get('entry_ids', []))
    if 'shift_lists' in arguments:
        wanted = {(key['entry_id'], str(key['assigned_chem_shift_list_id'])) for key in arguments['shift_lists']}
        entries |= {entry for entry, _ in wanted}
    entries = sorted(entries, key=lambda e: (len(e), e))
    if len(entries) > 2000:
        raise RequestException('Ask about at most 2000 entries at a time.')

    with read_only_cursor() as cur:
        cur.execute(shift_list_conditions_sql('"Entry_ID" = ANY(%(entries)s)') +
                    ' ORDER BY length(acl."Entry_ID"), acl."Entry_ID", length(acl."ID"), acl."ID"',
                    {'entries': entries})
        rows = cur.fetchall()
        # Before the lists asked for are picked out: an entry whose other lists exist has shift lists
        found_entries = {row['entry_id'] for row in rows}
        if wanted is not None:
            explicit = set(arguments.get('entry_ids', []))
            rows = [row for row in rows if (row['entry_id'], row['list_id']) in wanted or row['entry_id'] in explicit]

        experiments = defaultdict(list)
        if arguments['include_experiments']:
            cur.execute("""
SELECT cse."Entry_ID" AS entry_id, cse."Assigned_chem_shift_list_ID" AS list_id,
       cse."Experiment_ID" AS experiment_id, exp."Name" AS name, cse."Sample_state" AS sample_state,
       {field} AS field_strength_mhz, spec."Field_strength" AS field_strength_raw,
       spec."Manufacturer" AS manufacturer, spec."Model" AS model
FROM macromolecules."Chem_shift_experiment" AS cse
LEFT JOIN macromolecules."Experiment" AS exp ON exp."Entry_ID" = cse."Entry_ID" AND exp."ID" = cse."Experiment_ID"
LEFT JOIN macromolecules."NMR_spectrometer" AS spec
       ON spec."Entry_ID" = exp."Entry_ID" AND spec."ID" = exp."NMR_spectrometer_ID"
WHERE cse."Entry_ID" = ANY(%(entries)s)
ORDER BY cse."Entry_ID", cse."Assigned_chem_shift_list_ID", web.convert_to_numeric(cse."Experiment_ID")
""".format(field=field_strength_mhz('spec."Field_strength"')), {'entries': entries})
            for row in cur.fetchall():
                key = (row.pop('entry_id'), row.pop('list_id'))
                row['experiment_id'] = _as_int(row['experiment_id'])
                experiments[key].append(row)

        kinds = describe_lists(cur, entries)
        assessed = all(kind['referencing'] is not None for kind in kinds.values())
        result = {
            'shift_lists': [],
            'count': len(rows),
            'entries_without_shift_lists': [entry for entry in entries if entry not in found_entries],
        }
        for row in rows:
            shift_list = {'entry_id': row['entry_id'], 'assigned_chem_shift_list_id': _as_int(row['list_id']),
                          'sample_condition_list_id': _as_int(row['sample_condition_list_id'])}
            shift_list.update((name, row[name]) for name in CONDITION_COLUMNS)
            shift_list.update(kinds[(row['entry_id'], row['list_id'])])
            if arguments['include_experiments']:
                shift_list['experiments'] = experiments.get((row['entry_id'], row['list_id']), [])
            result['shift_lists'].append(shift_list)
        if wanted is not None:
            found = {(row['entry_id'], row['list_id']) for row in rows}
            result['shift_lists_not_found'] = [{'entry_id': e, 'assigned_chem_shift_list_id': _as_int(l)}
                                               for e, l in sorted(wanted - found)]

        result['provenance'] = provenance(
            cur, 'get_experimental_conditions', arguments,
            CONDITION_TABLES + ['Entry', 'Entity', 'Entity_assembly', 'Assembly'] + ([REFERENCING] if assessed else []),
            counting_unit='one row per assigned chemical shift list',
            notes=['Temperatures given in °C are converted to K; values recorded in K but below 150 K are '
                   'flagged as probably °C and not changed.',
                   PH_NOTE,
                   'Field strengths are the 1H frequency in MHz, parsed from free text; text naming several '
                   'fields, or 0 (unknown), gives no value.',
                   'field_strength_source says whether field strengths come from the experiments linked to '
                   'the shift list, or from all spectrometers in the entry when none are linked.',
                   SAMPLE_NOTE + ' folding_states is by entity_assembly_id.',
                   REFERENCING_NOTE + ' An empty referencing means the list was not assessed (no protein shifts).'
                   if assessed else 'referencing is null because this database does not have the assessment yet; it is '
                                    'built by the next database reload.'])
    return result


# --------------------------------------------------------------------------------------------------------------
# get_shift_records
# --------------------------------------------------------------------------------------------------------------

@tool(
    name='get_shift_records',
    title='Chemical shift records',
    description=(
        'Finds assigned chemical shifts across the BMRB archive. Filter by residue type, atom name '
        '(wildcards allowed), element, entry, ambiguity code, shift value, and the pH, temperature or '
        'field strength of the shift list. Each record carries the residue key (entry_id, entity_id, '
        'entity_assembly_id, comp_index_id, assigned_chem_shift_list_id) and, by default, the pH, '
        'temperature and field strengths of its shift list. Records come as columns and rows, and are paged; '
        'the summary counts '
        'everything that matched, including which atom names matched. For statistics over many '
        'records, use aggregate_shifts instead of paging through them.'),
    input_schema={
        'type': 'object',
        'properties': dict(FILTER_PROPERTIES, **{
            'include_conditions': {'type': 'boolean', 'default': True,
                                   'description': 'Add the pH, temperature and field strengths of each '
                                                  'record\'s shift list.'},
            'limit': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 200,
                      'description': 'Maximum records to return.'},
            'offset': {'type': 'integer', 'minimum': 0, 'default': 0,
                       'description': 'Records to skip, for paging.'},
        }),
        'additionalProperties': False,
    })
def get_shift_records(arguments: dict) -> dict:
    _require_some_filter(arguments, ('entry_ids', 'residue_types', 'atom_names'))

    params = {'limit': arguments['limit'], 'offset': arguments['offset']}
    where = shift_filters(arguments, params)
    field_filter = needs_field_filter(arguments)
    with_fields = arguments['include_conditions'] or field_filter
    ph_filter = 'ph_range' in arguments
    with_ph = arguments['include_conditions'] or ph_filter

    ctes, filter_joins, output_joins, columns = [], [], [], ''
    if with_fields:
        ctes.append('f AS (%s)' % fields_cte(arguments, params))
    if with_ph:
        ctes.append('p AS (%s)' % ph_cte(arguments, params))
    if field_filter:
        where += field_filters(arguments, params)
        filter_joins.append('JOIN f ON ' + FIELDS_ON)
    elif arguments['include_conditions']:
        output_joins.append('LEFT JOIN f ON ' + FIELDS_ON)
    if ph_filter:
        filter_joins.append('JOIN p ON ' + PH_ON)
    elif arguments['include_conditions']:
        output_joins.append('LEFT JOIN p ON ' + PH_ON)
    if arguments['include_conditions']:
        columns = (', {ph} AS ph, p.ph_deposited, p.ph_scale, {temperature} AS temperature_k, '
                   '{flag} AS temperature_flag, f.field_strengths_mhz, f.field_strength_source'
                   ).format(ph=PH, temperature=TEMPERATURE, flag=TEMPERATURE_FLAG)
    cte = 'WITH %s\n' % ',\n'.join(ctes) if ctes else ''
    filter_join, output_join = ' '.join(filter_joins), ' '.join(output_joins)

    # The counts only join the field strengths when they filter on them
    counted = 'FROM web.chem_shifts AS cs %s WHERE %s' % (filter_join, ' AND '.join(where))
    entry, shift_list = column('Entry_ID'), column('Assigned_chem_shift_list_ID')
    quality_filter = needs_quality_filter(arguments)
    with read_only_cursor() as cur:
        check_available(cur, arguments)
        if field_filter or ph_filter or quality_filter:
            prefer_hash_joins(cur)
        cur.execute(cte + 'SELECT count(*) AS records, count(DISTINCT {e}) AS entries, '
                          'count(DISTINCT ({e}, {l})) AS shift_lists {counted}'
                    .format(e=entry, l=shift_list, counted=counted), params)
        summary = cur.fetchone()
        cur.execute(cte + 'SELECT {comp} AS comp_id, {atom} AS atom_id, count(*) AS records {counted} '
                          'GROUP BY 1, 2 ORDER BY 3 DESC LIMIT 200'
                    .format(comp=column('Comp_ID'), atom=column('Atom_ID'), counted=counted), params)
        matched = cur.fetchall()

        cur.execute(cte + """
SELECT {entry} AS entry_id, {entity} AS entity_id, {assembly} AS entity_assembly_id,
       {comp_index} AS comp_index_id, {comp} AS comp_id, {atom} AS atom_id, {atom_type} AS atom_type,
       {value} AS value, {error} AS value_error, {ambiguity} AS ambiguity_code,
       {shift_list} AS assigned_chem_shift_list_id{columns}
FROM web.chem_shifts AS cs {filter_join} {output_join}
WHERE {where}
ORDER BY length({entry}), {entry}, {shift_list}, {assembly}, {comp_index}, {atom}
LIMIT %(limit)s OFFSET %(offset)s""".format(
            entry=entry, entity=column('Entity_ID'), assembly=column('Entity_assembly_ID'),
            comp_index=column('Comp_index_ID'), comp=column('Comp_ID'), atom=column('Atom_ID'),
            atom_type=column('Atom_type'), value=column('Val'), error=column('Val_err'),
            ambiguity=column('Ambiguity_code'), shift_list=shift_list, columns=columns, filter_join=filter_join,
            output_join=output_join, where=' AND '.join(where)), params)
        records = cur.fetchall()
        # As columns and rows, which takes a quarter of the space of an object per record
        names = [described.name for described in cur.description]

        returned_through = arguments['offset'] + len(records)
        result = {
            'summary': {
                'matching_records': summary['records'],
                'entries': summary['entries'],
                'shift_lists': summary['shift_lists'],
                'matched_atom_names': [dict(row) for row in matched],
            },
            'columns': names,
            'rows': [[record[name] for name in names] for record in records],
            'returned': len(records),
            'offset': arguments['offset'],
            'truncated': returned_through < summary['records'],
            'next_offset': returned_through if returned_through < summary['records'] else None,
        }
        if quality_filter:
            result['filters_applied'] = quality_report(cur, arguments, params, selected_lists_sql(arguments, params))
        result['provenance'] = provenance(
            cur, 'get_shift_records', arguments,
            list(dict.fromkeys(SHIFT_TABLES + (FIELD_TABLES if with_fields else []) + (PH_TABLES if with_ph else [])
                               + quality_tables(arguments))),
            counting_unit='one record per chemical shift row (identical duplicate rows are merged)',
            notes=describe_filters(arguments) + [VIEW_NOTE, TEMPERATURE_NOTE]
            + ([PH_NOTE] if arguments['include_conditions'] or 'ph_range' in arguments else [])
            + quality_notes(arguments))
    return result


# --------------------------------------------------------------------------------------------------------------
# aggregate_shifts
# --------------------------------------------------------------------------------------------------------------

# group_by options: SQL over the per-atom (or per-residue) rows k, and the field strengths fg.
# {ph_bin} (and the temperature bins) are filled in as literals: the same expression appears in SELECT and
#  GROUP BY, and PostgreSQL only matches them up when they are textually identical.
GROUPS = {
    'residue_type': [('k.comp_id', 'residue_type')],
    'atom_name': [('k.atom_id', 'atom_name')],
    'entry': [('k.entry_id', 'entry_id')],
    'shift_list': [('k.entry_id', 'entry_id'), ('k.list_id', 'assigned_chem_shift_list_id')],
    'ambiguity_code': [('k.ambiguity_code', 'ambiguity_code')],
    # Filled in by temperature_bin_columns
    'temperature': [],
    'ph': [('round(k.ph / {ph_bin}) * {ph_bin}', 'ph')],
    'field_strength': [('(SELECT array_agg(DISTINCT round(field / 10) * 10 ORDER BY round(field / 10) * 10) '
                        'FROM unnest(fg.field_strengths_mhz) AS field)', 'field_strengths_mhz')],
}


# What distribution mode gives of the sorted values: the fraction, and its name in the result
PERCENTILES = ((0.05, 'p05'), (0.25, 'p25'), (0.5, 'median'), (0.75, 'p75'), (0.95, 'p95'))


def _atoms_cte(arguments: dict, params: dict, atom_names: list, with_ph: bool) -> str:
    """ One row per atom per shift list, with duplicate records merged and conflicts marked. With
    with_ph, the pH of the shift list (p, ph_cte, which the caller adds) comes along; else it is null. """

    where = shift_filters(arguments, params, atom_names=atom_names)
    joins = []
    if needs_field_filter(arguments):
        where += field_filters(arguments, params)
        joins.append('JOIN f ON ' + FIELDS_ON)
    if 'ph_range' in arguments:
        joins.append('JOIN p ON ' + PH_ON)
    elif with_ph:
        joins.append('LEFT JOIN p ON ' + PH_ON)
    join = ' '.join(joins)
    return """
SELECT {entry} AS entry_id, {entity} AS entity_id, {assembly} AS entity_assembly_id,
       {comp_index} AS comp_index_id, {comp} AS comp_id, {atom} AS atom_id, {shift_list} AS list_id,
       min({value}) AS value, count(DISTINCT {value}) AS distinct_values, min({ambiguity}) AS ambiguity_code,
       min({ph}) AS ph, min({temperature}) AS temperature_k
FROM web.chem_shifts AS cs {join}
WHERE {where}
GROUP BY 1, 2, 3, 4, 5, 6, 7""".format(
        entry=column('Entry_ID'), entity=column('Entity_ID'), assembly=column('Entity_assembly_ID'),
        comp_index=column('Comp_index_ID'), comp=column('Comp_ID'), atom=column('Atom_ID'),
        shift_list=column('Assigned_chem_shift_list_ID'), value=column('Val'), ambiguity=column('Ambiguity_code'),
        ph=PH if with_ph else 'NULL::numeric', temperature=TEMPERATURE, join=join, where=' AND '.join(where))


def _round(expression: str, digits: int = 4) -> str:
    return 'round((%s)::numeric, %d)' % (expression, digits)


@tool(
    name='aggregate_shifts',
    title='Chemical shift statistics',
    description=(
        'Computes chemical shift statistics on BMRB\'s servers, so the archive does not have to be '
        'downloaded. Two modes:\n'
        '1. Distribution (atom_names): count, mean, standard deviation, min, max, median and percentiles (5, 25, '
        '75, 95) of the shifts, '
        'grouped by any of residue_type, atom_name, entry, shift_list, ambiguity_code, temperature, ph and '
        'field_strength.\n'
        '2. Pair comparison (pairs): for each residue, compares the shifts of two atoms in the same shift '
        'list, such as [["HD1", "HD2"], ["HE1", "HE2"]] for the two sides of a PHE or TYR ring. Reports how '
        'many residues have both atoms assigned, how many have identical or distinct values, and the '
        'distribution of the differences.\n'
        'Each atom counts once per shift list: duplicate records with the same value are merged, and atoms '
        'with conflicting values are left out and counted. Temperatures are grouped in bins of '
        'temperature_bin_k (default 5 K) starting at temperature_bin_origin_k (default 0 °C), so 10 K bins '
        'are 0-10 °C, 10-20 °C and so on; pH (the H2O equivalent) in bins of ph_bin, and field strengths to the nearest 10 MHz; '
        'a shift list recorded at several fields is grouped under the set of fields. Every deposited value counts '
        'unless filtered: for reference values use entry_set "filtered", and for 13C and 15N exclude_misreferenced. '
        'Groups come as columns and rows.'),
    input_schema={
        'type': 'object',
        'properties': dict(FILTER_PROPERTIES, **{
            'pairs': {'type': 'array', 'minItems': 1, 'maxItems': 10,
                      'items': {'type': 'array', 'minItems': 2, 'maxItems': 2,
                                'items': {'type': 'string', 'pattern': r'^[A-Za-z0-9\'"]{1,8}$'}},
                      'description': 'Atom pairs to compare within each residue, such as [["HD1", "HD2"]]. '
                                     'Exact names only. Use instead of atom_names.'},
            'group_by': {'type': 'array', 'items': {'type': 'string', 'enum': list(GROUPS)}, 'maxItems': 4,
                         'default': ['residue_type', 'atom_name'],
                         'description': 'What to group the statistics by. In pair mode, groups are always '
                                        'also split by pair, and atom_name is not available.'},
            'identical_tolerance_ppm': {'type': 'number', 'minimum': 0, 'maximum': 1, 'default': 0.0,
                                        'description': 'Pair mode: differences up to this size count as '
                                                       'identical.'},
            **TEMPERATURE_BIN_PROPERTIES,
            'ph_bin': {'type': 'number', 'minimum': 0.01, 'maximum': 14, 'default': 0.5},
            'max_groups': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 200,
                           'description': 'Groups with the most data are returned first.'},
        }),
        'additionalProperties': False,
    })
def aggregate_shifts(arguments: dict) -> dict:
    pair_mode = 'pairs' in arguments
    if pair_mode == ('atom_names' in arguments):
        raise RequestException('Give either atom_names (distribution mode) or pairs (pair comparison mode).')
    group_by = list(dict.fromkeys(arguments['group_by']))
    if pair_mode and group_by == ['residue_type', 'atom_name']:
        # The default grouping (it can't be told from one asked for): pairs take the place of atom names
        group_by = ['residue_type']
    if pair_mode and 'atom_name' in group_by:
        raise RequestException('atom_name can\'t be a group in pair mode; groups are split by pair already.')
    if pair_mode and 'ambiguity_code' in group_by:
        raise RequestException('ambiguity_code can\'t be a group in pair mode; by_ambiguity_code in each group '
                               'gives the residues by the codes of the two atoms.')
    # Grouped by ambiguity code, each group has one code and there is nothing left to break down
    by_code = 'ambiguity_code' in group_by

    params = {'tolerance': arguments['identical_tolerance_ppm']}
    bins = {'ph_bin': repr(float(arguments['ph_bin']))}
    if pair_mode:
        pairs = [[a.upper(), b.upper()] for a, b in arguments['pairs']]
        params['pair_a'] = [a for a, _ in pairs]
        params['pair_b'] = [b for _, b in pairs]
        atom_names = sorted({name for pair in pairs for name in pair})
    else:
        atom_names = arguments['atom_names']

    field_filter = needs_field_filter(arguments)
    field_group = 'field_strength' in group_by
    with_ph = 'ph' in group_by or 'ph_range' in arguments
    ctes = []
    if field_filter or field_group:
        ctes.append('f AS (%s)' % fields_cte(arguments, params))
    if with_ph:
        ctes.append('p AS (%s)' % ph_cte(arguments, params))
    ctes.append('atoms AS MATERIALIZED (%s)' % _atoms_cte(arguments, params, atom_names, with_ph))
    field_join = ('LEFT JOIN f AS fg ON fg.entry_id = k.entry_id AND fg.list_id = k.list_id::text'
                  if field_group else '')

    group_columns = []
    for group in group_by:
        group_columns += (temperature_bin_columns('k.temperature_k', arguments) if group == 'temperature'
                          else [(sql.format(**bins), alias) for sql, alias in GROUPS[group]])
    if pair_mode:
        group_columns = [("k.atom_a || '/' || k.atom_b", 'pair')] + group_columns
    select_keys = ', '.join('%s AS %s' % (sql, alias) for sql, alias in group_columns)
    key_aliases = [alias for _, alias in group_columns]
    group_list = ', '.join(sql for sql, _ in group_columns)

    def grouping_sets(breakdown: str) -> str:
        """ Each group's totals, plus the same groups split by `breakdown`. """
        if not group_list:
            return 'GROUPING SETS ((), (%s))' % breakdown
        return 'GROUPING SETS ((%s), (%s, %s))' % (group_list, group_list, breakdown)

    if pair_mode:
        ctes.append("""residues AS (
    SELECT k.entry_id, k.entity_assembly_id, k.comp_index_id, k.comp_id, k.list_id, p.atom_a, p.atom_b,
           max(k.value) FILTER (WHERE k.atom_id = p.atom_a AND k.distinct_values = 1) AS value_a,
           max(k.value) FILTER (WHERE k.atom_id = p.atom_b AND k.distinct_values = 1) AS value_b,
           max(k.ambiguity_code) FILTER (WHERE k.atom_id = p.atom_a) AS ambiguity_a,
           max(k.ambiguity_code) FILTER (WHERE k.atom_id = p.atom_b) AS ambiguity_b,
           bool_or(k.distinct_values > 1) AS conflicting,
           min(k.ph) AS ph, min(k.temperature_k) AS temperature_k
    FROM atoms AS k
    JOIN unnest(%(pair_a)s::text[], %(pair_b)s::text[]) AS p(atom_a, atom_b) ON k.atom_id IN (p.atom_a, p.atom_b)
    GROUP BY 1, 2, 3, 4, 5, 6, 7
)""")
        both = 'k.value_a IS NOT NULL AND k.value_b IS NOT NULL'
        delta = 'CASE WHEN %s THEN k.value_a - k.value_b END' % both
        combo = ("CASE WHEN {both} THEN coalesce(k.ambiguity_a::text, 'none') || '/' || "
                 "coalesce(k.ambiguity_b::text, 'none') END").format(both=both)
        query = """
SELECT {keys}, {combo} AS ambiguity_codes, GROUPING({combo}) AS is_total,
       count(*) FILTER (WHERE {both}) AS residues_with_both,
       count(*) FILTER (WHERE k.value_a IS NOT NULL AND k.value_b IS NULL AND NOT k.conflicting) AS residues_with_only_first,
       count(*) FILTER (WHERE k.value_b IS NOT NULL AND k.value_a IS NULL AND NOT k.conflicting) AS residues_with_only_second,
       count(*) FILTER (WHERE k.conflicting) AS residues_excluded_for_conflicts,
       count(*) FILTER (WHERE {both} AND abs({delta}) <= %(tolerance)s) AS identical,
       count(*) FILTER (WHERE {both} AND abs({delta}) > %(tolerance)s) AS different,
       count(DISTINCT k.entry_id) FILTER (WHERE {both}) AS entries,
       {mean_abs} AS mean_abs_difference, {median_abs} AS median_abs_difference,
       {max_abs} AS max_abs_difference, {mean} AS mean_difference, {std} AS stddev_difference
FROM residues AS k {join}
GROUP BY {grouping}""".format(
            keys=select_keys or 'NULL AS no_group', combo=combo, both=both, delta=delta, join=field_join,
            grouping=grouping_sets(combo),
            mean_abs=_round('avg(abs(%s))' % delta),
            median_abs=_round('percentile_cont(0.5) WITHIN GROUP (ORDER BY abs(%s))' % delta),
            max_abs=_round('max(abs(%s))' % delta), mean=_round('avg(%s)' % delta),
            std=_round('stddev_samp(%s)' % delta))
        size_column = 'residues_with_both'
    else:
        query = """
SELECT {keys}, k.ambiguity_code AS ambiguity_codes, {is_total} AS is_total,
       count(*) FILTER (WHERE k.distinct_values = 1) AS atoms,
       count(*) FILTER (WHERE k.distinct_values > 1) AS excluded_conflicting_atoms,
       count(DISTINCT k.entry_id) FILTER (WHERE k.distinct_values = 1) AS entries,
       count(DISTINCT (k.entry_id, k.list_id)) FILTER (WHERE k.distinct_values = 1) AS shift_lists,
       {mean} AS mean, {std} AS stddev, min(k.value) FILTER (WHERE k.distinct_values = 1) AS min,
       max(k.value) FILTER (WHERE k.distinct_values = 1) AS max, {percentiles} AS percentiles
FROM atoms AS k {join}
WHERE k.distinct_values > 0
GROUP BY {grouping}""".format(
            keys=select_keys or 'NULL AS no_group', join=field_join,
            is_total='1' if by_code else 'GROUPING(k.ambiguity_code)',
            grouping=group_list if by_code else grouping_sets('k.ambiguity_code'),
            mean=_round('avg(k.value) FILTER (WHERE k.distinct_values = 1)'),
            std=_round('stddev_samp(k.value) FILTER (WHERE k.distinct_values = 1)'),
            # All in one call, which sorts the values once
            percentiles='percentile_cont(ARRAY[%s]) WITHIN GROUP (ORDER BY k.value) '
                        'FILTER (WHERE k.distinct_values = 1)' % ', '.join(str(p) for p, _ in PERCENTILES))
        size_column = 'atoms'

    quality_filter = needs_quality_filter(arguments)
    with read_only_cursor() as cur:
        check_available(cur, arguments)
        if field_filter or 'ph_range' in arguments or quality_filter:
            prefer_hash_joins(cur)
        cur.execute('WITH ' + ',\n'.join(ctes) + query, params)
        rows = cur.fetchall()

        # Fold the per-ambiguity-code rows into their group
        groups, breakdowns = {}, defaultdict(dict)
        for row in rows:
            key = tuple(_hashable(row[alias]) for alias in key_aliases) if key_aliases else ()
            if row['is_total']:
                groups[key] = row
            elif row[size_column]:
                # In pair mode, residues without both atoms have no code combination, and count 0 here
                code = row['ambiguity_codes']
                breakdowns[key]['none' if code is None else str(code)] = row[size_column]

        results = []
        for key, row in groups.items():
            group = {alias: row[alias] for alias in key_aliases}
            group.update((name, value) for name, value in row.items()
                         if name not in key_aliases and name not in ('ambiguity_codes', 'is_total', 'no_group'))
            if not pair_mode:
                values = group.pop('percentiles') or [None] * len(PERCENTILES)
                group.update((name, None if value is None else round(value, 4))
                             for (_, name), value in zip(PERCENTILES, values))
            group['by_ambiguity_code'] = dict(sorted(breakdowns.get(key, {}).items()))
            if group[size_column] or (pair_mode and (group['residues_with_only_first'] or
                                                     group['residues_with_only_second'])):
                results.append(group)
        results.sort(key=lambda g: -(g[size_column] or 0))
        total_groups = len(results)
        results = results[:arguments['max_groups']]

        counting_unit = ('one residue (entry_id, entity_assembly_id, comp_index_id) per shift list, for each pair'
                         if pair_mode else 'one atom (entry_id, entity_assembly_id, comp_index_id, atom name) '
                                           'per shift list')
        notes = describe_filters(dict(arguments, atom_names=atom_names)) + [VIEW_NOTE]
        if pair_mode:
            notes += [DUPLICATE_POLICY % 'residues_excluded_for_conflicts (the whole residue is left out)',
                      'Differences are first atom minus second atom, in ppm. by_ambiguity_code counts '
                      'residues with both atoms assigned, by the codes of the first/second atom.',
                      'For atoms related by symmetry, such as the two sides of an aromatic ring, identical '
                      'values usually mean a single averaged signal was observed and reported for both atoms, '
                      'not two signals that happen to coincide.']
        else:
            notes += [DUPLICATE_POLICY % 'excluded_conflicting_atoms',
                      'by_ambiguity_code counts atoms by their ambiguity code; "none" means no code was given.',
                      'Values are as deposited, and a few are far outside any real range (typing errors, folded or '
                      'mis-referenced peaks). They set min and max and can distort mean and stddev; the median and '
                      'percentiles barely feel them. entry_set "filtered" or shift_range_ppm leaves them out.']
        if 'temperature' in group_by or 'temperature_range_k' in arguments:
            notes.append(TEMPERATURE_NOTE)
        if 'ph' in group_by or 'ph_range' in arguments:
            notes.append(PH_NOTE)
        if 'temperature' in group_by:
            notes.append(temperature_bin_note(arguments))
        if any(group in ('ph', 'field_strength') for group in group_by):
            notes.append('Grouped conditions are binned: pH to %s, field strength to the nearest 10 MHz. Shift '
                         'lists without the value are grouped under null.' % arguments['ph_bin'])
        columns = list(results[0]) if results else key_aliases
        result = {
            'mode': 'pairs' if pair_mode else 'distribution',
            'columns': columns,
            'rows': [[group[name] for name in columns] for group in results],
            'total_groups': total_groups,
            'truncated': total_groups > len(results),
        }
        if quality_filter:
            result['filters_applied'] = quality_report(cur, arguments, params,
                                                       selected_lists_sql(arguments, params, atom_names))
        result['provenance'] = provenance(
            cur, 'aggregate_shifts', arguments,
            list(dict.fromkeys(SHIFT_TABLES + (FIELD_TABLES if field_filter or field_group else [])
                               + (PH_TABLES if with_ph else []) + quality_tables(arguments))),
            counting_unit=counting_unit, notes=notes + quality_notes(arguments))
    return result


def _hashable(value):
    return tuple(value) if isinstance(value, list) else value
