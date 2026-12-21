""" Aromatic ring flips: how many Phe and Tyr rings show two sides (slow exchange), with the criteria
as parameters.

Reads web.aromatic_ring_pairs (built by dbloader's webapi.sql): one row per Phe/Tyr ring, per
assigned shift list, per side pair (delta: HD1/HD2 and CD1/CD2; epsilon: HE1/HE2 and CE1/CE2),
with both values as deposited, their ambiguity codes, how many of the two were reported, and the
shift list's pH (as deposited) and temperature. The view decides nothing; every criterion is applied
here. pH is taken from shift_list_ph_sql instead, as the H2O equivalent, as in the other tools.
"""

import psycopg

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.quality import (QUALITY_PROPERTIES, check_available, needs_quality_filter, quality_conditions,
                                 quality_notes, quality_report, quality_tables)
from bmrbapi.mcp.semantics import shift_list_ph_sql
from bmrbapi.mcp.tools.common import (ENTRY_IDS, PH_NOTE, PH_TABLES, TEMPERATURE_BIN_PROPERTIES, check_range,
                                       range_schema, temperature_bin_columns, temperature_bin_note)

TABLES = ['Atom_chem_shift', 'Assigned_chem_shift_list', 'Sample_condition_variable']
CATEGORIES = ('slow', 'fast', 'one_value_only', 'not_reported', 'conflicting', 'not_measured')

# Group keys: SQL over the per-ring rows (aliased r), and the names they are returned under
GROUPS = {
    'residue_type': [('r.comp_id', 'residue_type')],
    'temperature_split': [("CASE WHEN r.temperature_k IS NULL THEN 'unknown' "
                           "WHEN r.temperature_k < %(temperature_split_k)s THEN 'below' ELSE 'at_or_above' END",
                           'temperature_split')],
    # Filled in by temperature_bin_columns
    'temperature': [],
    'ph': [('round(r.ph / %(ph_bin)s) * %(ph_bin)s', 'ph')],
    'entry': [('r.entry_id', 'entry_id')],
}

DESCRIPTION = (
    'Counts Phe and Tyr rings whose two sides have different chemical shifts, which means ring flips are slow '
    'on the NMR time scale ("slow exchange"), and those with one averaged signal (fast flips), with the '
    'definition of "different" as parameters. Each ring is counted once per assigned chemical shift list, '
    'so a protein measured at two temperatures counts twice.\n'
    'A side pair is delta (HD1/HD2, CD1/CD2) or epsilon (HE1/HE2, CE1/CE2). A pair is "split" when both '
    'atoms have values more than min_difference_h_ppm (1H, default 0.02) or min_difference_c_ppm (13C, '
    'default 0.2) apart, and "equal" otherwise. The defaults sit just above the precision deposited shifts '
    'usually carry (about 0.01-0.02 ppm for 1H and 0.1-0.2 ppm for 13C), so that one averaged signal '
    'entered twice with rounding differences is not taken for two signals; slow-exchange splittings are '
    'typically 0.1 ppm or more.\n'
    'Each ring falls in exactly one category: slow, fast, one_value_only (only one atom of each pair '
    'deposited: usually one averaged signal entered once, but it can\'t be told apart from a missing '
    'assignment), not_reported (no values for the ring\'s chosen pairs although the shift list assigns that '
    'nucleus for other Phe/Tyr rings: broadened out in intermediate exchange, or simply not assigned), '
    'conflicting (an atom deposited twice with different values; left out), and not_measured (the shift '
    'list assigns no Phe/Tyr ring sides of the chosen nuclei). fraction_slow is slow / (slow + fast). With '
    'require "any" (default) a ring is slow when any chosen pair is split; with "all", when every chosen '
    'pair that has both values is split. "mixed" counts rings with both a split and an equal pair. Group by '
    'temperature for bins of temperature_bin_k (default 5 K) from temperature_bin_origin_k (default 0 °C), so '
    '10 K bins are 0-10 °C, 10-20 °C and so on; or by temperature_split for below/at-or-above a threshold '
    '(temperature_split_k, default 288.15 K = 15 °C).')


@tool(
    name='aromatic_ring_flip_stats',
    title='Aromatic ring flips (slow exchange) across BMRB',
    description=DESCRIPTION,
    input_schema={
        'type': 'object',
        'properties': {
            'residues': {'type': 'array', 'minItems': 1, 'uniqueItems': True, 'default': ['PHE', 'TYR'],
                         'items': {'type': 'string', 'enum': ['PHE', 'TYR']}},
            'positions': {'type': 'array', 'minItems': 1, 'uniqueItems': True, 'default': ['delta', 'epsilon'],
                          'items': {'type': 'string', 'enum': ['delta', 'epsilon']},
                          'description': 'Side pairs to look at: delta (HD1/HD2, CD1/CD2), epsilon (HE1/HE2, '
                                         'CE1/CE2).'},
            'nuclei': {'type': 'array', 'minItems': 1, 'uniqueItems': True, 'default': ['H', 'C'],
                       'items': {'type': 'string', 'enum': ['H', 'C']},
                       'description': 'Look at the 1H pairs, the 13C pairs, or both.'},
            'require': {'type': 'string', 'enum': ['any', 'all'], 'default': 'any',
                        'description': 'Slow when any chosen pair is split, or only when every chosen pair that '
                                       'has both values is split.'},
            'min_difference_h_ppm': {'type': 'number', 'minimum': 0, 'maximum': 5, 'default': 0.02,
                                     'description': 'A 1H pair is split when its two values differ by more '
                                                    'than this.'},
            'min_difference_c_ppm': {'type': 'number', 'minimum': 0, 'maximum': 20, 'default': 0.2,
                                     'description': 'A 13C pair is split when its two values differ by more '
                                                    'than this.'},
            'ambiguity_codes': {'type': 'array', 'minItems': 1, 'uniqueItems': True,
                                'items': {'type': 'integer', 'enum': [0, 1, 2, 3, 4, 5, 6, 9]},
                                'description': 'Use only values with these ambiguity codes (default: all); others '
                                               'count as not deposited.'},
            'include_missing_ambiguity_code': {'type': 'boolean', 'default': True,
                                               'description': 'With ambiguity_codes: also use values deposited '
                                                              'without a code.'},
            'single_value': {'type': 'string', 'enum': ['separate', 'fast'], 'default': 'separate',
                             'description': 'Rings with only one value per pair: keep them in one_value_only '
                                            '(default), or count them as fast (one averaged signal).'},
            'entry_ids': ENTRY_IDS,
            'temperature_range_k': range_schema('Only shift lists measured in this temperature range, in K.'),
            'ph_range': range_schema('Only shift lists measured in this pH range (the H2O equivalent, with pH* and '
                                     'pD values converted).'),
            **QUALITY_PROPERTIES,
            'group_by': {'type': 'array', 'uniqueItems': True, 'maxItems': 3, 'default': ['residue_type'],
                         'items': {'type': 'string', 'enum': list(GROUPS)}},
            'temperature_split_k': {'type': 'number', 'minimum': 0, 'maximum': 1000, 'default': 288.15,
                                    'description': 'For group_by temperature_split: below this, or at or above '
                                                   'it (K; 288.15 K is 15 °C).'},
            **TEMPERATURE_BIN_PROPERTIES,
            'ph_bin': {'type': 'number', 'minimum': 0.01, 'maximum': 14, 'default': 0.5},
            'max_groups': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 200},
            'include_rings': {'type': 'boolean', 'default': False,
                              'description': 'Also list the rings themselves, with their values.'},
            'ring_categories': {'type': 'array', 'minItems': 1, 'uniqueItems': True, 'default': ['slow'],
                                'items': {'type': 'string', 'enum': list(CATEGORIES)},
                                'description': 'With include_rings: which categories to list.'},
            'rings_limit': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 100},
        },
        'additionalProperties': False,
    })
def aromatic_ring_flip_stats(arguments: dict) -> dict:
    params = {
        'residues': arguments['residues'], 'positions': arguments['positions'], 'nuclei': arguments['nuclei'],
        'min_h': arguments['min_difference_h_ppm'], 'min_c': arguments['min_difference_c_ppm'],
        'single_fast': arguments['single_value'] == 'fast',
        'temperature_split_k': arguments['temperature_split_k'],
        'ph_bin': float(arguments['ph_bin']),
    }
    where = ['p.comp_id = ANY(%(residues)s)', 'p.position = ANY(%(positions)s)', 'p.nucleus = ANY(%(nuclei)s)']
    if 'entry_ids' in arguments:
        params['entry_ids'] = arguments['entry_ids']
        where.append('p.entry_id = ANY(%(entry_ids)s)')
    # The pH: the shift list's H2O equivalent (lp), not the view's deposited value (p.ph)
    with_ph = 'ph' in arguments['group_by'] or 'ph_range' in arguments or arguments['include_rings']
    ph_join = ''
    ph_columns = 'NULL::numeric AS list_ph, NULL::numeric AS list_ph_deposited, NULL::text AS list_ph_scale'
    if with_ph:
        ph_join = ('LEFT JOIN (%s) AS lp ON lp.entry_id = p.entry_id AND lp.list_id = p.assigned_chem_shift_list_id::text'
                   % shift_list_ph_sql('"Entry_ID" = ANY(%(entry_ids)s)' if 'entry_ids' in arguments else 'TRUE'))
        ph_columns = 'lp.ph AS list_ph, lp.ph_deposited AS list_ph_deposited, lp.ph_scale AS list_ph_scale'
    for name, sql_column in (('temperature_range_k', 'p.temperature_k'), ('ph_range', 'lp.ph')):
        if name in arguments:
            check_range(arguments, name)
            params[name + '_min'], params[name + '_max'] = arguments[name]
            where.append('%s BETWEEN %%(%s_min)s AND %%(%s_max)s' % (sql_column, name, name))

    selected_lists = """SELECT DISTINCT p.entry_id::text AS entry_id, p.assigned_chem_shift_list_id::text AS list_id,
       p.entity_assembly_id::text AS assembly_id, p.comp_id FROM web.aromatic_ring_pairs AS p %s WHERE %s""" % (
        ph_join, ' AND '.join(where))
    where += quality_conditions(arguments, params, 'p.entry_id', 'p.assigned_chem_shift_list_id', 'p.entity_assembly_id',
                                'p.comp_id')

    def accepted(code: str) -> str:
        if 'ambiguity_codes' not in arguments:
            return 'TRUE'
        return '(%s = ANY(%%(codes)s) OR (%s IS NULL AND %%(missing_code)s))' % (code, code)
    if 'ambiguity_codes' in arguments:
        params['codes'] = arguments['ambiguity_codes']
        params['missing_code'] = arguments['include_missing_ambiguity_code']

    slow = 'r.n_split > 0' if arguments['require'] == 'any' else 'r.n_equal = 0'
    ctes = """
WITH chosen AS (
    SELECT p.*, CASE WHEN {accept1} THEN p.val1 END AS v1, CASE WHEN {accept2} THEN p.val2 END AS v2, {ph_columns}
    FROM web.aromatic_ring_pairs AS p {ph_join}
    WHERE {where}
),
classified AS (
    SELECT c.*,
           CASE WHEN c.conflicting_values THEN 'conflicting'
                WHEN c.v1 IS NOT NULL AND c.v2 IS NOT NULL THEN
                     CASE WHEN abs(c.v1 - c.v2) > CASE WHEN c.nucleus = 'H' THEN %(min_h)s ELSE %(min_c)s END
                          THEN 'split' ELSE 'equal' END
                WHEN c.v1 IS NOT NULL OR c.v2 IS NOT NULL THEN 'one_value'
                WHEN c.list_assigns_nucleus THEN 'none'
                ELSE 'not_measured' END AS pair_state
    FROM chosen AS c
),
rings AS (
    SELECT entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id, comp_index_id, comp_id,
           min(list_ph) AS ph, min(list_ph_deposited) AS ph_deposited, min(list_ph_scale) AS ph_scale,
           min(temperature_k) AS temperature_k,
           count(*) FILTER (WHERE pair_state = 'split') AS n_split,
           count(*) FILTER (WHERE pair_state = 'equal') AS n_equal,
           count(*) FILTER (WHERE pair_state = 'one_value') AS n_one_value,
           count(*) FILTER (WHERE pair_state = 'none') AS n_none,
           count(*) FILTER (WHERE pair_state = 'conflicting') AS n_conflicting,
           jsonb_agg(jsonb_build_object('position', position, 'nucleus', nucleus, 'atom1', atom1, 'atom2', atom2,
                                        'val1', v1, 'val2', v2, 'ambiguity_code1', ambiguity_code1,
                                        'ambiguity_code2', ambiguity_code2, 'state', pair_state)
                     ORDER BY position, nucleus DESC) AS pairs
    FROM classified
    GROUP BY entry_id, assigned_chem_shift_list_id, entity_assembly_id, entity_id, comp_index_id, comp_id
),
categorized AS (
    SELECT r.*,
           CASE WHEN r.n_conflicting > 0 THEN 'conflicting'
                WHEN r.n_split + r.n_equal > 0 THEN CASE WHEN {slow} THEN 'slow' ELSE 'fast' END
                WHEN r.n_one_value > 0 THEN CASE WHEN %(single_fast)s THEN 'fast' ELSE 'one_value_only' END
                WHEN r.n_none > 0 THEN 'not_reported'
                ELSE 'not_measured' END AS category,
           r.n_conflicting = 0 AND r.n_split > 0 AND r.n_equal > 0 AS mixed,
           r.n_conflicting = 0 AND r.n_split + r.n_equal = 0 AND r.n_one_value > 0 AS single_value
    FROM rings AS r
)""".format(accept1=accepted('p.ambiguity_code1'), accept2=accepted('p.ambiguity_code2'),
            where=' AND '.join(where), slow=slow, ph_columns=ph_columns,
            ph_join=ph_join.replace('{', '{{').replace('}', '}}'))

    keys = [key for g in arguments['group_by']
            for key in (temperature_bin_columns('r.temperature_k', arguments) if g == 'temperature' else GROUPS[g])]
    with read_only_cursor() as cur:
        check_available(cur, arguments)
        try:
            cur.execute(ctes + _aggregate_sql(keys), params)
        except psycopg.errors.UndefinedTable:
            # Not the caller's fault, but the message is what they need to see
            raise RequestException('The aromatic ring table (web.aromatic_ring_pairs) is not in this database '
                                   'yet; it is built by the next database reload.')
        rows = [_with_fractions(row) for row in cur.fetchall()]
        if keys:
            groups = sorted(rows, key=lambda g: -g['rings'])
            total_groups = len(groups)
            groups = groups[:arguments['max_groups']]
            cur.execute(ctes + _aggregate_sql([]), params)
            totals = _with_fractions(cur.fetchone())
        else:
            # Without groups, the one row is the totals
            groups, total_groups, totals = [], 0, rows[0]

        result = {'totals': totals, 'groups': groups, 'total_groups': total_groups,
                  'truncated': total_groups > len(groups)}

        if arguments['include_rings']:
            params['ring_categories'] = arguments['ring_categories']
            params['rings_limit'] = arguments['rings_limit']
            cur.execute(ctes + """
SELECT r.entry_id, r.assigned_chem_shift_list_id, r.entity_assembly_id, r.entity_id, r.comp_index_id, r.comp_id,
       r.temperature_k, r.ph, r.ph_deposited, r.ph_scale, r.category, r.pairs
FROM categorized AS r
WHERE r.category = ANY(%(ring_categories)s)
ORDER BY length(r.entry_id), r.entry_id, r.assigned_chem_shift_list_id, r.entity_assembly_id, r.comp_index_id
LIMIT %(rings_limit)s""", params)
            result['rings'] = cur.fetchall()
            result['rings_truncated'] = len(result['rings']) == arguments['rings_limit'] and \
                sum(totals[c] for c in arguments['ring_categories']) > arguments['rings_limit']

        if needs_quality_filter(arguments):
            result['filters_applied'] = quality_report(cur, arguments, params, selected_lists)
        result['provenance'] = provenance(
            cur, 'aromatic_ring_flip_stats', arguments,
            list(dict.fromkeys(TABLES + (PH_TABLES if with_ph else []) + quality_tables(arguments))),
            counting_unit='one Phe/Tyr ring (entry_id, entity_assembly_id, comp_index_id) per assigned chemical '
                          'shift list',
            notes=_notes(arguments) + quality_notes(arguments))
    return result


def _aggregate_sql(keys: list) -> str:
    """ Counts per category over the rings (the categorized CTE), grouped by `keys`. """

    select_keys = ''.join('%s AS %s, ' % (sql, alias) for sql, alias in keys)
    counts = ', '.join("count(*) FILTER (WHERE r.category = '%s') AS %s" % (c, c) for c in CATEGORIES)
    # Grouped by position: the keys may hold parameters, which GROUP BY couldn't match to the SELECT
    group = 'GROUP BY ' + ', '.join(str(i) for i in range(1, len(keys) + 1)) if keys else ''
    return """
SELECT {keys}count(*) AS rings, {counts},
       count(*) FILTER (WHERE r.mixed) AS mixed,
       count(*) FILTER (WHERE r.single_value AND r.category = 'fast') AS fast_from_single_value,
       count(DISTINCT r.entry_id) AS entries,
       count(DISTINCT (r.entry_id, r.entity_assembly_id, r.comp_index_id)) AS distinct_residues
FROM categorized AS r
{group}""".format(keys=select_keys, counts=counts, group=group)


def _with_fractions(row: dict) -> dict:
    row = dict(row)
    decided = row['slow'] + row['fast']
    row['fraction_slow'] = round(row['slow'] / decided, 4) if decided else None
    return row


def _notes(arguments: dict) -> list[str]:
    nuclei = {'H': '1H more than %s ppm' % arguments['min_difference_h_ppm'],
              'C': '13C more than %s ppm' % arguments['min_difference_c_ppm']}
    notes = [
        'Read through web.aromatic_ring_pairs, the BMRB API\'s table of the two sides of each Phe/Tyr ring per '
        'shift list, with the shift list\'s temperature (temperatures given in °C are converted to K).',
        'A pair is split when its two values differ by %s; slow = %s chosen pair (%s; %s) is split.' % (
            ' or '.join(nuclei[n] for n in arguments['nuclei']),
            'any' if arguments['require'] == 'any' else 'every two-valued',
            ', '.join(arguments['positions']), ', '.join(arguments['nuclei'])),
        'Unresolved ring sides are deposited either as both atoms with the same value or as one atom alone, '
        'whatever the ambiguity code; one_value_only rings are the second kind %s.' % (
            '(counted as fast here; see fast_from_single_value)' if arguments['single_value'] == 'fast'
            else '(not counted as fast or slow)'),
        'Duplicate records of the same atom in a shift list count once when their values agree; a ring with '
        'an atom deposited with different values is counted as conflicting and left out of slow/fast.',
        'fraction_slow = slow / (slow + fast).',
    ]
    if 'ambiguity_codes' in arguments:
        notes.append('Only values with ambiguity code %s%s were used.' % (
            ', '.join(str(c) for c in arguments['ambiguity_codes']),
            ' or none' if arguments['include_missing_ambiguity_code'] else ''))
    if 'ph' in arguments['group_by'] or 'ph_range' in arguments or arguments['include_rings']:
        notes.append(PH_NOTE)
    if 'temperature' in arguments['group_by']:
        notes.append(temperature_bin_note(arguments))
    if 'temperature_split' in arguments['group_by']:
        notes.append('temperature_split: below %s K, or at or above it; shift lists without a temperature are '
                     '"unknown".' % arguments['temperature_split_k'])
    return notes
