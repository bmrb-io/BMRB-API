""" How BMRB's free-text NMR metadata is turned into numbers the tools can filter and group on.

Everything here is a plain SQL expression, because the API's database role can't create functions.
The rules were checked against every distinct value in the archive (2026-11 release):

Temperature (Sample_condition_variable, Type 'temperature')
  Almost always in K. Values given in °C are converted. A unit in the value ("298K", "37 C") takes
  precedence over Val_units. Values with any other unit, ranges such as "298-303", and blanks are
  NULL. Values recorded as K but below 150 are almost certainly °C entered under the wrong unit;
  they are kept as recorded and flagged,
  not corrected: genuine low temperatures do occur (solid-state work goes down to ~100 K).

Field strength (NMR_spectrometer.Field_strength)
  The 1H frequency in MHz, as free text. Plain numbers from 100 to 1500 are MHz. A number followed
  by "MHz" (or just "M") is used even inside longer text ("18,79T (800MHz)"). Tesla values are converted with the
  1H gyromagnetic ratio when no MHz value is given. 0 means unknown. Text naming several fields
  ("600, 800") is NULL, since it can't be attributed to one experiment.
"""

# 1H gyromagnetic ratio / 2π, in MHz per tesla
PROTON_MHZ_PER_TESLA = 42.577

# Below this, a temperature recorded in K is almost certainly °C under the wrong unit
IMPLAUSIBLE_TEMPERATURE_K = 150


def temperature_k(value: str, units: str) -> str:
    """ SQL for a Sample_condition_variable temperature in K, or NULL.

    The same rule as web.temperature_k in dbloader's webapi.sql, which builds web.chem_shifts with
    it; keep the two in step. It's repeated here because the API's role can't create functions, and
    so that it doesn't depend on which dbloader built the database. ASCII only (° is the degree
    sign), so that it doesn't depend on the client encoding. """

    # A decimal comma is accepted ("293,15"), as is a unit in the value itself ("298K", "37 C"), which
    #  wins over the units tag ("298 K" with units "C" is 298 K)
    value = "replace({v}, ',', '.')".format(v=value)
    number = ("web.convert_to_numeric(regexp_replace({v}, '^\\s*([0-9]+(\\.[0-9]+)?)\\s*(\\u00b0?\\s*[CK])?\\s*$', "
              "'\\1', 'i'))").format(v=value)
    return """CASE
    WHEN {v} ~* '^\\s*[0-9.]+\\s*\\u00b0?\\s*C\\s*$' THEN {n} + 273.15
    WHEN {v} ~* '^\\s*[0-9.]+\\s*K\\s*$' THEN {n}
    WHEN {u} ~* '^\\s*\\u00b0?\\s*C(elsius)?\\s*$' THEN {n} + 273.15
    WHEN {u} ~* '^\\s*K(elvin)?\\s*$' THEN {n}
END""".format(u=units, v=value, n=number)


def field_strength_mhz(value: str) -> str:
    """ SQL for an NMR_spectrometer.Field_strength as the 1H frequency in MHz, or NULL. """

    return """CASE
    WHEN {v} ~ '[0-9]{{3}}[^0-9.]+[0-9]{{3}}' AND {v} !~* 'T(esla)?\\M.*MHz|MHz.*T(esla)?\\M' THEN NULL
    WHEN {v} ~* '[0-9]+([.,][0-9]+)?\\s*M(Hz)?\\M'
        THEN web.convert_to_numeric(replace(substring({v} FROM '(?i)([0-9]+(?:[.,][0-9]+)?)\\s*M(?:Hz)?\\M'),
                                            ',', '.'))
    WHEN {v} ~ '^\\s*[0-9]+(\\.[0-9]+)?\\s*$' AND web.convert_to_numeric({v}) BETWEEN 100 AND 1500
        THEN web.convert_to_numeric({v})
    WHEN {v} ~* '^\\s*[0-9]+([.,][0-9]+)?\\s*T(esla)?\\s*$'
        THEN round(web.convert_to_numeric(replace(substring({v} FROM '[0-9]+(?:[.,][0-9]+)?'), ',', '.'))
                   * {ratio})
    ELSE NULL
END""".format(v=value, ratio=PROTON_MHZ_PER_TESLA)


def shift_list_conditions_sql(entry_filter: str = 'TRUE') -> str:
    """ SQL for one row per assigned chemical shift list: its sample conditions and the field
    strengths of the experiments behind it.

    Columns: entry_id, list_id, sample_condition_list_id, ph, temperature_k, temperature_raw,
    temperature_flag, pressure_raw, ionic_strength_raw, field_strengths_mhz (array, distinct,
    NULLs removed), field_strengths_raw (array), field_strength_source, experiment_count.

    Field strengths come from the experiments linked to the shift list. Many older entries link
    none; for those, every spectrometer listed in the entry is used, and field_strength_source
    says so, since some of those spectrometers may not have been used for the shifts.

    `entry_filter` is a SQL condition on a column named "Entry_ID", applied to every table read, so
    that a query about a few entries doesn't aggregate the whole archive. """

    return _shift_list_sql(entry_filter, with_sample_conditions=True)


def shift_list_fields_sql(entry_filter: str = 'TRUE') -> str:
    """ Like shift_list_conditions_sql, but only the field strength columns: entry_id, list_id,
    field_strengths_mhz, field_strengths_raw, field_strength_source and experiment_count.

    For the shift tools, which get pH and temperature from web.chem_shifts instead. """

    return _shift_list_sql(entry_filter, with_sample_conditions=False)


def _shift_list_sql(entry_filter: str, with_sample_conditions: bool) -> str:
    temperature = temperature_k('scv."Val"', 'scv."Val_units"')
    field = field_strength_mhz('spec."Field_strength"')
    condition_columns, condition_join = '', ''
    if with_sample_conditions:
        condition_columns = """
       acl."Sample_condition_list_ID" AS sample_condition_list_id,
       cond.ph, cond.temperature_k, cond.temperature_raw,
       CASE WHEN cond.temperature_k < {implausible} THEN 'recorded in K but below {implausible} K; probably °C'
            END AS temperature_flag,
       cond.pressure_raw, cond.ionic_strength_raw,"""
        condition_join = """
LEFT JOIN (
    SELECT scv."Entry_ID", scv."Sample_condition_list_ID",
           max(web.convert_to_numeric(scv."Val")) FILTER (WHERE scv."Type" = 'pH') AS ph,
           max({temperature}) FILTER (WHERE scv."Type" = 'temperature') AS temperature_k,
           max(concat_ws(' ', scv."Val", scv."Val_units")) FILTER (WHERE scv."Type" = 'temperature')
               AS temperature_raw,
           max(concat_ws(' ', scv."Val", scv."Val_units")) FILTER (WHERE scv."Type" = 'pressure') AS pressure_raw,
           max(concat_ws(' ', scv."Val", scv."Val_units")) FILTER (WHERE scv."Type" = 'ionic strength')
               AS ionic_strength_raw
    FROM macromolecules."Sample_condition_variable" AS scv
    WHERE {filter_scv}
    GROUP BY scv."Entry_ID", scv."Sample_condition_list_ID"
) AS cond ON cond."Entry_ID" = acl."Entry_ID" AND cond."Sample_condition_list_ID" = acl."Sample_condition_list_ID"
"""

    return ("""
SELECT acl."Entry_ID" AS entry_id,
       acl."ID" AS list_id,""" + condition_columns + """
       CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN fields.field_strengths_mhz
            ELSE coalesce(entry_fields.field_strengths_mhz, '{{}}') END AS field_strengths_mhz,
       CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN coalesce(fields.field_strengths_raw, '{{}}')
            ELSE coalesce(entry_fields.field_strengths_raw, '{{}}') END AS field_strengths_raw,
       CASE WHEN fields.field_strengths_mhz IS NOT NULL THEN 'shift list experiments'
            WHEN entry_fields.field_strengths_mhz IS NOT NULL THEN 'all spectrometers in the entry'
            END AS field_strength_source,
       coalesce(fields.experiment_count, 0) AS experiment_count
FROM macromolecules."Assigned_chem_shift_list" AS acl""" + condition_join + """
LEFT JOIN (
    SELECT cse."Entry_ID", cse."Assigned_chem_shift_list_ID",
           array_agg(DISTINCT {field} ORDER BY {field}) FILTER (WHERE {field} IS NOT NULL) AS field_strengths_mhz,
           array_agg(DISTINCT spec."Field_strength") FILTER (WHERE spec."Field_strength" IS NOT NULL)
               AS field_strengths_raw,
           count(DISTINCT cse."Experiment_ID") AS experiment_count
    FROM macromolecules."Chem_shift_experiment" AS cse
    LEFT JOIN macromolecules."Experiment" AS exp
           ON exp."Entry_ID" = cse."Entry_ID" AND exp."ID" = cse."Experiment_ID"
    LEFT JOIN macromolecules."NMR_spectrometer" AS spec
           ON spec."Entry_ID" = exp."Entry_ID" AND spec."ID" = exp."NMR_spectrometer_ID"
    WHERE {filter_cse}
    GROUP BY cse."Entry_ID", cse."Assigned_chem_shift_list_ID"
) AS fields ON fields."Entry_ID" = acl."Entry_ID" AND fields."Assigned_chem_shift_list_ID" = acl."ID"
LEFT JOIN (
    -- For shift lists with no experiments linked to them (common in older entries)
    SELECT spec."Entry_ID",
           array_agg(DISTINCT {field} ORDER BY {field}) FILTER (WHERE {field} IS NOT NULL) AS field_strengths_mhz,
           array_agg(DISTINCT spec."Field_strength") FILTER (WHERE spec."Field_strength" IS NOT NULL)
               AS field_strengths_raw
    FROM macromolecules."NMR_spectrometer" AS spec
    WHERE {filter_spec}
    GROUP BY spec."Entry_ID"
) AS entry_fields ON entry_fields."Entry_ID" = acl."Entry_ID"
WHERE {filter_acl}""").format(
        implausible=IMPLAUSIBLE_TEMPERATURE_K, temperature=temperature, field=field,
        filter_scv=entry_filter.replace('"Entry_ID"', 'scv."Entry_ID"'),
        filter_cse=entry_filter.replace('"Entry_ID"', 'cse."Entry_ID"'),
        filter_spec=entry_filter.replace('"Entry_ID"', 'spec."Entry_ID"'),
        filter_acl=entry_filter.replace('"Entry_ID"', 'acl."Entry_ID"'))
