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

pH (Sample_condition_variable, Type 'pH', 'pH*' or 'pD'; user, 2026-12-21: converted everywhere)
  Every tool gives the H2O-equivalent pH, with the deposited value, its type and units, and the
  scale it was read as beside it (shift_list_ph_sql). A pH* (a pH-meter reading in D2O: labelled
  pH* in its type or unit, or labelled pH in a list whose samples are all at least
  D2O_ONLY_PERCENT % D2O) is converted by Krężel & Bal (2004), pH = 0.929 pH* + 0.42; a pD is first
  taken back to its pH*, pD - 0.40 (Glasoe & Long 1960). The structure geometry database
  (geometry/reboxitory/stages/bmrb_shifts.py, bmrb_shift_lists) applies the same rule with the same
  constants; a test checks that they agree.
"""

# 1H gyromagnetic ratio / 2π, in MHz per tesla
PROTON_MHZ_PER_TESLA = 42.577

# Below this, a temperature recorded in K is almost certainly °C under the wrong unit
IMPLAUSIBLE_TEMPERATURE_K = 150

# The conversions to the H2O-equivalent pH, each to_scale = slope * from_scale + intercept. The same as
#  geometry's bmrb_shifts.PH_CONVERSIONS (test_ph.py checks): a pH-meter reading in D2O (pH*) by Krężel
#  & Bal; a pD back to its pH* by Glasoe & Long, then by Krężel & Bal
PH_CONVERSIONS = [
    {'conversion': 'krezel_bal_2004', 'from_scale': 'pH*', 'to_scale': 'pH (H2O equivalent)', 'slope': 0.929,
     'intercept': 0.42,
     'citation': 'Krężel A, Bal W (2004) A formula for correlating pKa values determined in D2O and H2O. J Inorg '
                 'Biochem 98:161-166. doi:10.1016/j.jinorgbio.2003.10.001'},
    {'conversion': 'glasoe_long_1960', 'from_scale': 'pD', 'to_scale': 'pH*', 'slope': 1.0, 'intercept': -0.40,
     'citation': 'Glasoe PK, Long FA (1960) Use of glass electrodes to measure acidities in deuterium oxide. J Phys '
                 'Chem 64:188-190. doi:10.1021/j100830a521'},
]
KREZEL_BAL = PH_CONVERSIONS[0]
GLASOE_LONG = PH_CONVERSIONS[1]
# A sample this much D2O or more counts as D2O (a "pH" measured in it is a pH* reading)
D2O_ONLY_PERCENT = 90
# The percent D2O in Sample.Solvent_system: "N% D2O" (\u0025 is "%", which psycopg would take for a
#  placeholder); a text naming it more than once doesn't count
_D2O_PERCENT = r'([0-9]+(?:\.[0-9]+)?)\s*\u0025\s*[Dd]2[Oo]'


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

    Columns: entry_id, list_id, sample_condition_list_id, the pH columns of shift_list_ph_sql (ph,
    the H2O equivalent, and the deposited value beside it), temperature_k, temperature_raw,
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

    For the shift tools, which get the temperature from web.chem_shifts, and pH from
    shift_list_ph_sql. """

    return _shift_list_sql(entry_filter, with_sample_conditions=False)


# The columns shift_list_ph_sql gives, after entry_id and list_id
PH_COLUMNS = ('ph', 'ph_deposited', 'ph_deposited_type', 'ph_deposited_units', 'ph_scale', 'ph_scale_assumed',
              'ph_conversion')


def shift_list_ph_sql(entry_filter: str = 'TRUE') -> str:
    """ SQL for one row per assigned chemical shift list: its pH as the H2O equivalent, and what it
    was made from.

    Columns: entry_id, list_id (text, as Assigned_chem_shift_list.ID), then PH_COLUMNS:
      ph: the H2O-equivalent pH; null when no number was deposited.
      ph_deposited: the number as deposited (the Sample_condition_variable of type pH, pH* or pD;
        pH first if there are several, then pH*, then the lowest value).
      ph_deposited_type, ph_deposited_units: its Type and Val_units as deposited.
      ph_scale: what the deposited number is taken to be: "pD" if its type or unit says pD; "pH*"
        if either says pH*, or if it says pH and every sample behind the list is at least
        D2O_ONLY_PERCENT % D2O; else "pH".
      ph_scale_assumed: ph_scale is "pH*" only because the samples are D2O.
      ph_conversion: "as deposited", "krezel_bal_2004" (a pH*) or "glasoe_long_1960+krezel_bal_2004"
        (a pD).
    The samples behind a list are those of the experiments linked to it, or every sample of the
    entry when none are linked; a solvent text without a percent D2O ("D2O" alone counts as 100 %)
    counts as not D2O.

    The same rule as geometry's bmrb_shift_lists (stages/bmrb_shifts.py): keep the two in step.
    `entry_filter` as for shift_list_conditions_sql. """

    d2o = """bool_and(coalesce(pct.percent >= {d2o_only}, false))"""
    percent = """CROSS JOIN LATERAL (
        SELECT CASE WHEN (SELECT count(*) FROM regexp_matches(s.solvent, '{pattern}', 'g')) = 1
                        THEN substring(s.solvent FROM '{pattern}')::numeric
                    WHEN s.solvent ~ '^\\s*[Dd]2[Oo]\\s*$' THEN 100 END AS percent) AS pct"""
    return """
SELECT entry_id, list_id,
       CASE ph_scale WHEN 'pH' THEN ph_deposited WHEN 'pH*' THEN {slope} * ph_deposited + {intercept}
                     WHEN 'pD' THEN {slope} * ({pd_slope} * ph_deposited + {pd_intercept}) + {intercept} END AS ph,
       ph_deposited, ph_deposited_type, ph_deposited_units, ph_scale,
       ph_deposited IS NOT NULL AND ph_label = 'pH' AND coalesce(d2o_only, false) AS ph_scale_assumed,
       CASE ph_scale WHEN 'pH' THEN 'as deposited' WHEN 'pH*' THEN '{conversion}'
                     WHEN 'pD' THEN '{pd_conversion}+{conversion}' END AS ph_conversion
FROM (
    SELECT *, CASE WHEN ph_deposited IS NULL THEN NULL WHEN ph_label = 'pH' AND d2o_only THEN 'pH*'
                   ELSE ph_label END AS ph_scale
    FROM (
        SELECT acl."Entry_ID" AS entry_id, acl."ID" AS list_id,
               web.convert_to_numeric(cond.val) AS ph_deposited,
               nullif(trim(cond.type), '') AS ph_deposited_type, nullif(trim(cond.units), '') AS ph_deposited_units,
               CASE WHEN lower(trim(cond.type)) = 'pd' OR lower(trim(cond.units)) = 'pd' THEN 'pD'
                    WHEN lower(trim(cond.type)) = 'ph*' OR lower(trim(cond.units)) = 'ph*' THEN 'pH*'
                    WHEN nullif(trim(cond.type), '') IS NOT NULL THEN 'pH' END AS ph_label,
               coalesce(list_d2o.d2o_only, entry_d2o.d2o_only) AS d2o_only
        FROM macromolecules."Assigned_chem_shift_list" AS acl
        LEFT JOIN (
            SELECT scv."Entry_ID", scv."Sample_condition_list_ID",
                   (array_agg(scv."Val" ORDER BY {order}) FILTER (WHERE {is_ph}))[1] AS val,
                   (array_agg(scv."Type" ORDER BY {order}) FILTER (WHERE {is_ph}))[1] AS type,
                   (array_agg(scv."Val_units" ORDER BY {order}) FILTER (WHERE {is_ph}))[1] AS units
            FROM macromolecules."Sample_condition_variable" AS scv
            WHERE {filter_scv} AND {is_ph}
            GROUP BY scv."Entry_ID", scv."Sample_condition_list_ID"
        ) AS cond ON cond."Entry_ID" = acl."Entry_ID" AND cond."Sample_condition_list_ID" = acl."Sample_condition_list_ID"
        LEFT JOIN (
            SELECT s."Entry_ID", s.list_id, {d2o} AS d2o_only
            FROM (SELECT DISTINCT cse."Entry_ID", cse."Assigned_chem_shift_list_ID" AS list_id,
                                  smp."Solvent_system" AS solvent
                  FROM macromolecules."Chem_shift_experiment" AS cse
                  JOIN macromolecules."Sample" AS smp
                    ON smp."Entry_ID" = cse."Entry_ID" AND smp."ID" = cse."Sample_ID"
                  WHERE {filter_cse} AND smp."Solvent_system" IS NOT NULL) AS s
            {percent}
            GROUP BY s."Entry_ID", s.list_id
        ) AS list_d2o ON list_d2o."Entry_ID" = acl."Entry_ID" AND list_d2o.list_id = acl."ID"
        LEFT JOIN (
            -- For shift lists with no experiments (or none with a sample) linked to them
            SELECT s."Entry_ID", {d2o} AS d2o_only
            FROM (SELECT DISTINCT smp."Entry_ID", smp."Solvent_system" AS solvent
                  FROM macromolecules."Sample" AS smp
                  WHERE {filter_smp} AND smp."Solvent_system" IS NOT NULL) AS s
            {percent}
            GROUP BY s."Entry_ID"
        ) AS entry_d2o ON entry_d2o."Entry_ID" = acl."Entry_ID"
        WHERE {filter_acl}
    ) AS labelled
) AS scaled""".format(
        d2o=d2o.format(d2o_only=D2O_ONLY_PERCENT), percent=percent.format(pattern=_D2O_PERCENT),
        is_ph="""lower(trim(scv."Type")) IN ('ph', 'ph*', 'pd')""",
        order='CASE lower(trim(scv."Type")) WHEN \'ph\' THEN 1 WHEN \'ph*\' THEN 2 ELSE 3 END, scv."Val"',
        slope=KREZEL_BAL['slope'], intercept=KREZEL_BAL['intercept'], conversion=KREZEL_BAL['conversion'],
        pd_slope=GLASOE_LONG['slope'], pd_intercept=GLASOE_LONG['intercept'], pd_conversion=GLASOE_LONG['conversion'],
        filter_scv=entry_filter.replace('"Entry_ID"', 'scv."Entry_ID"'),
        filter_cse=entry_filter.replace('"Entry_ID"', 'cse."Entry_ID"'),
        filter_smp=entry_filter.replace('"Entry_ID"', 'smp."Entry_ID"'),
        filter_acl=entry_filter.replace('"Entry_ID"', 'acl."Entry_ID"'))


def _shift_list_sql(entry_filter: str, with_sample_conditions: bool) -> str:
    temperature = temperature_k('scv."Val"', 'scv."Val_units"')
    field = field_strength_mhz('spec."Field_strength"')
    condition_columns, condition_join = '', ''
    if with_sample_conditions:
        condition_columns = """
       acl."Sample_condition_list_ID" AS sample_condition_list_id,
       ph.ph, ph.ph_deposited, ph.ph_deposited_type, ph.ph_deposited_units, ph.ph_scale, ph.ph_scale_assumed,
       ph.ph_conversion, cond.temperature_k, cond.temperature_raw,
       CASE WHEN cond.temperature_k < {implausible} THEN 'recorded in K but below {implausible} K; probably °C'
            END AS temperature_flag,
       cond.pressure_raw, cond.ionic_strength_raw,"""
        condition_join = """
LEFT JOIN (
    SELECT scv."Entry_ID", scv."Sample_condition_list_ID",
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
LEFT JOIN (""" + shift_list_ph_sql(entry_filter).replace('{', '{{').replace('}', '}}') + """
) AS ph ON ph.entry_id = acl."Entry_ID" AND ph.list_id = acl."ID"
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
