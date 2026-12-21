#!/usr/bin/env python3
""" Builds a local copy of the BMRB macromolecule database from the public relational CSV files,
for developing and testing the MCP tools.

    mkdir csv && cd csv
    curl -s https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/ \\
        | grep -oE 'href="[^"]+\\.csv"' | cut -d'"' -f2 \\
        | xargs -P 6 -I{} curl -sSf -o {} https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/{}
    eval "$(pg-tmp)"; createdb -E UTF8 -T template0 bmrbeverything
    PGDATABASE=bmrbeverything python bmrbapi/mcp/tests/build_test_database.py csv/

It reproduces what the API sees in production, as far as the CSVs allow:
- every table in the `macromolecules` schema, with every column as text, which is how dbloader
  loads the macromolecule archive (starschema.py, use_types=False);
- the indexes dbloader creates on those tables (loader/indexes.py);
- web.convert_to_numeric, web.temperature_k and the web.chem_shifts materialized view with its indexes,
  from dbloader's
  webapi.sql (the macromolecules half of the view: there are no metabolomics CSVs here);
- a `web` role with SELECT only, like production's.
The CSVs are dumped weekly from the production database, so the data matches the release they
were dumped from. Metabolomics and the other `web` tables are not included, except that
--mappings-from-api fills web.pdb_link and web.uniprot_mappings (which come from the tracking
system and a sequence search, not from entries) from the public API. Needs pg_trgm
(postgresql-contrib) for one of the chem_shifts indexes.
"""

import argparse
import json
import os
import sys
import time
import urllib.request

import psycopg
from psycopg import sql

# Kept in step with dbloader's loader/indexes.py
INDEXES = (
    ('Atom_chem_shift', '("Comp_ID", "Atom_ID")'),
    ('Atom_chem_shift', '(CAST("Val" AS FLOAT), "Atom_type")'),
    ('Chem_shift_experiment', '("Entry_ID", "Sample_ID")'),
    ('Sample_component', '("Entry_ID", "Sample_ID")'),
)

# From dbloader's webapi.sql
CONVERT_TO_NUMERIC = '''
CREATE OR REPLACE FUNCTION web.convert_to_numeric(text)
  RETURNS numeric AS
$func$
BEGIN
    RETURN $1::numeric;
EXCEPTION WHEN OTHERS THEN
   RETURN NULL;  -- NULL for other invalid input
END
$func$  LANGUAGE plpgsql IMMUTABLE;'''


# From dbloader's webapi.sql: web.temperature_k, the macromolecules half of web.chem_shifts, and
#  its indexes. Keep in step with webapi.sql.
CHEM_SHIFTS = r'''
CREATE OR REPLACE FUNCTION web.temperature_k(val text, units text)
  RETURNS numeric
  LANGUAGE sql IMMUTABLE
RETURN CASE
    WHEN replace(val, ',', '.') ~* '^\s*[0-9.]+\s*\u00b0?\s*C\s*$'
        THEN web.convert_to_numeric(regexp_replace(replace(val, ',', '.'),
                                                   '^\s*([0-9]+(\.[0-9]+)?)\s*(\u00b0?\s*[CK])?\s*$', '\1', 'i'))
             + 273.15
    WHEN replace(val, ',', '.') ~* '^\s*[0-9.]+\s*K\s*$'
        THEN web.convert_to_numeric(regexp_replace(replace(val, ',', '.'),
                                                   '^\s*([0-9]+(\.[0-9]+)?)\s*(\u00b0?\s*[CK])?\s*$', '\1', 'i'))
    WHEN units ~* '^\s*\u00b0?\s*C(elsius)?\s*$'
        THEN web.convert_to_numeric(regexp_replace(replace(val, ',', '.'),
                                                   '^\s*([0-9]+(\.[0-9]+)?)\s*(\u00b0?\s*[CK])?\s*$', '\1', 'i'))
             + 273.15
    WHEN units ~* '^\s*K(elvin)?\s*$'
        THEN web.convert_to_numeric(regexp_replace(replace(val, ',', '.'),
                                                   '^\s*([0-9]+(\.[0-9]+)?)\s*(\u00b0?\s*[CK])?\s*$', '\1', 'i'))
END;
CREATE MATERIALIZED VIEW web.chem_shifts AS
-- DISTINCT stands in for the UNION with the metabolomics half, which also merges identical rows
SELECT DISTINCT cs."Entry_ID"                          AS "Atom_chem_shift.Entry_ID",
       "Entity_ID"::integer                   AS "Atom_chem_shift.Entity_ID",
       "Entity_assembly_ID":: integer         AS "Atom_chem_shift.Entity_assembly_ID",
       "Comp_index_ID"::integer               AS "Atom_chem_shift.Comp_index_ID",
       "Comp_ID"                              AS "Atom_chem_shift.Comp_ID",
       "Atom_ID"                              AS "Atom_chem_shift.Atom_ID",
       "Atom_type"                            AS "Atom_chem_shift.Atom_type",
       cs."Val"::numeric                      AS "Atom_chem_shift.Val",
       cs."Val_err"::numeric                  AS "Atom_chem_shift.Val_err",
       "Ambiguity_code"::int                  AS "Atom_chem_shift.Ambiguity_code",
       "Assigned_chem_shift_list_ID"::integer AS "Atom_chem_shift.Assigned_chem_shift_list_ID",
       web.convert_to_numeric(ph."Val")       AS "Sample_conditions.pH",
       web.temperature_k(temp."Val", temp."Val_units") AS "Sample_conditions.Temperature_K",
       'macromolecules'                       AS database
FROM macromolecules."Atom_chem_shift" AS cs
         LEFT JOIN macromolecules."Assigned_chem_shift_list" AS csf
                   ON csf."ID" = cs."Assigned_chem_shift_list_ID" AND csf."Entry_ID" = cs."Entry_ID"
         LEFT JOIN macromolecules."Sample_condition_variable" AS ph
                   ON csf."Sample_condition_list_ID" = ph."Sample_condition_list_ID" AND
                      ph."Entry_ID" = cs."Entry_ID" AND ph."Type" = 'pH'
         LEFT JOIN macromolecules."Sample_condition_variable" AS temp
                   ON csf."Sample_condition_list_ID" = temp."Sample_condition_list_ID" AND
                      temp."Entry_ID" = cs."Entry_ID" AND temp."Type" = 'temperature';
CREATE INDEX ON web.chem_shifts USING gin ("Atom_chem_shift.Atom_ID" gin_trgm_ops);
CREATE INDEX ON web.chem_shifts (database, "Atom_chem_shift.Atom_type", "Atom_chem_shift.Val");
CREATE INDEX ON web.chem_shifts (database, "Atom_chem_shift.Comp_ID", "Atom_chem_shift.Val");
CREATE INDEX ON web.chem_shifts (database, "Atom_chem_shift.Val");
CREATE INDEX ON web.chem_shifts (database, "Sample_conditions.pH");
CREATE INDEX ON web.chem_shifts (database, "Sample_conditions.Temperature_K");
CREATE INDEX ON web.chem_shifts (database, "Atom_chem_shift.Entry_ID");
CREATE INDEX cluster_index ON web.chem_shifts (database, "Atom_chem_shift.Atom_type", "Atom_chem_shift.Atom_ID",
                                               "Atom_chem_shift.Comp_ID", "Atom_chem_shift.Val",
                                               "Sample_conditions.pH", "Sample_conditions.Temperature_K");
'''


# From dbloader's webapi.sql: web.aromatic_ring_pairs (the two sides of each Phe/Tyr ring, per shift
#  list), and its indexes. Needs web.temperature_k (CHEM_SHIFTS) first. Keep in step with webapi.sql.
AROMATIC_RING_PAIRS = r'''
CREATE MATERIALIZED VIEW web.aromatic_ring_pairs AS
WITH ring_residue_shifts AS (
    SELECT cs."Entry_ID", cs."Assigned_chem_shift_list_ID", cs."Entity_assembly_ID", cs."Entity_ID",
           cs."Comp_index_ID", cs."Comp_ID", cs."Atom_ID",
           web.convert_to_numeric(cs."Val")                     AS val,
           web.convert_to_numeric(cs."Val_err")                 AS val_err,
           web.convert_to_numeric(cs."Ambiguity_code")::integer AS ambiguity_code
    FROM macromolecules."Atom_chem_shift" AS cs
    WHERE cs."Comp_ID" IN ('PHE', 'TYR')
),
ring_residues AS (
    SELECT DISTINCT "Entry_ID", "Assigned_chem_shift_list_ID", "Entity_assembly_ID", "Entity_ID",
                    "Comp_index_ID", "Comp_ID"
    FROM ring_residue_shifts
),
ring_atoms AS (
    SELECT "Entry_ID", "Assigned_chem_shift_list_ID", "Entity_assembly_ID", "Comp_index_ID", "Atom_ID",
           min(val) AS val, count(DISTINCT val) AS distinct_values, min(val_err) AS val_err,
           min(ambiguity_code) AS ambiguity_code
    FROM ring_residue_shifts
    WHERE "Atom_ID" IN ('HD1', 'HD2', 'CD1', 'CD2', 'HE1', 'HE2', 'CE1', 'CE2') AND val IS NOT NULL
    GROUP BY "Entry_ID", "Assigned_chem_shift_list_ID", "Entity_assembly_ID", "Comp_index_ID", "Atom_ID"
),
side_pairs (position, nucleus, atom1, atom2) AS (
    VALUES ('delta', 'H', 'HD1', 'HD2'), ('delta', 'C', 'CD1', 'CD2'),
           ('epsilon', 'H', 'HE1', 'HE2'), ('epsilon', 'C', 'CE1', 'CE2')
),
list_conditions AS (
    SELECT acl."Entry_ID", acl."ID",
           max(web.convert_to_numeric(scv."Val")) FILTER (WHERE scv."Type" = 'pH') AS ph,
           max(web.temperature_k(scv."Val", scv."Val_units")) FILTER (WHERE scv."Type" = 'temperature')
               AS temperature_k
    FROM macromolecules."Assigned_chem_shift_list" AS acl
             LEFT JOIN macromolecules."Sample_condition_variable" AS scv
                       ON scv."Entry_ID" = acl."Entry_ID" AND
                          scv."Sample_condition_list_ID" = acl."Sample_condition_list_ID"
    GROUP BY acl."Entry_ID", acl."ID"
),
pairs AS (
    SELECT r."Entry_ID"                                       AS entry_id,
           r."Assigned_chem_shift_list_ID"::integer           AS assigned_chem_shift_list_id,
           r."Entity_assembly_ID"::integer                    AS entity_assembly_id,
           r."Entity_ID"::integer                             AS entity_id,
           r."Comp_index_ID"::integer                         AS comp_index_id,
           r."Comp_ID"                                        AS comp_id,
           p.position, p.nucleus, p.atom1, p.atom2,
           CASE WHEN a1.distinct_values = 1 THEN a1.val END  AS val1,
           CASE WHEN a2.distinct_values = 1 THEN a2.val END  AS val2,
           a1.val_err AS val_err1, a2.val_err AS val_err2,
           a1.ambiguity_code AS ambiguity_code1, a2.ambiguity_code AS ambiguity_code2,
           coalesce((a1.distinct_values = 1)::integer, 0) + coalesce((a2.distinct_values = 1)::integer, 0)
                                                              AS n_reported,
           CASE WHEN a1.distinct_values = 1 AND a2.distinct_values = 1 THEN abs(a1.val - a2.val) END
                                                              AS difference,
           coalesce(a1.distinct_values > 1 OR a2.distinct_values > 1, false) AS conflicting_values,
           c.ph, c.temperature_k
    FROM ring_residues AS r
             CROSS JOIN side_pairs AS p
             LEFT JOIN ring_atoms AS a1
                       ON a1."Entry_ID" = r."Entry_ID" AND
                          a1."Assigned_chem_shift_list_ID" = r."Assigned_chem_shift_list_ID" AND
                          a1."Entity_assembly_ID" IS NOT DISTINCT FROM r."Entity_assembly_ID" AND
                          a1."Comp_index_ID" = r."Comp_index_ID" AND a1."Atom_ID" = p.atom1
             LEFT JOIN ring_atoms AS a2
                       ON a2."Entry_ID" = r."Entry_ID" AND
                          a2."Assigned_chem_shift_list_ID" = r."Assigned_chem_shift_list_ID" AND
                          a2."Entity_assembly_ID" IS NOT DISTINCT FROM r."Entity_assembly_ID" AND
                          a2."Comp_index_ID" = r."Comp_index_ID" AND a2."Atom_ID" = p.atom2
             LEFT JOIN list_conditions AS c
                       ON c."Entry_ID" = r."Entry_ID" AND c."ID" = r."Assigned_chem_shift_list_ID"
)
SELECT pairs.*,
       bool_or(n_reported > 0 OR conflicting_values)
           OVER (PARTITION BY entry_id, assigned_chem_shift_list_id, nucleus)
           AS list_assigns_nucleus
FROM pairs;
CREATE INDEX ON web.aromatic_ring_pairs (comp_id, position, nucleus);
CREATE INDEX ON web.aromatic_ring_pairs (temperature_k);
CREATE INDEX ON web.aromatic_ring_pairs (entry_id);
'''


# The tables as dbloader creates them (webschema.sql, loader/uniprot.py)
MAPPING_TABLES = '''
CREATE TABLE web.pdb_link (bmrb_id text NOT NULL, pdb_id text NOT NULL);
CREATE TABLE web.uniprot_mappings (id serial PRIMARY KEY, bmrb_id text, entity_id int, pdb_chain text, pdb_id text,
                                   link_type text, uniprot_id text, protein_sequence text, details text);
'''
API = 'https://api.bmrb.io/v2'
# /protein/uniprot reports link_type in words; the table stores the codes
LINK_TYPES = {'Sequence mapping': 'blast', 'Author supplied': 'author', 'PDB cross-referencing': 'pdb'}


def _fetch(path: str):
    request = urllib.request.Request(API + path, headers={'Application': 'BMRB-API MCP test database builder'})
    with urllib.request.urlopen(request, timeout=300) as response:
        return json.load(response)


def load_mappings(conn: psycopg.Connection) -> None:
    """ Fills web.pdb_link and web.uniprot_mappings from the public API's copies of them. """

    pdb = _fetch('/mappings/bmrb/pdb?match_type=exact&format=json')
    uniprot = _fetch('/protein/uniprot?format=json')
    with conn.cursor() as cur:
        cur.execute('DROP TABLE IF EXISTS web.pdb_link, web.uniprot_mappings')
        cur.execute(MAPPING_TABLES)
        cur.executemany('INSERT INTO web.pdb_link (bmrb_id, pdb_id) VALUES (%s, %s)',
                        [(row['bmrb_id'], pdb_id) for row in pdb for pdb_id in row['pdb_ids']])
        cur.executemany('INSERT INTO web.uniprot_mappings (bmrb_id, entity_id, link_type, uniprot_id) '
                        'VALUES (%s, %s, %s, %s)',
                        [(row['Entry_ID'], row['Entity_ID'], LINK_TYPES.get(row['Link_Type'], row['Link_Type']),
                          row['Accession_code']) for row in uniprot])
    conn.commit()
    print('Loaded web.pdb_link and web.uniprot_mappings from %s: %d and %d rows' %
          (API, sum(len(row['pdb_ids']) for row in pdb), len(uniprot)), flush=True)


def load_table(conn: psycopg.Connection, path: str) -> int:
    table = os.path.basename(path)[:-len('.csv')]
    with open(path, 'r', encoding='utf-8', newline='') as csv_file:
        header = csv_file.readline().rstrip('\r\n').split(',')
        csv_file.seek(0)
        columns = sql.SQL(', ').join(sql.SQL('{} text').format(sql.Identifier(column)) for column in header)
        with conn.cursor() as cur:
            cur.execute(sql.SQL('CREATE TABLE macromolecules.{} ({})').format(sql.Identifier(table), columns))
            with cur.copy(sql.SQL('COPY macromolecules.{} FROM STDIN WITH (FORMAT csv, HEADER true)')
                          .format(sql.Identifier(table))) as copy:
                while data := csv_file.read(1 << 20):
                    copy.write(data)
            return cur.rowcount


def main():
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('csv_dir', help='directory holding the relational table CSV files')
    parser.add_argument('--mappings-from-api', action='store_true',
                        help='also fill web.pdb_link and web.uniprot_mappings from api.bmrb.io')
    parser.add_argument('--mappings-only', action='store_true',
                        help='only (re)load the mapping tables, into an existing database')
    parser.add_argument('--web-password', default=None,
                        help='password to give the web role (default: none; pg-tmp uses trust auth)')
    args = parser.parse_args()

    if args.mappings_only:
        with psycopg.connect() as conn:
            load_mappings(conn)
            conn.execute('GRANT SELECT ON ALL TABLES IN SCHEMA web TO web')
        return

    paths = sorted(os.path.join(args.csv_dir, name) for name in os.listdir(args.csv_dir) if name.endswith('.csv'))
    if not paths:
        sys.exit('No CSV files in %s' % args.csv_dir)

    # Connection details come from the PG* environment variables
    with psycopg.connect(autocommit=False) as conn:
        if conn.info.encoding.lower() not in ('utf8', 'utf-8'):
            sys.exit('The database must be UTF8 (createdb -E UTF8 -T template0 ...); it is %s' %
                     conn.info.encoding)

        with conn.cursor() as cur:
            cur.execute('DROP SCHEMA IF EXISTS macromolecules CASCADE')
            cur.execute('CREATE SCHEMA macromolecules')
            cur.execute('CREATE SCHEMA IF NOT EXISTS web')
            cur.execute(CONVERT_TO_NUMERIC)

        started = time.time()
        for position, path in enumerate(paths, 1):
            rows = load_table(conn, path)
            print('[%3d/%d] %-45s %10d rows' % (position, len(paths), os.path.basename(path), rows), flush=True)
        conn.commit()
        print('Loaded %d tables in %.0fs' % (len(paths), time.time() - started), flush=True)

        for table, expression in INDEXES:
            try:
                with conn.cursor() as cur:
                    cur.execute('CREATE INDEX ON macromolecules.%s %s' % (sql.Identifier(table).as_string(conn),
                                                                          expression))
                conn.commit()
                print('Index on %s %s' % (table, expression), flush=True)
            except psycopg.Error as error:
                # dbloader carries on too: an expression index can fail on data the loader accepted
                conn.rollback()
                print('Index NOT created on %s %s: %s' % (table, expression, str(error).strip()), flush=True)

        with conn.cursor() as cur:
            cur.execute('CREATE EXTENSION IF NOT EXISTS pg_trgm SCHEMA public')
            cur.execute('DROP MATERIALIZED VIEW IF EXISTS web.chem_shifts')
            cur.execute(CHEM_SHIFTS)
            cur.execute('DROP MATERIALIZED VIEW IF EXISTS web.aromatic_ring_pairs')
            cur.execute(AROMATIC_RING_PAIRS)
        conn.commit()
        print('Built web.chem_shifts and web.aromatic_ring_pairs in %.0fs' % (time.time() - started), flush=True)
        if args.mappings_from_api:
            load_mappings(conn)

        with conn.cursor() as cur:
            cur.execute("SELECT 1 FROM pg_roles WHERE rolname = 'web'")
            if not cur.fetchone():
                cur.execute('CREATE ROLE web LOGIN')
            if args.web_password:
                cur.execute(sql.SQL('ALTER ROLE web PASSWORD {}').format(sql.Literal(args.web_password)))
            for schema in ('macromolecules', 'web'):
                cur.execute(sql.SQL('GRANT USAGE ON SCHEMA {} TO web').format(sql.Identifier(schema)))
                cur.execute(sql.SQL('GRANT SELECT ON ALL TABLES IN SCHEMA {} TO web').format(sql.Identifier(schema)))
        conn.commit()

    # VACUUM can't run in a transaction. Parallel workers need more shared memory (/dev/shm) than
    #  containers usually have.
    with psycopg.connect(autocommit=True) as conn:
        conn.execute('SET max_parallel_maintenance_workers = 0')
        conn.execute('VACUUM ANALYZE')
    print('Done in %.0fs' % (time.time() - started))


if __name__ == '__main__':
    main()
