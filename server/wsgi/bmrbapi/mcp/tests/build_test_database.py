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
- web.convert_to_numeric, from dbloader's webapi.sql;
- a `web` role with SELECT only, like production's.
The CSVs are dumped weekly from the production database, so the data matches the release they
were dumped from. Metabolomics and the other `web` tables are not included.
"""

import argparse
import os
import sys
import time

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
    parser.add_argument('--web-password', default=None,
                        help='password to give the web role (default: none; pg-tmp uses trust auth)')
    args = parser.parse_args()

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
            cur.execute("SELECT 1 FROM pg_roles WHERE rolname = 'web'")
            if not cur.fetchone():
                cur.execute('CREATE ROLE web LOGIN')
            if args.web_password:
                cur.execute(sql.SQL('ALTER ROLE web PASSWORD {}').format(sql.Literal(args.web_password)))
            for schema in ('macromolecules', 'web'):
                cur.execute(sql.SQL('GRANT USAGE ON SCHEMA {} TO web').format(sql.Identifier(schema)))
                cur.execute(sql.SQL('GRANT SELECT ON ALL TABLES IN SCHEMA {} TO web').format(sql.Identifier(schema)))
        conn.commit()

    # VACUUM can't run in a transaction
    with psycopg.connect(autocommit=True) as conn:
        conn.execute('VACUUM ANALYZE')
    print('Done in %.0fs' % (time.time() - started))


if __name__ == '__main__':
    main()
