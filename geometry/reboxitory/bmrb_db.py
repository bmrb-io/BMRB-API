""" Reading BMRB's own database (PostgreSQL), with the BMRB API's configuration file, so the ingest
needs no HTTP endpoint and no key: the BMRB-PDB links and entity sequences (what the API's
/mappings/bmrb/pdb/sequences used to give), and the assigned shifts, their conditions and the
protein sequences (stages/bmrb_shifts.py). TODO.md: F.

Settings.bmrb_api_config is the BMRB API's configuration.json; its "postgres" block says how to
connect (host, port, database, user; a password, if the block has one, else libpq's usual
PGPASSWORD or ~/.pgpass), as the API's utils/connections.py does. Read-only: the session is
read-only, so a statement that writes fails, and every query of one read runs in a single
REPEATABLE READ transaction, so the tables read together come from one snapshot.

The database is laid out as dbloader loads it: the NMR-STAR tables in the "macromolecules" schema,
every column text; web.pdb_link (the tracking system's exact links) and web.convert_to_numeric.
"""

import contextlib
import json
import logging
from pathlib import Path

from reboxitory.bmrb import BmrbLinks, links_from_document
from reboxitory.config import Settings

logger = logging.getLogger(__name__)

# The BMRB API's PDB_LINKS (server/wsgi/bmrbapi/views/sql/db_links.py), which its get_pdb_links tool
#  uses: every source of BMRB <-> PDB links. Keep the two in step.
PDB_LINKS = r"""
SELECT bmrb_id AS entry_id, NULL::text AS entity_id, upper(pdb_id) AS pdb_id, 'exact' AS match_type,
       NULL::text AS chain, NULL::numeric AS sequence_identity, NULL::numeric AS coverage,
       'Deposited together (BMRB tracking system)' AS details
  FROM web.pdb_link
UNION ALL
SELECT "Entry_ID", NULL, upper("Database_accession_code"), 'author', NULL, NULL, NULL, "Relationship"
  FROM macromolecules."Related_entries"
 WHERE "Database_name" = 'PDB'
   AND "Relationship" NOT IN ('BMRB Entry Tracking System', 'BMRB Tracking System')
UNION ALL
SELECT "Entry_ID", "Entity_ID", upper("Accession_code"),
       CASE WHEN "Author_supplied" = 'yes' OR ("Author_supplied" IS NULL AND "Seq_identity" IS NULL)
            THEN 'author' ELSE 'blast' END,
       nullif("Entry_mol_code", ''), web.convert_to_numeric("Seq_identity"),
       web.convert_to_numeric("Seq_query_to_submitted_percent"), "Entry_details"
  FROM macromolecules."Entity_db_link"
 WHERE "Database_code" = 'PDB'
UNION ALL
SELECT "Entry_ID", NULL, upper("Accession_code"), 'author', NULL, NULL, NULL, "Entry_details"
  FROM macromolecules."Assembly_db_link"
 WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
"""

# Every exact (deposited together) and author (named by the depositors) link. BLAST links are left
#  out: that search hasn't been rerun in years.
LINKS = "SELECT * FROM ({links}) AS all_links WHERE match_type IN ('exact', 'author')".format(links=PDB_LINKS)

PROTEIN_POLYMER_TYPES = ('polypeptide(L)', 'polypeptide(D)')

# Each link at the level it is known: entity_id is null for a link of the whole entry
LINK_ROWS_SQL = """
WITH links AS ({links})
SELECT DISTINCT entry_id, entity_id, pdb_id, match_type, chain AS pdb_chain
FROM links
WHERE pdb_id IS NOT NULL
ORDER BY entry_id, pdb_id, match_type, entity_id, pdb_chain""".format(links=LINKS)

# The residues of every protein entity of the linked entries, by Comp_index_ID (what chemical shifts
#  are given for); one residue per position (the first, where several are deposited at one)
LINKED_ENTITIES_SQL = """
WITH links AS ({links})
SELECT entry_id, entity_id, array_agg(comp_id ORDER BY comp_index_id) AS comp_ids,
       array_agg(comp_index_id::int ORDER BY comp_index_id) AS comp_index_ids
FROM (SELECT DISTINCT ON (s."Entry_ID", s."Entity_ID", web.convert_to_numeric(s."Comp_index_ID"))
             s."Entry_ID" AS entry_id, s."Entity_ID" AS entity_id,
             web.convert_to_numeric(s."Comp_index_ID") AS comp_index_id, upper(s."Mon_ID") AS comp_id
        FROM macromolecules."Entity_poly_seq" AS s
        JOIN macromolecules."Entity" AS e ON e."Entry_ID" = s."Entry_ID" AND e."ID" = s."Entity_ID"
       WHERE e."Polymer_type" IN ('polypeptide(L)', 'polypeptide(D)')
         AND web.convert_to_numeric(s."Comp_index_ID") IS NOT NULL
         AND s."Entry_ID" IN (SELECT entry_id FROM links)
       ORDER BY s."Entry_ID", s."Entity_ID", web.convert_to_numeric(s."Comp_index_ID")) AS residues
GROUP BY entry_id, entity_id
ORDER BY entry_id, entity_id""".format(links=LINKS)


def postgres_settings(settings: Settings) -> dict:
    """ The "postgres" block of the BMRB API's configuration file. """

    path = Path(settings.bmrb_api_config)
    try:
        configuration = json.loads(path.read_text())
    except OSError as error:
        raise RuntimeError('Cannot read the BMRB API configuration %s (BMRB_API_CONFIG): %s' % (path, error.strerror))
    except ValueError as error:
        raise RuntimeError('The BMRB API configuration %s is not JSON: %s' % (path, error))
    block = configuration.get('postgres') if isinstance(configuration, dict) else None
    if not isinstance(block, dict) or not block.get('host') or not block.get('database'):
        raise RuntimeError('The BMRB API configuration %s has no "postgres" block with a host and database.' % path)
    return block


def describe_source(settings: Settings) -> str:
    """ Where the data comes from, for release.json and the logs (no credentials). """

    block = postgres_settings(settings)
    return 'postgres://%s:%s/%s' % (block['host'], block.get('port', 5432), block['database'])


def connect(settings: Settings):
    """ A read-only connection to BMRB's database (psycopg 3), in a REPEATABLE READ transaction
    that lasts until the connection is closed. """

    import psycopg

    block = postgres_settings(settings)
    parameters = {'host': block['host'], 'port': block.get('port', 5432), 'dbname': block['database'],
                  'user': block.get('user'), 'application_name': 'reboxitory',
                  # Read-only from the first statement; the transaction setting below is only a second lock
                  'options': '-c default_transaction_read_only=on'}
    if block.get('password'):
        parameters['password'] = block['password']
    connection = psycopg.connect(**{k: v for k, v in parameters.items() if v is not None})
    connection.read_only = True
    connection.isolation_level = psycopg.IsolationLevel.REPEATABLE_READ
    return connection


def read_links_document(settings: Settings, connection=None) -> dict:
    """ The links and entity sequences as the JSON document bmrb.links_from_document reads (and as
    the API's /mappings/bmrb/pdb/sequences gave it). """

    with contextlib.ExitStack() as stack:
        if connection is None:
            connection = stack.enter_context(connect(settings))
        with connection.cursor() as cur:
            cur.execute(LINK_ROWS_SQL)
            names = [d.name for d in cur.description]
            links = [dict(zip(names, row)) for row in cur.fetchall()]
            cur.execute(LINKED_ENTITIES_SQL)
            names = [d.name for d in cur.description]
            entities = [dict(zip(names, row)) for row in cur.fetchall()]
    return {'links': links, 'entities': entities}


def read_links(settings: Settings) -> BmrbLinks:
    """ The BMRB-PDB links (exact and author) and the sequences of the linked BMRB protein entities,
    as parse_bmrb_links would make them from the API's JSON. """

    return links_from_document(read_links_document(settings), describe_source(settings))
