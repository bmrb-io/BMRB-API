pdb_bmrb_map_text = """
SELECT UPPER(pdb_id) || ' ' || string_agg(bmrb_id, ',' ORDER BY bmrb_id) AS string
FROM (SELECT pdb_id, bmrb_id, 'exact' AS link_type, null AS comment
      FROM web.pdb_link
      UNION
      SELECT UPPER("Database_accession_code"), "Entry_ID", 'author', "Relationship"
      FROM macromolecules."Related_entries"
      WHERE "Database_name" = 'PDB' AND "Relationship" != 'BMRB Entry Tracking System' AND "Relationship" != 'BMRB Tracking System'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Assembly_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'blast', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" != 'yes') AS sub
WHERE link_type like %s AND pdb_id IS NOT NULL
GROUP BY UPPER(pdb_id)
ORDER BY UPPER(pdb_id);
"""

pdb_bmrb_map_json = """
SELECT UPPER(pdb_id) as pdb_id, array_agg(bmrb_id ORDER BY bmrb_id::int) AS bmrb_ids
FROM (SELECT pdb_id, bmrb_id, 'exact' AS link_type, null AS comment
      FROM web.pdb_link
      UNION
      SELECT UPPER("Database_accession_code"), "Entry_ID", 'author', "Relationship"
      FROM macromolecules."Related_entries"
      WHERE "Database_name" = 'PDB' AND "Relationship" != 'BMRB Entry Tracking System' AND "Relationship" != 'BMRB 
      Tracking System'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Assembly_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'blast', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" != 'yes') AS sub
WHERE link_type like %s AND pdb_id IS NOT NULL
GROUP BY UPPER(pdb_id)
ORDER BY UPPER(pdb_id);
"""

bmrb_pdb_map_text = """
SELECT bmrb_id || ' ' || string_agg(pdb_id, ',' ORDER BY pdb_id) AS string
FROM (SELECT pdb_id, bmrb_id, 'exact' AS link_type, null AS comment
      FROM web.pdb_link
      UNION
      SELECT UPPER("Database_accession_code"), "Entry_ID", 'author', "Relationship"
      FROM macromolecules."Related_entries"
      WHERE "Database_name" = 'PDB' AND "Relationship" != 'BMRB Entry Tracking System' AND "Relationship" != 'BMRB Tracking System'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Assembly_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'blast', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" != 'yes') AS sub
WHERE link_type like %s AND pdb_id IS NOT NULL
GROUP BY bmrb_id
ORDER BY bmrb_id::int;"""

bmrb_pdb_map_json = """
SELECT bmrb_id, array_agg(pdb_id ORDER BY pdb_id) AS pdb_ids
FROM (SELECT pdb_id, bmrb_id, 'exact' AS link_type, null AS comment
      FROM web.pdb_link
      UNION
      SELECT UPPER("Database_accession_code"), "Entry_ID", 'author', "Relationship"
      FROM macromolecules."Related_entries"
      WHERE "Database_name" = 'PDB' AND "Relationship" != 'BMRB Entry Tracking System' AND "Relationship" != 'BMRB Tracking System'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'author', "Entry_details"
      FROM macromolecules."Assembly_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" = 'yes'
      UNION
      SELECT UPPER("Accession_code"), "Entry_ID", 'blast', "Entry_details"
      FROM macromolecules."Entity_db_link"
      WHERE "Database_code" = 'PDB' AND "Author_supplied" != 'yes') AS sub
WHERE link_type like %s AND pdb_id IS NOT NULL
GROUP BY bmrb_id
ORDER BY bmrb_id::int;"""


bmrb_uniprot_map_json = """
SELECT bmrb_id, array_agg(uniprot_id) AS uniprot_ids
FROM web.uniprot_mappings
WHERE link_type like %s
GROUP BY bmrb_id
ORDER BY bmrb_id
"""

bmrb_uniprot_map_text = """
SELECT bmrb_id || ' ' || string_agg(uniprot_id, ',' ORDER BY uniprot_id) AS string
FROM web.uniprot_mappings
WHERE link_type like %s
GROUP BY bmrb_id
ORDER BY bmrb_id"""

uniprot_bmrb_map_json = """
SELECT uniprot_id, array_agg(bmrb_id) as bmrb_ids
FROM web.uniprot_mappings
WHERE link_type like %s
GROUP BY uniprot_id
ORDER BY uniprot_id
"""

uniprot_bmrb_map_text = """
SELECT uniprot_id || ' ' || string_agg(bmrb_id, ',' ORDER BY bmrb_id) AS string
FROM web.uniprot_mappings
WHERE link_type like %s
GROUP BY uniprot_id
ORDER BY uniprot_id
"""

uniprot_uniprot_map = """
SELECT DISTINCT(uniprot_id) AS string
FROM web.uniprot_mappings
GROUP BY uniprot_id
ORDER BY uniprot_id"""


# Every source of BMRB <-> PDB links, as rows of (entry_id, entity_id, pdb_id, match_type, chain,
#  sequence_identity, coverage, details). The structure geometry ingest has a copy (geometry/reboxitory/bmrb_db.py,
#  PDB_LINKS), from which it reads the exact and author links: keep the two in step. The same sources as /search/get_pdb_ids_from_bmrb_id, except that
#  Entity_db_link rows with an empty Author_supplied, which that endpoint drops, are classified here.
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
