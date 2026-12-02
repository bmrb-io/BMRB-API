-- Verifies that the role the API connects as can only read.
--
-- Run it as the API's role, against the database the API uses, e.g.:
--
--   psql -h localhost -U web -d bmrbeverything -f check_web_role.sql
--
-- It changes nothing (the whole script runs in a READ ONLY transaction that is
-- rolled back), so it is safe on the primary and on the streaming replica.
--
-- A read-only role shows: every attribute in section 1 false, no rows in
-- sections 3-6, and false for can_create_schemas in section 7. Section 2 lists
-- role memberships; only the pg_read_* / pg_monitor / pg_stat_* predefined
-- roles are harmless there. The /v2/mcp/status page runs the same checks live.

\pset pager off
\set ON_ERROR_STOP on
BEGIN READ ONLY;
SET LOCAL statement_timeout = '30s';

\echo '== 1. Role attributes (all should be f)'
SELECT current_user AS role, rolsuper, rolcreaterole, rolcreatedb, rolreplication, rolbypassrls
FROM pg_roles WHERE rolname = current_user;

\echo '== 2. Roles this role is a member of (directly or indirectly)'
SELECT r.rolname AS member_of
FROM pg_roles r
WHERE r.rolname <> current_user AND pg_has_role(current_user, r.oid, 'MEMBER')
ORDER BY 1;

\echo '== 3. Tables/views it can write (should be empty)'
SELECT n.nspname AS schema, c.relname AS relation, p.priv AS privilege
FROM pg_class c
         JOIN pg_namespace n ON n.oid = c.relnamespace
         CROSS JOIN (VALUES ('INSERT'), ('UPDATE'), ('DELETE'), ('TRUNCATE'), ('REFERENCES'), ('TRIGGER')) AS p(priv)
WHERE c.relkind IN ('r', 'p', 'v', 'm', 'f')
  AND n.nspname <> 'information_schema' AND n.nspname NOT LIKE 'pg\_%'
  AND has_table_privilege(c.oid, p.priv)
UNION ALL
SELECT n.nspname, c.relname, 'USAGE/UPDATE (sequence)'
FROM pg_class c
         JOIN pg_namespace n ON n.oid = c.relnamespace
WHERE c.relkind = 'S'
  AND n.nspname <> 'information_schema' AND n.nspname NOT LIKE 'pg\_%'
  AND (has_sequence_privilege(c.oid, 'USAGE') OR has_sequence_privilege(c.oid, 'UPDATE'))
ORDER BY 1, 2, 3;

\echo '== 4. Schemas it can create objects in (should be empty)'
SELECT nspname AS schema
FROM pg_namespace
WHERE has_schema_privilege(oid, 'CREATE')
  AND nspname <> 'information_schema' AND nspname NOT LIKE 'pg\_%'
ORDER BY 1;

\echo '== 5. Objects it owns (should be empty; an owner can ALTER/DROP regardless of grants)'
SELECT 'relation' AS kind, n.nspname AS schema, c.relname AS name
FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
WHERE c.relowner = (SELECT oid FROM pg_roles WHERE rolname = current_user)
  AND n.nspname NOT LIKE 'pg\_%'
UNION ALL
SELECT 'schema', nspname, nspname
FROM pg_namespace WHERE nspowner = (SELECT oid FROM pg_roles WHERE rolname = current_user)
UNION ALL
SELECT 'function', n.nspname, p.proname
FROM pg_proc p JOIN pg_namespace n ON n.oid = p.pronamespace
WHERE p.proowner = (SELECT oid FROM pg_roles WHERE rolname = current_user)
ORDER BY 1, 2, 3;

\echo '== 6. SECURITY DEFINER functions it can call (review any listed: they run with the owner''s rights)'
SELECT n.nspname AS schema, p.proname AS function, pg_get_userbyid(p.proowner) AS runs_as
FROM pg_proc p JOIN pg_namespace n ON n.oid = p.pronamespace
WHERE p.prosecdef AND has_function_privilege(p.oid, 'EXECUTE')
  AND n.nspname NOT IN ('pg_catalog', 'information_schema')
ORDER BY 1, 2;

\echo '== 7. Database-level privileges (can_create_schemas should be f; temp tables are harmless)'
SELECT current_database() AS database,
       has_database_privilege(current_database(), 'CREATE') AS can_create_schemas,
       has_database_privilege(current_database(), 'TEMP')   AS can_create_temp_tables;

\echo '== 8. Server / replication context'
SELECT pg_is_in_recovery()                          AS is_replica,
       now() - pg_last_xact_replay_timestamp()      AS replay_lag,
       current_setting('server_version')            AS server_version,
       current_setting('hot_standby_feedback')      AS hot_standby_feedback,
       current_setting('max_standby_streaming_delay') AS max_standby_streaming_delay,
       (SELECT rolconfig FROM pg_roles WHERE rolname = current_user) AS role_settings,
       current_setting('default_transaction_read_only') AS default_read_only;

ROLLBACK;
