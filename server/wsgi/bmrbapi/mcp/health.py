""" Live checks shown on the /v2/mcp/status page.

The role checks mirror check_web_role.sql, so a misconfigured deployment shows up on the
page instead of having to be found by hand. Results are cached per worker for a minute so
that reloading the page can't put load on the database.
"""

import datetime
import logging
import time

from bmrbapi.utils.connections import PostgresConnection, RedisConnection

logger = logging.getLogger(__name__)

_CACHE_SECONDS = 60
_cache = {'time': 0.0, 'result': None}

# Predefined roles that only grant reading or monitoring
_HARMLESS_ROLES = {'pg_read_all_data', 'pg_read_all_settings', 'pg_read_all_stats', 'pg_stat_scan_tables',
                   'pg_monitor'}
# Predefined roles that grant writing, file access, program execution, or control over other sessions
_DANGEROUS_ROLES = {'pg_write_all_data', 'pg_write_server_files', 'pg_read_server_files',
                    'pg_execute_server_program', 'pg_signal_backend', 'pg_signal_autovacuum_worker',
                    'pg_database_owner', 'pg_create_subscription', 'pg_checkpoint', 'pg_maintain',
                    'pg_use_reserved_connections'}

_ROLE_SQL = '''
SELECT current_user AS role, rolsuper, rolcreaterole, rolcreatedb, rolreplication, rolbypassrls
FROM pg_roles WHERE rolname = current_user'''

_MEMBERSHIP_SQL = '''
SELECT r.rolname FROM pg_roles r
WHERE r.rolname <> current_user AND pg_has_role(current_user, r.oid, 'MEMBER')
ORDER BY 1'''

_WRITABLE_SQL = r'''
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
ORDER BY 1, 2, 3'''

_CREATE_SQL = r'''
SELECT nspname AS schema FROM pg_namespace
WHERE has_schema_privilege(oid, 'CREATE') AND nspname <> 'information_schema' AND nspname NOT LIKE 'pg\_%'
ORDER BY 1'''

_OWNED_SQL = r'''
SELECT 'relation' AS kind, n.nspname AS schema, c.relname AS name
FROM pg_class c JOIN pg_namespace n ON n.oid = c.relnamespace
WHERE c.relowner = (SELECT oid FROM pg_roles WHERE rolname = current_user) AND n.nspname NOT LIKE 'pg\_%'
UNION ALL
SELECT 'schema', nspname, nspname FROM pg_namespace
WHERE nspowner = (SELECT oid FROM pg_roles WHERE rolname = current_user)
UNION ALL
SELECT 'function', n.nspname, p.proname FROM pg_proc p JOIN pg_namespace n ON n.oid = p.pronamespace
WHERE p.proowner = (SELECT oid FROM pg_roles WHERE rolname = current_user)
ORDER BY 1, 2, 3'''

_SECDEF_SQL = '''
SELECT n.nspname AS schema, p.proname AS function, pg_get_userbyid(p.proowner) AS runs_as
FROM pg_proc p JOIN pg_namespace n ON n.oid = p.pronamespace
WHERE p.prosecdef AND has_function_privilege(p.oid, 'EXECUTE')
  AND n.nspname NOT IN ('pg_catalog', 'information_schema')
ORDER BY 1, 2'''

_SERVER_SQL = '''
SELECT pg_is_in_recovery() AS is_replica,
       EXTRACT(EPOCH FROM now() - pg_last_xact_replay_timestamp()) AS replay_lag_seconds,
       pg_last_xact_replay_timestamp() AS last_replay,
       current_setting('server_version') AS server_version,
       has_database_privilege(current_database(), 'CREATE') AS can_create_schemas'''

_STANDBY_SETTINGS_SQL = '''
SELECT current_setting('hot_standby_feedback') AS hot_standby_feedback,
       current_setting('max_standby_streaming_delay') AS max_standby_streaming_delay'''


def _check(name: str, status: str, summary: str, details: list = None) -> dict:
    return {'name': name, 'status': status, 'summary': summary, 'details': details or []}


def _format_age(seconds: float) -> str:
    if seconds < 120:
        return '%d seconds' % seconds
    if seconds < 7200:
        return '%d minutes' % (seconds // 60)
    if seconds < 172800:
        return '%.1f hours' % (seconds / 3600)
    return '%.1f days' % (seconds / 86400)


def _database_checks() -> list:
    """ Checks the database server and the role the API connects as. """

    with PostgresConnection(real_dict_cursor=True) as cur:
        # The pattern every MCP tool call will use: read only, and time limited
        cur.execute('SET TRANSACTION READ ONLY')
        cur.execute("SET LOCAL statement_timeout = '10s'")

        cur.execute(_SERVER_SQL)
        server = cur.fetchone()
        cur.execute(_ROLE_SQL)
        role = cur.fetchone()
        cur.execute(_MEMBERSHIP_SQL)
        memberships = [row['rolname'] for row in cur.fetchall()]
        cur.execute(_WRITABLE_SQL)
        writable = cur.fetchall()
        cur.execute(_CREATE_SQL)
        creatable = [row['schema'] for row in cur.fetchall()]
        cur.execute(_OWNED_SQL)
        owned = cur.fetchall()
        cur.execute(_SECDEF_SQL)
        secdef = cur.fetchall()
        try:
            cur.execute(_STANDBY_SETTINGS_SQL)
            standby_settings = cur.fetchone()
        except Exception as err:
            logger.warning('Could not read the standby settings: %s', err)
            standby_settings = None

    checks = []

    # The server, and how current a replica is
    if server['is_replica']:
        lag = server['replay_lag_seconds']
        details = ['Last transaction replayed: %s' % server['last_replay']]
        if standby_settings:
            details.append('hot_standby_feedback = %s, max_standby_streaming_delay = %s' %
                           (standby_settings['hot_standby_feedback'],
                            standby_settings['max_standby_streaming_delay']))
        if lag is None:
            checks.append(_check('Database', 'warn', 'Streaming replica that has not replayed any transactions '
                                                     'yet (PostgreSQL %s)' % server['server_version'], details))
        else:
            # Lag only grows while the primary is idle too, so it's informational unless very large
            status = 'ok' if lag < 86400 else 'warn'
            checks.append(_check('Database', status, 'Read-only streaming replica, last replay %s ago '
                                                     '(PostgreSQL %s)' % (_format_age(float(lag)),
                                                                          server['server_version']), details))
    else:
        checks.append(_check('Database', 'ok', 'Primary server (PostgreSQL %s)' % server['server_version']))

    # Whether the role can change anything
    problems, warnings = [], []
    bad_attributes = [attribute for attribute in ['rolsuper', 'rolcreaterole', 'rolcreatedb', 'rolreplication',
                                                  'rolbypassrls'] if role[attribute]]
    if bad_attributes:
        problems.append('Role attributes set: %s' % ', '.join(bad_attributes))
    for membership in memberships:
        if membership in _DANGEROUS_ROLES:
            problems.append('Member of %s' % membership)
        elif membership not in _HARMLESS_ROLES:
            warnings.append('Member of %s (check what it grants)' % membership)
    for row in writable:
        problems.append('%s on %s.%s' % (row['privilege'], row['schema'], row['relation']))
    for schema in creatable:
        problems.append('CREATE on schema %s' % schema)
    if server['can_create_schemas']:
        problems.append('CREATE on the database (can make new schemas)')
    for row in owned:
        problems.append('Owns %s %s.%s' % (row['kind'], row['schema'], row['name']))
    for row in secdef:
        warnings.append('Can call SECURITY DEFINER function %s.%s (runs as %s)' %
                        (row['schema'], row['function'], row['runs_as']))

    if problems:
        checks.append(_check('Read-only role', 'fail',
                             'Role "%s" can change the database (%d problems)' % (role['role'], len(problems)),
                             problems + warnings))
    elif warnings:
        checks.append(_check('Read-only role', 'warn',
                             'Role "%s" has no write privileges, but some things need review' % role['role'],
                             warnings))
    else:
        checks.append(_check('Read-only role', 'ok',
                             'Role "%s" has no write, create or ownership privileges' % role['role']))
    return checks


def _snapshot_check() -> dict:
    """ Reports when the entries in Redis were last loaded: the "BMRB snapshot" for provenance. """

    details, ages = [], []
    with RedisConnection() as r:
        for database in ['macromolecules', 'metabolomics']:
            update_time = r.hget('%s:meta' % database, 'update_time')
            if update_time is None:
                details.append('%s: never loaded' % database)
                continue
            update_time = float(update_time)
            ages.append(time.time() - update_time)
            details.append('%s: loaded %s UTC' % (database, datetime.datetime.fromtimestamp(
                update_time, datetime.timezone.utc).strftime('%Y-%m-%d %H:%M')))

    if not ages:
        return _check('Data snapshot', 'fail', 'No entries are loaded in Redis', details)
    oldest = max(ages)
    # The test suite treats a week without a reload as stale, so do the same here
    status = 'ok' if oldest < 604800 and len(ages) == 2 else 'warn'
    return _check('Data snapshot', status, 'Entries last loaded %s ago' % _format_age(oldest), details)


def get_health(use_cache: bool = True) -> dict:
    """ Runs (or returns recently cached) live checks. """

    if use_cache and _cache['result'] and time.time() - _cache['time'] < _CACHE_SECONDS:
        return _cache['result']

    checks = []
    try:
        checks.extend(_database_checks())
    except Exception as err:
        logger.warning('MCP status: database checks failed: %s', err)
        checks.append(_check('Database', 'fail', 'Could not run the database checks: %s' %
                             err.__class__.__name__))
    try:
        checks.append(_snapshot_check())
    except Exception as err:
        logger.warning('MCP status: Redis check failed: %s', err)
        checks.append(_check('Data snapshot', 'fail', 'Could not read Redis: %s' % err.__class__.__name__))

    result = {'checked_at': datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC'),
              'checks': checks}
    _cache.update(time=time.time(), result=result)
    return result
