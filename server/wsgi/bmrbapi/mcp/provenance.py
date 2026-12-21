""" The provenance block every MCP tool result carries, so that an answer can be reproduced. """

import datetime
import logging
from typing import Iterable, Optional

import psycopg
import redis

from bmrbapi.exceptions import ServerException
from bmrbapi.mcp.server import server_version
from bmrbapi.utils.connections import RedisConnection

logger = logging.getLogger(__name__)


def _iso(timestamp: Optional[datetime.datetime]) -> Optional[str]:
    if timestamp is None:
        return None
    return timestamp.astimezone(datetime.timezone.utc).isoformat(timespec='seconds')


def _entries_loaded(database: str) -> Optional[str]:
    """ When the entries were last loaded into Redis, which happens after each weekly release. """

    try:
        with RedisConnection() as r:
            update_time = r.hget('%s:meta' % database, 'update_time')
    except (redis.RedisError, ServerException) as error:
        logger.info('No Redis snapshot time for provenance: %s', error)
        return None
    if update_time is None:
        return None
    return _iso(datetime.datetime.fromtimestamp(float(update_time), datetime.timezone.utc))


def snapshot(cur: Optional[psycopg.Cursor], database: str = 'macromolecules') -> dict:
    """ Identifies the state of the data a tool read. Call it with the tool's own cursor, so it
    describes the same transaction snapshot the results came from; or with None for a tool that only
    read entries from Redis. """

    if cur is None:
        return {'database': database, 'entries_loaded_at': _entries_loaded(database),
                'queried_at': _iso(datetime.datetime.now(datetime.timezone.utc))}
    cur.execute('SELECT pg_is_in_recovery() AS replica, pg_last_xact_replay_timestamp() AS replayed, '
                'now() AS queried')
    row = cur.fetchone()
    return {
        'database': database,
        # On the streaming replica, the data is as of the last change it replayed from the primary
        'data_as_of': _iso(row['replayed'] if row['replica'] and row['replayed'] else row['queried']),
        'entries_loaded_at': _entries_loaded(database),
        'queried_at': _iso(row['queried']),
    }


def provenance(cur: Optional[psycopg.Cursor], tool: str, arguments: dict, tables: Iterable[str], counting_unit: str,
               notes: Iterable[str] = (), database: str = 'macromolecules') -> dict:
    """ The provenance block for a tool result.

    `arguments` should be the validated arguments with defaults applied, so that calling the tool
    again with them gives the same result against the same snapshot. """

    return {
        'source': 'BMRB (Biological Magnetic Resonance Data Bank), https://bmrb.io',
        'tool': tool,
        'arguments': arguments,
        'snapshot': snapshot(cur, database),
        'tables': list(tables),
        'counting_unit': counting_unit,
        'notes': list(notes),
        'server_version': server_version(),
    }
