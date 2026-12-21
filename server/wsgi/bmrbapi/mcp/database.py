""" Database access for MCP tools, and the limit on how many MCP calls run at once.

Every tool reads through read_only_cursor(). It may be connected to the production streaming
replica, where long queries hold back or get cancelled by replay, and it shares the API's uWSGI
workers with the website, so every call is read-only, time limited, and counted against a cap
shared by all workers through Redis.
"""

import logging
import time
import uuid
from contextlib import contextmanager
from typing import Iterator

import psycopg
import redis

from bmrbapi.exceptions import ServerException
from bmrbapi.utils.configuration import configuration
from bmrbapi.utils.connections import PostgresConnection, RedisConnection

logger = logging.getLogger(__name__)

# Defaults, overridable in the "mcp" section of configuration.json
DEFAULT_STATEMENT_TIMEOUT = 25  # seconds; the replica cancels conflicting queries after 30s by default
DEFAULT_MAX_CONCURRENT_CALLS = 4  # out of uWSGI's 10 workers

_ACTIVE_CALLS_KEY = 'mcp:active_calls'
# A call still registered after uWSGI's harakiri limit belonged to a worker that was killed
_STALE_CALL_SECONDS = 300


class ServerBusy(Exception):
    """ Too many MCP calls are already running. """


def _setting(name: str, default):
    return configuration.get('mcp', {}).get(name, default)


def statement_timeout() -> float:
    return float(_setting('statement_timeout', DEFAULT_STATEMENT_TIMEOUT))


@contextmanager
def read_only_cursor() -> Iterator[psycopg.Cursor]:
    """ A cursor in a READ ONLY, REPEATABLE READ transaction with a statement timeout.

    REPEATABLE READ means every query a tool runs sees the same snapshot, even when it straddles
    a reload. Rows are returned as dicts. Refer to tables with their schema (macromolecules."Entry"),
    as no search_path is set. """

    with PostgresConnection(real_dict_cursor=True) as cur:
        # Must come before anything else in the transaction
        cur.execute('SET TRANSACTION ISOLATION LEVEL REPEATABLE READ, READ ONLY')
        cur.execute("SELECT set_config('statement_timeout', %s, true)",
                    ['%dms' % (statement_timeout() * 1000)])
        yield cur


def prefer_hash_joins(cur: psycopg.Cursor) -> None:
    """ Turns off nested loop joins for the rest of the transaction.

    For queries that join the shift list conditions (semantics.shift_list_conditions_sql) to
    Atom_chem_shift. The conditions are parsed from free text, so the planner can't estimate how many
    shift lists a pH or temperature filter keeps; it guesses one, picks a nested loop that runs an
    index scan of Atom_chem_shift per shift list, and takes minutes. Hash joins take seconds. """

    cur.execute("SELECT set_config('enable_nestloop', 'off', true)")


def is_recovery_conflict(error: Exception) -> bool:
    """ Whether a hot standby cancelled the query to apply changes from the primary. Retrying works. """

    return isinstance(error, psycopg.errors.SerializationFailure) and 'conflict with recovery' in str(error)


@contextmanager
def call_slot() -> Iterator[None]:
    """ Holds one of the limited slots for a running MCP call; raises ServerBusy if none is free.

    Slots are kept in a Redis sorted set scored by start time, so a slot left behind by a killed
    worker expires instead of leaking. If Redis is unavailable the call goes ahead: the limit is
    there to protect the workers, not worth failing every call over. """

    limit = int(_setting('max_concurrent_calls', DEFAULT_MAX_CONCURRENT_CALLS))
    token = uuid.uuid4().hex
    now = time.time()
    registered = False

    try:
        with RedisConnection() as r:
            pipe = r.pipeline()
            pipe.zremrangebyscore(_ACTIVE_CALLS_KEY, '-inf', now - _STALE_CALL_SECONDS)
            pipe.zadd(_ACTIVE_CALLS_KEY, {token: now})
            pipe.zcard(_ACTIVE_CALLS_KEY)
            pipe.expire(_ACTIVE_CALLS_KEY, _STALE_CALL_SECONDS)
            active = pipe.execute()[2]
            registered = True
            if active > limit:
                r.zrem(_ACTIVE_CALLS_KEY, token)
                registered = False
                raise ServerBusy()
    except (redis.RedisError, ServerException) as error:
        # ServerException: RedisConnection's own error when the sentinels can't name a master
        logger.info('MCP call limit not enforced, Redis unavailable: %s', error)

    try:
        yield
    finally:
        if registered:
            try:
                with RedisConnection() as r:
                    r.zrem(_ACTIVE_CALLS_KEY, token)
            except (redis.RedisError, ServerException) as error:
                logger.info('Could not release MCP call slot: %s', error)
