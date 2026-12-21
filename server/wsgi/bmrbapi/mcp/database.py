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
# Running and waiting calls each hold one of uWSGI's 32 workers (wsgi.conf): together at most half of them
DEFAULT_MAX_CONCURRENT_CALLS = 12
DEFAULT_MAX_WAITING_CALLS = 4
DEFAULT_MAX_WAIT = 2  # seconds

_ACTIVE_CALLS_KEY = 'mcp:active_calls'
_WAITING_CALLS_KEY = 'mcp:waiting_calls'
_WAIT_INTERVAL = 0.1  # seconds between tries for a slot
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


def _take_place(r, key: str, token: str, limit: int, expires_after: float) -> bool:
    """ Adds `token` to the places taken under a Redis key, a sorted set scored by start time, unless
    `limit` are taken already. Places taken longer than `expires_after` seconds ago were left behind by
    a killed worker, and are given up. """

    now = time.time()
    pipe = r.pipeline()
    pipe.zremrangebyscore(key, '-inf', now - expires_after)
    pipe.zadd(key, {token: now})
    pipe.zcard(key)
    pipe.expire(key, _STALE_CALL_SECONDS)
    if pipe.execute()[2] <= limit:
        return True
    r.zrem(key, token)
    return False


def _wait_for_slot(r, token: str, limit: int) -> bool:
    """ Tries for a slot for max_wait seconds. A waiting call holds a uWSGI worker too, so only
    max_waiting_calls wait at once; any more are turned away as soon as they find no slot. """

    max_wait = float(_setting('max_wait', DEFAULT_MAX_WAIT))
    if max_wait <= 0 or not _take_place(r, _WAITING_CALLS_KEY, token,
                                        int(_setting('max_waiting_calls', DEFAULT_MAX_WAITING_CALLS)), max_wait + 5):
        return False
    try:
        give_up = time.monotonic() + max_wait
        while time.monotonic() < give_up:
            time.sleep(_WAIT_INTERVAL)
            if _take_place(r, _ACTIVE_CALLS_KEY, token, limit, _STALE_CALL_SECONDS):
                return True
        return False
    finally:
        r.zrem(_WAITING_CALLS_KEY, token)


@contextmanager
def call_slot() -> Iterator[None]:
    """ Holds one of the limited slots for a running MCP call, waiting a moment for one if they are all
    taken; raises ServerBusy if none comes free. If Redis is unavailable the call goes ahead: the limit
    is there to protect the workers, not worth failing every call over. """

    limit = int(_setting('max_concurrent_calls', DEFAULT_MAX_CONCURRENT_CALLS))
    token = uuid.uuid4().hex
    registered = False

    try:
        with RedisConnection() as r:
            registered = (_take_place(r, _ACTIVE_CALLS_KEY, token, limit, _STALE_CALL_SECONDS)
                          or _wait_for_slot(r, token, limit))
            if not registered:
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
