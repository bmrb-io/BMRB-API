""" Read-only access to the current release, with limits on what a query may do.

Each API process opens the release's DuckDB file read-only, with access to the file system and to
extensions turned off and the configuration locked, so a query (including arbitrary SQL from
/v1/sql) can read the tables and nothing else. When the "current" symlink moves to a new release,
the next request opens the new one; queries already running finish on the old one.
"""

import datetime
import decimal
import json
import math
import struct
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Optional

import duckdb

from reboxitory.config import Settings
from reboxitory.schema import TABLES

RELOAD_CHECK_SECONDS = 5.0


class NoRelease(Exception):
    pass


class QueryError(Exception):
    """ The query is wrong, too slow, or the server is busy: the message says which, for the caller. """


class Busy(Exception):
    pass


@dataclass
class QueryResult:
    columns: list
    rows: list
    truncated: bool
    elapsed_ms: int


_FLOAT32 = struct.Struct('f')


def _is_float32(value: float) -> bool:
    """ Whether a double is exactly a single-precision value, as every value of a FLOAT column is. """

    try:
        return _FLOAT32.unpack(_FLOAT32.pack(value))[0] == value
    except OverflowError:
        return False


def _shortest_float32(value: float) -> float:
    """ The shortest decimal that is the same float32: 2.0410001 (float32 2.041) gives 2.041. """

    for digits in range(6, 10):
        shorter = float('%.*g' % (digits, value))
        if _FLOAT32.pack(shorter) == _FLOAT32.pack(value):
            return shorter
    return value


def json_value(value: Any) -> Any:
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        # Float32 columns come back as doubles with noise digits (2.0410001): those are given as the shortest
        #  decimal with the same float32 value. Any other double (shifts, aggregates, the views' ppm) is
        #  already its shortest form; one that happens to be a float32 value too (1234567.0) is unchanged.
        return _shortest_float32(value) if _is_float32(value) else value
    if isinstance(value, decimal.Decimal):
        return json_value(float(value))
    if isinstance(value, (datetime.datetime, datetime.date)):
        return value.isoformat()
    if isinstance(value, (list, tuple)):
        return [json_value(v) for v in value]
    if isinstance(value, dict):
        return {k: json_value(v) for k, v in value.items()}
    return value


class Release:
    def __init__(self, path: Path, settings: Settings):
        self.path = path
        self.info = json.loads((path / 'release.json').read_text())
        self.connection = duckdb.connect(str(path / 'reboxitory.duckdb'), read_only=True, config={
            'enable_external_access': False,
            'autoinstall_known_extensions': False,
            'autoload_known_extensions': False,
            'threads': settings.duckdb_threads,
            'memory_limit': settings.duckdb_memory,
            'lock_configuration': True,
        })

    @property
    def release_id(self) -> str:
        return self.info['release_id']


class Database:
    def __init__(self, settings: Settings):
        self.settings = settings
        self._release: Optional[Release] = None
        self._checked = 0.0
        self._lock = threading.Lock()
        self._slots = threading.BoundedSemaphore(max(1, settings.duckdb_threads))

    def release(self) -> Release:
        now = time.monotonic()
        if self._release is not None and now - self._checked < RELOAD_CHECK_SECONDS:
            return self._release
        with self._lock:
            self._checked = now
            current = self.settings.current_release
            if not current.exists():
                if self._release is not None:
                    return self._release
                raise NoRelease('No release has been built yet: run the ingest.')
            target = current.resolve()
            if self._release is None or self._release.path != target:
                self._release = Release(target, self.settings)
            return self._release

    def query(self, sql: str, params: Optional[list] = None, max_rows: Optional[int] = None,
              timeout: Optional[float] = None) -> QueryResult:
        """ Runs one query, stopping it after `timeout` seconds and reading at most max_rows rows. """

        release = self.release()
        max_rows = max_rows or self.settings.max_rows
        timeout = timeout or self.settings.query_timeout
        if not self._slots.acquire(timeout=5):
            raise Busy('The server is running as many queries as it can. Try again in a few seconds.')
        cursor = release.connection.cursor()
        timer = threading.Timer(timeout, cursor.interrupt)
        started = time.monotonic()
        try:
            timer.start()
            cursor.execute(sql, params or [])
            columns = [d[0] for d in cursor.description]
            rows = cursor.fetchmany(max_rows + 1)
        except duckdb.InterruptException:
            raise QueryError('The query took longer than %g seconds and was stopped. Add filters, or aggregate '
                             'instead of returning rows.' % timeout)
        except duckdb.Error as error:
            raise QueryError(str(error).strip())
        finally:
            timer.cancel()
            cursor.close()
            self._slots.release()
        truncated = len(rows) > max_rows
        return QueryResult(columns=columns, rows=[[json_value(v) for v in row] for row in rows[:max_rows]],
                           truncated=truncated, elapsed_ms=int((time.monotonic() - started) * 1000))

    def records(self, sql: str, params: Optional[list] = None, max_rows: Optional[int] = None) -> list[dict]:
        result = self.query(sql, params, max_rows)
        return [dict(zip(result.columns, row)) for row in result.rows]


def _base_tables(node: Any, found: set) -> None:
    if isinstance(node, dict):
        if node.get('type') == 'BASE_TABLE' and node.get('table_name'):
            found.add(node['table_name'].lower())
        for value in node.values():
            _base_tables(value, found)
    elif isinstance(node, list):
        for value in node:
            _base_tables(value, found)


def tables_read(connection: duckdb.DuckDBPyConnection, sql: str) -> list:
    """ The release's tables and views a query names, for the provenance of its result: from the
    parsed query, as written (a view by its own name). Not get_table_names, which binds the query
    and fails on any JOIN ... USING (DuckDB 2.0). """

    try:
        tree = json.loads(connection.execute('SELECT json_serialize_sql(?)', [sql]).fetchone()[0])
    except (duckdb.Error, TypeError, ValueError):
        return []
    found = set()
    _base_tables(tree.get('statements', []), found)
    return sorted(name for name in found if name in TABLES or name == 'release_info')


def check_select(connection: duckdb.DuckDBPyConnection, sql: str) -> None:
    """ Allows exactly one SELECT statement (WITH ... SELECT included). The read-only database and
    the disabled file system already stop anything else; this gives a clearer error first. """

    try:
        statements = connection.extract_statements(sql)
    except duckdb.Error as error:
        raise QueryError(str(error).strip())
    if len(statements) != 1:
        raise QueryError('Send exactly one SQL statement (got %d).' % len(statements))
    if statements[0].type != duckdb.StatementType.SELECT:
        raise QueryError('Only SELECT queries are allowed (got %s).' % statements[0].type.name)
