""" The ingest: process entries in parallel into a per-entry work cache, then build a release.

Work cache: <data>/work/v<PIPELINE_VERSION>/<mid>/<PDB_ID>/{entry.json, <table>.parquet}. An entry is
reused when its source file, the pipeline version and the processing parameters are unchanged, so
a weekly run only processes new and updated entries. Failed entries are retried on every run.

Release: <data>/releases/<release_id>/ holds reboxitory.duckdb (every table), parquet/ (the same
tables as Parquet files), release.json and the set lists used. <data>/releases/current is a
symlink to the release the API serves; it is switched only once a release is complete.
"""

import concurrent.futures
import datetime
import json
import logging
import os
import shutil
import subprocess
import time
import traceback
from pathlib import Path
from typing import Optional

import duckdb
import pyarrow as pa
import pyarrow.parquet as pq

from reboxitory import PIPELINE_VERSION, __version__
from reboxitory.archive import Archive
from reboxitory.chemistry import NH_BOND_LENGTH
from reboxitory.config import CONTACT_CUTOFF, SASA_CONTEXT, SASA_PROBE, Settings
from reboxitory.dssp import prepare_data_dir
from reboxitory.schema import TABLES, arrow_schema
from reboxitory.sets import SetChain

logger = logging.getLogger(__name__)

ENTRY_TABLES = ('chains', 'residues', 'rings', 'donors', 'contacts')
PARAMETERS = {'contact_cutoff': CONTACT_CUTOFF, 'nh_bond_length': NH_BOND_LENGTH, 'sasa_probe': SASA_PROBE,
              'sasa_context': SASA_CONTEXT}


def utc_now() -> datetime.datetime:
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)


def entry_work_dir(settings: Settings, pdb_id: str) -> Path:
    return settings.work_dir / ('v%d' % PIPELINE_VERSION) / pdb_id[1:3].lower() / pdb_id


def _cache_key(source: Path, relative: str, dssp: bool) -> dict:
    stat = source.stat()
    return {'pipeline_version': PIPELINE_VERSION, 'source_file': relative, 'source_size': stat.st_size,
            'source_mtime': int(stat.st_mtime), 'parameters': PARAMETERS, 'dssp': dssp}


def _write_entry(work: Path, result: dict, meta: dict) -> None:
    """ Writes an entry's tables, then its entry.json last: an entry.json means the entry is complete. """

    work.mkdir(parents=True, exist_ok=True)
    marker = work / 'entry.json'
    if marker.exists():
        marker.unlink()
    for table in ENTRY_TABLES:
        pq.write_table(pa.Table.from_pylist(result[table], schema=arrow_schema(table)), work / ('%s.parquet' % table))
    temporary = work / 'entry.json.tmp'
    temporary.write_text(json.dumps(meta, default=str))
    os.replace(temporary, marker)


def _process(job: tuple) -> dict:
    """ Runs in a worker process. Never raises: failures come back as entries with status "error". """

    from reboxitory.structure import process_entry

    pdb_id, source, relative, work, mkdssp, dssp_dir, key = job
    started = time.time()
    try:
        result = process_entry(pdb_id, Path(source), mkdssp, Path(dssp_dir) if dssp_dir else None)
        entry = result['entry']
    except Exception as error:  # A bad file must not stop the ingest
        logger.debug('%s failed:\n%s', pdb_id, traceback.format_exc())
        result = {table: [] for table in ENTRY_TABLES}
        entry = {'pdb_id': pdb_id, 'status': 'error', 'error': '%s: %s' % (type(error).__name__, error)}
    entry.update(source_file=relative, source_mtime=key['source_mtime'], processed_at=utc_now().isoformat(),
                 pipeline_version=PIPELINE_VERSION, seconds=round(time.time() - started, 2), cache_key=key)
    _write_entry(Path(work), result, entry)
    return entry


def _cached(work: Path, key: dict) -> Optional[dict]:
    try:
        entry = json.loads((work / 'entry.json').read_text())
    except (OSError, ValueError):
        return None
    if entry.get('status') == 'ok' and entry.get('cache_key') == key:
        return entry
    return None


def mkdssp_version(mkdssp: str) -> Optional[str]:
    try:
        return subprocess.run([mkdssp, '--version'], capture_output=True, text=True, timeout=30).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def process_entries(settings: Settings, pdb_ids: list[str], force: bool = False, use_dssp: bool = True) -> dict:
    """ Processes (or reuses) every entry. Returns {pdb_id: entry metadata}. """

    archive = Archive(settings)
    dssp_dir = None
    if use_dssp:
        if mkdssp_version(settings.mkdssp) is None:
            raise RuntimeError('mkdssp (%s) does not run. Install DSSP 4, set REBOXITORY_MKDSSP, or pass --no-dssp.'
                               % settings.mkdssp)
        logger.info('Preparing the Chemical Component Dictionary for mkdssp')
        dssp_dir = prepare_data_dir(archive.ccd_path(), settings.libcifpp_share, settings.cache_dir / 'libcifpp')

    results, jobs = {}, []
    for pdb_id in pdb_ids:
        source = archive.entry_path(pdb_id)
        if source is None:
            results[pdb_id] = {'pdb_id': pdb_id, 'status': 'error', 'error': 'Not found in the archive',
                               'pipeline_version': PIPELINE_VERSION, 'processed_at': utc_now().isoformat()}
            continue
        relative = archive.relative(source)
        key = _cache_key(source, relative, use_dssp)
        work = entry_work_dir(settings, pdb_id)
        cached = None if force else _cached(work, key)
        if cached:
            results[pdb_id] = cached
        else:
            jobs.append((pdb_id, str(source), relative, str(work), settings.mkdssp if use_dssp else None,
                         str(dssp_dir) if dssp_dir else None, key))

    missing = sum(1 for e in results.values() if e['status'] == 'error')
    logger.info('%d entries: %d reused from the work cache, %d to process, %d not in the archive',
                len(pdb_ids), len(results) - missing, len(jobs), missing)
    if jobs:
        started, done, failed = time.time(), 0, 0
        with concurrent.futures.ProcessPoolExecutor(max_workers=settings.workers, max_tasks_per_child=200) as pool:
            for entry in pool.map(_process, jobs, chunksize=4):
                results[entry['pdb_id']] = entry
                done += 1
                if entry['status'] != 'ok':
                    failed += 1
                    logger.warning('%s: %s', entry['pdb_id'], entry['error'])
                if done % 100 == 0 or done == len(jobs):
                    elapsed = time.time() - started
                    logger.info('Processed %d/%d (%d failed), %.0f s elapsed, about %.0f s left', done, len(jobs),
                                failed, elapsed, elapsed / done * (len(jobs) - done))
    return results


# ------------------------------------------------------------------------------------------------------------
# Releases
# ------------------------------------------------------------------------------------------------------------

def _sql_list(paths: list[Path]) -> str:
    return '[%s]' % ', '.join("'%s'" % str(p).replace("'", "''") for p in paths)


_ORDER = {
    'entries': 'pdb_id', 'chains': 'pdb_id, label_asym_id', 'chain_sets': 'set_name, pdb_id, auth_asym_id',
    'residues': 'pdb_id, label_asym_id, label_seq_id', 'rings': 'pdb_id, label_asym_id, label_seq_id, ring_name',
    'donors': 'pdb_id, label_asym_id, label_seq_id, donor_atom, h_atom',
    'contacts': 'pdb_id, donor_label_asym_id, donor_label_seq_id, h_atom, d_hm',
}


def _entries_table(results: dict) -> pa.Table:
    columns = [name for name, _, _ in TABLES['entries']['columns']]
    rows = []
    for entry in results.values():
        row = {name: entry.get(name) for name in columns}
        for stamp in ('source_mtime', 'processed_at'):
            value = row[stamp]
            if isinstance(value, (int, float)):
                row[stamp] = datetime.datetime.fromtimestamp(value, datetime.timezone.utc)
            elif isinstance(value, str):
                row[stamp] = datetime.datetime.fromisoformat(value)
        rows.append(row)
    return pa.Table.from_pylist(rows, schema=arrow_schema('entries'))


def _chain_sets_table(set_chains: list[SetChain]) -> pa.Table:
    rows = [{'set_name': c.set_name, 'pdb_id': c.pdb_id, 'auth_asym_id': c.auth_asym_id, 'source': c.source,
             'length': c.length, 'method': c.method, 'resolution': c.resolution, 'r_factor': c.r_factor,
             'r_free': c.r_free} for c in set_chains]
    return pa.Table.from_pylist(rows, schema=arrow_schema('chain_sets'))


def build_release(settings: Settings, results: dict, set_chains: list[SetChain], set_texts: dict,
                  use_dssp: bool = True) -> Path:
    """ Builds a release from processed entries and makes it the current one. """

    release_id = utc_now().strftime('%Y%m%dT%H%M%SZ')
    settings.releases_dir.mkdir(parents=True, exist_ok=True)
    final = settings.releases_dir / release_id
    building = settings.releases_dir / ('.%s.building' % release_id)
    if building.exists():
        shutil.rmtree(building)
    (building / 'parquet').mkdir(parents=True)
    (building / 'sets').mkdir()

    ok = sorted(pdb_id for pdb_id, entry in results.items() if entry['status'] == 'ok')
    con = duckdb.connect(str(building / 'reboxitory.duckdb'))
    try:
        con.execute("SET preserve_insertion_order = false")
        for table in ENTRY_TABLES:
            files = [entry_work_dir(settings, pdb_id) / ('%s.parquet' % table) for pdb_id in ok]
            if files:
                con.execute('CREATE TABLE %s AS SELECT * FROM read_parquet(%s) ORDER BY %s'
                            % (table, _sql_list(files), _ORDER[table]))
            else:
                con.register('empty_arrow', arrow_schema(table).empty_table())
                con.execute('CREATE TABLE %s AS SELECT * FROM empty_arrow' % table)
                con.unregister('empty_arrow')

        con.register('entries_arrow', _entries_table(results))
        con.execute('CREATE TABLE entries AS SELECT * FROM entries_arrow ORDER BY pdb_id')
        con.unregister('entries_arrow')

        # Sets that list whole entries get every protein chain of those entries
        con.register('sets_arrow', _chain_sets_table(set_chains))
        con.execute("""
CREATE TABLE chain_sets AS
SELECT * FROM (
  SELECT * FROM sets_arrow WHERE auth_asym_id IS NOT NULL
  UNION ALL
  SELECT s.set_name, s.pdb_id, c.auth_asym_id, s.source, s.length, s.method, s.resolution, s.r_factor, s.r_free
    FROM sets_arrow AS s JOIN chains AS c ON c.pdb_id = s.pdb_id
   WHERE s.auth_asym_id IS NULL
) ORDER BY %s""" % _ORDER['chain_sets'])
        con.unregister('sets_arrow')

        counts = {table: con.execute('SELECT count(*) FROM %s' % table).fetchone()[0] for table in TABLES}
        sets = {}
        for set_name, source, chains, entries in con.execute(
                'SELECT set_name, any_value(source), count(*), count(DISTINCT pdb_id) FROM chain_sets '
                'GROUP BY set_name ORDER BY set_name').fetchall():
            processed = con.execute(
                'SELECT count(*) FROM chain_sets AS s JOIN chains AS c ON c.pdb_id = s.pdb_id AND '
                'c.auth_asym_id = s.auth_asym_id WHERE s.set_name = ?', [set_name]).fetchone()[0]
            sets[set_name] = {'source': source, 'chains_listed': chains, 'entries_listed': entries,
                              'chains_processed': processed}

        info = {
            'release_id': release_id, 'built_at': utc_now().isoformat(), 'reboxitory_version': __version__,
            'pipeline_version': PIPELINE_VERSION, 'parameters': PARAMETERS, 'dssp': use_dssp,
            'mkdssp_version': mkdssp_version(settings.mkdssp) if use_dssp else None,
            'archive': str(settings.archive), 'sets': sets, 'counts': counts,
            'entries_ok': len(ok), 'entries_failed': len(results) - len(ok),
        }
        con.execute('CREATE TABLE release_info (key VARCHAR, value VARCHAR)')
        con.executemany('INSERT INTO release_info VALUES (?, ?)',
                        [[k, json.dumps(v) if not isinstance(v, str) else v] for k, v in info.items()])
        for table in list(TABLES) + ['release_info']:
            con.execute("COPY %s TO '%s' (FORMAT parquet, COMPRESSION zstd)"
                        % (table, building / 'parquet' / ('%s.parquet' % table)))
        con.execute('CHECKPOINT')
    finally:
        con.close()

    for name, text in set_texts.items():
        (building / 'sets' / name).write_text(text)
    (building / 'release.json').write_text(json.dumps(info, indent=2))
    os.replace(building, final)
    switch_current(settings, final)
    prune_releases(settings)
    logger.info('Release %s: %s', release_id, ', '.join('%s %d' % item for item in counts.items()))
    return final


def switch_current(settings: Settings, release: Path) -> None:
    link = settings.current_release
    temporary = link.with_name('.current.tmp')
    if temporary.is_symlink() or temporary.exists():
        temporary.unlink()
    temporary.symlink_to(release.name)
    os.replace(temporary, link)


def prune_releases(settings: Settings) -> None:
    current = settings.current_release.resolve()
    releases = sorted(p for p in settings.releases_dir.iterdir()
                      if p.is_dir() and not p.is_symlink() and not p.name.startswith('.'))
    for old in releases[:-settings.keep_releases] if settings.keep_releases > 0 else []:
        if old.resolve() != current:
            logger.info('Removing old release %s', old.name)
            shutil.rmtree(old)
