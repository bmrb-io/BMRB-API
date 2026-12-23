""" The ingest: process entries in parallel into a per-entry work cache, then build a release.

Work cache: <data>/work/v<PIPELINE_VERSION>/<mid>/<PDB_ID>/{entry.json, <table>.parquet}. An entry is
reused when its source file, the pipeline version and the processing parameters are unchanged, so
a weekly run only processes new and updated entries. Failed entries are retried on every run. Once
a release is built, the caches of earlier pipeline versions are removed.

Release: <data>/releases/<release_id>/ holds reboxitory.duckdb (every table), parquet/ (the same
tables as Parquet files), release.json and the set lists used. <data>/releases/current is a
symlink to the release the API serves; it is switched only once a release is complete.
"""

import collections
import concurrent.futures
import datetime
import itertools
import json
import logging
import os
import re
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
from reboxitory.bmrb import RESIDUE_MAP_SQL, SET_NAME as BMRB_SET, BmrbLinks, bmrb_entities_table, build_maps
from reboxitory.chemistry import CH_BOND_LENGTH, NH_BOND_LENGTH
from reboxitory.config import CONTACT_CUTOFF, RING_CURRENT_CUTOFF, SASA_CONTEXT, SASA_PROBE, Settings
from reboxitory.hydrogens import REDUCE_FLAGS, ReduceLimitError, reduce_version
from reboxitory.dssp import prepare_data_dir
from reboxitory.schema import TABLES, arrow_schema
from reboxitory.sets import SetChain
from reboxitory.stages import ReleaseContext, entry_stage_tables, release_steps, stage_parameters, stage_sources

logger = logging.getLogger(__name__)

CORE_ENTRY_TABLES = ('entities', 'chains', 'residues', 'rings', 'donors', 'contacts', 'ring_protons')
# The tables written per entry: the core's, then the enabled stages'
ENTRY_TABLES = CORE_ENTRY_TABLES + entry_stage_tables()
PARAMETERS = {'contact_cutoff': CONTACT_CUTOFF, 'sasa_probe': SASA_PROBE, 'sasa_context': SASA_CONTEXT,
              'ring_current_cutoff': RING_CURRENT_CUTOFF, 'reduce_flags': list(REDUCE_FLAGS),
              # Only for hydrogens placed without Reduce
              'built_nh_bond_length': NH_BOND_LENGTH, 'built_ch_bond_length': CH_BOND_LENGTH,
              # The enabled stages, with their own parameters
              'stages': stage_parameters()}


def utc_now() -> datetime.datetime:
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)


def entry_work_dir(settings: Settings, pdb_id: str) -> Path:
    return settings.work_dir / ('v%d' % PIPELINE_VERSION) / pdb_id[1:3].lower() / pdb_id


def _cache_key(source: Path, relative: str, dssp: bool, reduce: Optional[str], extra: Optional[dict] = None,
               archive: Optional[Archive] = None) -> dict:
    """ reduce: Reduce's version, or None for hydrogens placed without it. extra: the stages' own
    source files (stages.stage_sources), whose sizes and times join the key when there are any. """

    stat = source.stat()
    key = {'pipeline_version': PIPELINE_VERSION, 'source_file': relative, 'source_size': stat.st_size,
           'source_mtime': int(stat.st_mtime), 'parameters': PARAMETERS, 'dssp': dssp, 'reduce': reduce}
    if extra:
        key['extra_sources'] = {
            stage: [{'file': archive.relative(path) if archive else str(path), 'size': path.stat().st_size,
                     'mtime': int(path.stat().st_mtime)} for path in paths]
            for stage, paths in sorted(extra.items())}
    return key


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
    """ Runs in a worker process. Never raises: failures come back as entries with status "error",
    and entries without protein or nucleic acid chains (nothing to process) as "skipped". """

    from reboxitory.structure import NothingToProcess, ReduceSettings, process_entry

    pdb_id, source, relative, work, mkdssp, dssp_dir, reduce, key = job[:8]
    # The stages' own source files, {stage name: [path, ...]}, passed on only if there are any
    extra = {stage: [Path(p) for p in paths] for stage, paths in (job[8] if len(job) > 8 else {}).items()}
    sources = {'sources': extra} if extra else {}
    started = time.time()
    try:
        try:
            result = process_entry(pdb_id, Path(source), mkdssp, Path(dssp_dir) if dssp_dir else None,
                                   ReduceSettings(**reduce) if reduce else None, **sources)
            entry = result['entry']
        except ReduceLimitError as error:
            # Too large for Reduce (PDB format, or its time limit): hydrogens placed on the heavy atoms
            #  instead, which entries.hydrogens ("built") and entries.error record
            result = process_entry(pdb_id, Path(source), mkdssp, Path(dssp_dir) if dssp_dir else None, None,
                                   **sources)
            entry = result['entry']
            entry['error'] = '; '.join(filter(None, ['Hydrogens placed without Reduce: %s' % error, entry.get('error')]))
    except NothingToProcess as error:
        result = {table: [] for table in ENTRY_TABLES}
        entry = {'pdb_id': pdb_id, 'status': 'skipped', 'error': str(error)}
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
    # Failures are tried again; an entry with nothing to process won't have anything until its file changes
    if entry.get('status') in ('ok', 'skipped') and entry.pop('cache_key', None) == key:
        # Without its key, which is large and not needed again: 230,000 of them would take ~0.5 GB
        return entry
    return None


def mkdssp_version(mkdssp: str) -> Optional[str]:
    try:
        return subprocess.run([mkdssp, '--version'], capture_output=True, text=True, timeout=30).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def check_reduce(settings: Settings) -> str:
    """ Reduce's version; raises if it doesn't run. """

    version = reduce_version(settings.reduce)
    if version is None:
        raise RuntimeError('Reduce (%s) does not run. Install it, set REBOXITORY_REDUCE, or pass --no-reduce to place '
                           'hydrogens without it.' % settings.reduce)
    return version


def process_entries(settings: Settings, pdb_ids: list[str], force: bool = False, use_dssp: bool = True,
                    use_reduce: bool = True) -> dict:
    """ Processes (or reuses) every entry. Returns {pdb_id: entry metadata}. """

    archive = Archive(settings)
    reduce, version = None, None
    if use_reduce:
        version = check_reduce(settings)
        logger.info('Hydrogens from %s (%s)', settings.reduce, version)
        reduce = {'reduce': settings.reduce, 'het_dict': settings.reduce_het_dict or None,
                  'timeout': settings.reduce_timeout}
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
            # Such as an obsolete entry still listed in a set: it gets no rows, whatever the work cache holds
            error = 'Not found in the archive'
            if archive.obsolete_path(pdb_id):
                error += ' (obsolete: it is in the archive\'s obsolete directory)'
            results[pdb_id] = {'pdb_id': pdb_id, 'status': 'error', 'error': error,
                               'pipeline_version': PIPELINE_VERSION, 'processed_at': utc_now().isoformat()}
            continue
        relative = archive.relative(source)
        extra = stage_sources(archive, pdb_id)
        key = _cache_key(source, relative, use_dssp, version, extra, archive)
        work = entry_work_dir(settings, pdb_id)
        cached = None if force else _cached(work, key)
        if cached:
            results[pdb_id] = cached
        else:
            jobs.append((pdb_id, str(source), relative, str(work), settings.mkdssp if use_dssp else None,
                         str(dssp_dir) if dssp_dir else None, reduce, key,
                         {stage: [str(p) for p in paths] for stage, paths in extra.items()}))

    missing = sum(1 for e in results.values() if e['status'] == 'error')
    logger.info('%d entries: %d reused from the work cache, %d to process, %d not in the archive',
                len(pdb_ids), len(results) - missing, len(jobs), missing)
    if jobs:
        started, counts = time.time(), collections.Counter()

        def report(entry: dict) -> None:
            entry.pop('cache_key', None)
            results[entry['pdb_id']] = entry
            counts['done'] += 1
            if entry['status'] == 'skipped':
                counts['skipped'] += 1
                logger.debug('%s skipped: %s', entry['pdb_id'], entry['error'])
            elif entry['status'] != 'ok':
                counts['failed'] += 1
                logger.warning('%s: %s', entry['pdb_id'], entry['error'])
            done = counts['done']
            if done % 1000 == 0 or done == len(jobs) or (done % 100 == 0 and len(jobs) < 10000):
                elapsed = time.time() - started
                logger.info('Processed %d/%d (%d failed, %d skipped), %.0f s elapsed, about %.0f s '
                            'left', done, len(jobs), counts['failed'], counts['skipped'], elapsed,
                            elapsed / done * (len(jobs) - done))

        run_jobs(jobs, settings.workers, report)
    summary = collections.Counter(e['status'] for e in results.values())
    logger.info('%d ok, %d failed, %d skipped (no protein or nucleic acid chains)', summary['ok'], summary['error'],
                summary['skipped'])
    if use_reduce:
        built = sum(1 for e in results.values() if e['status'] == 'ok' and e.get('hydrogens') == 'built')
        if built:
            logger.info('  %6d ok with hydrogens placed without Reduce (too large for it; see entries.error)', built)
    errors = collections.Counter(_error_kind(e['error']) for e in results.values() if e['status'] == 'error')
    for kind, count in errors.most_common(10):
        logger.info('  %6d failed: %s', count, kind)
    return results


def _died(job: tuple) -> dict:
    """ The entry of a job whose worker process died (killed for using too much memory, say). """

    pdb_id, source, relative, work, _, _, _, key = job[:8]
    entry = {'pdb_id': pdb_id, 'status': 'error', 'source_file': relative, 'source_mtime': key['source_mtime'],
             'error': 'The worker process died while processing this entry (out of memory?)',
             'processed_at': utc_now().isoformat(), 'pipeline_version': PIPELINE_VERSION, 'cache_key': key}
    _write_entry(Path(work), {table: [] for table in ENTRY_TABLES}, entry)
    return entry


def _run_pool(jobs: list, workers: int, report, function=None) -> tuple[list, list]:
    """ Runs the jobs in a process pool, at most twice as many submitted as there are workers, and
    reports each entry. If a worker process dies, the pool breaks: returns (the jobs submitted but
    not reported, which one of killed it; the jobs not submitted). Both are empty otherwise. """

    function = function or _process
    queue, in_flight = iter(jobs), {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers, max_tasks_per_child=200) as pool:
        while True:
            for job in itertools.islice(queue, max(0, 2 * workers - len(in_flight))):
                try:
                    in_flight[pool.submit(function, job)] = job
                except concurrent.futures.process.BrokenProcessPool:
                    # A worker died since the last wait: report what did finish, the rest are suspects
                    suspects = [job]
                    for future, submitted in in_flight.items():
                        if future.done() and future.exception() is None:
                            report(future.result())
                        else:
                            suspects.append(submitted)
                    return suspects, list(queue)
            if not in_flight:
                return [], []
            done, _ = concurrent.futures.wait(in_flight, return_when=concurrent.futures.FIRST_COMPLETED)
            broken = False
            for future in done:
                try:
                    entry = future.result()
                except concurrent.futures.process.BrokenProcessPool:
                    broken = True
                    continue
                del in_flight[future]
                report(entry)
            if broken:
                return list(in_flight.values()), list(queue)


def run_jobs(jobs: list, workers: int, report, function=None, died=_died) -> None:
    """ Runs every job, reporting each entry. A worker process that dies (the kernel kills the largest
    process when memory runs out) breaks the pool and every job in it: those jobs are then run again
    one at a time, so that the one that kills its worker again is reported as an error and the
    others are processed, and the rest go on in a new pool. died: (job) -> what to report for it. """

    pending = list(jobs)
    while pending:
        suspects, pending = _run_pool(pending, workers, report, function)
        if suspects:
            logger.warning('A worker process died; running the %d entries it may have been processing one at a time',
                           len(suspects))
        for job in suspects:
            again, _ = _run_pool([job], 1, report, function)
            if again:
                report(died(job))


def _error_kind(error: str) -> str:
    """ An error message without its particulars (numbers, quoted names), to count failures by kind. """

    return re.sub(r"\d+(\.\d+)?|'[^']*'|\"[^\"]*\"", '…', error or '')[:120]


# ------------------------------------------------------------------------------------------------------------
# Releases
# ------------------------------------------------------------------------------------------------------------

def _sql_list(paths: list[Path]) -> str:
    return '[%s]' % ', '.join("'%s'" % str(p).replace("'", "''") for p in paths)


def _order_by(table: str) -> str:
    """ The table's ORDER BY clause, from its definition, or nothing. """

    order = TABLES[table].get('order')
    return ' ORDER BY %s' % order if order else ''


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


def _create(con: duckdb.DuckDBPyConnection, table: str, data: pa.Table) -> None:
    con.register('arrow_data', data)
    con.execute('CREATE TABLE %s AS SELECT * FROM arrow_data%s' % (table, _order_by(table)))
    con.unregister('arrow_data')


def _bmrb_tables(con: duckdb.DuckDBPyConnection, bmrb: Optional[BmrbLinks]) -> None:
    """ bmrb_links, bmrb_entity_map and bmrb_residue_map, empty without links; and the "bmrb" set:
    the protein chains of the PDB entities that a linked BMRB entity maps to. """

    if bmrb is None:
        for table in ('bmrb_links', 'bmrb_entity_map', 'bmrb_residue_map'):
            _create(con, table, arrow_schema(table).empty_table())
        return

    _create(con, 'bmrb_links', pa.Table.from_pylist(bmrb.links, schema=arrow_schema('bmrb_links')))
    entities = [{'pdb_id': p, 'entity_id': e, 'sequence': s}
                for p, e, s in con.execute('SELECT pdb_id, entity_id, sequence FROM entities').fetchall()]
    entity_map, segments = build_maps(bmrb, entities)
    _create(con, 'bmrb_entity_map', entity_map)
    con.register('bmrb_segments', segments)
    con.register('bmrb_entities', bmrb_entities_table(bmrb))
    con.execute(RESIDUE_MAP_SQL)
    con.unregister('bmrb_segments')
    con.unregister('bmrb_entities')
    con.execute("""
INSERT INTO chain_sets (set_name, pdb_id, auth_asym_id, source)
SELECT DISTINCT ?, c.pdb_id, c.auth_asym_id, ?
  FROM chains AS c JOIN bmrb_entity_map AS m ON m.pdb_id = c.pdb_id AND m.pdb_entity_id = c.entity_id""",
                [BMRB_SET, bmrb.source])


def build_release(settings: Settings, results: dict, set_chains: list[SetChain], set_texts: dict,
                  use_dssp: bool = True, bmrb: Optional[BmrbLinks] = None, use_reduce: bool = True) -> Path:
    """ Builds a release from processed entries and makes it the current one. With BMRB links,
    also the BMRB tables and the "bmrb" set. """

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
                started = time.time()
                con.execute('CREATE TABLE %s AS SELECT * FROM read_parquet(%s)%s'
                            % (table, _sql_list(files), _order_by(table)))
                logger.info('Loaded %s: %d rows from %d entries in %.0f s', table,
                            con.execute('SELECT count(*) FROM %s' % table).fetchall()[0][0], len(files),
                            time.time() - started)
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
)
-- One row per chain and set, however often a list names it (the statistics join on this key)
QUALIFY row_number() OVER (PARTITION BY set_name, pdb_id, auth_asym_id ORDER BY source, length) = 1%s""" % _order_by('chain_sets'))
        con.unregister('sets_arrow')
        _bmrb_tables(con, bmrb)

        context = ReleaseContext(con=con, settings=settings, results=results, bmrb=bmrb, building=building)
        for step in release_steps():
            started = time.time()
            step.run(context)
            # A definition marked 'view' is a view over other tables
            missing = [t for t, d in step.tables.items() if not con.execute(
                'SELECT count(*) FROM %s WHERE %s = ?' % (('duckdb_views()', 'view_name') if d.get('view')
                                                          else ('duckdb_tables()', 'table_name')), [t]).fetchall()[0][0]]
            if missing:
                raise RuntimeError('Release step %s did not create %s' % (step.name, ', '.join(missing)))
            logger.info('Release step %s: %s, in %.0f s', step.name,
                        ', '.join('%s %s' % (t, 'view' if d.get('view') else
                                             con.execute('SELECT count(*) FROM %s' % t).fetchall()[0][0])
                                  for t, d in step.tables.items()), time.time() - started)

        # Not views: counting one runs its whole join (proton_shift_terms: ~10^9 rows), and it has no size
        counts = {table: con.execute('SELECT count(*) FROM %s' % table).fetchone()[0] for table in TABLES
                  if not TABLES[table].get('view')}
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
            'hydrogens': 'reduce' if use_reduce else 'built',
            'reduce_version': reduce_version(settings.reduce) if use_reduce else None,
            'archive': str(settings.archive), 'sets': sets, 'counts': counts,
            'bmrb_links': {'source': bmrb.source, 'links': len(bmrb.links), 'entities': len(bmrb.entities)}
            if bmrb else None,
            'release_steps': {step.name: {'parameters': step.parameters, **context.info.get(step.name, {})}
                              for step in release_steps()},
            'entries_ok': len(ok),
            'entries_failed': sum(1 for e in results.values() if e['status'] == 'error'),
            'entries_skipped': sum(1 for e in results.values() if e['status'] == 'skipped'),
        }
        con.execute('CREATE TABLE release_info (key VARCHAR, value VARCHAR)')
        con.executemany('INSERT INTO release_info VALUES (?, ?)',
                        [[k, json.dumps(v) if not isinstance(v, str) else v] for k, v in info.items()])
        for table in [t for t in TABLES if not TABLES[t].get('view')] + ['release_info']:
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
    prune_work(settings)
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


def prune_work(settings: Settings) -> None:
    """ Removes the work caches of earlier pipeline versions, which no ingest reads again. Releases
    hold copies of their tables, so none needs them. Later versions are left alone, in case an
    older image is run against a newer data directory. """

    if not settings.work_dir.is_dir():
        return
    for old in settings.work_dir.iterdir():
        match = re.fullmatch(r'v(\d+)', old.name)
        if match and int(match.group(1)) < PIPELINE_VERSION and old.is_dir() and not old.is_symlink():
            logger.info('Removing the work cache of pipeline version %s', match.group(1))
            shutil.rmtree(old)
