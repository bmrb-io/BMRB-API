""" The pipeline's optional pieces: each module here adds tables, computed either per entry or once
per release, without touching the core (structure.py, ingest.py, schema.py).

Two kinds:

  EntryStage   runs in the worker for each entry, after the core tables are computed, and returns
               rows for its own tables. It gets an EntryData (structure.py) holding everything the
               core already read and computed: the structure with hydrogens, the non-polymer atoms,
               the chains, assemblies, DSSP, Reduce's flips, per-atom solvent accessibility, ...
               Its rows go into the per-entry work cache like the core tables.

  ReleaseStep  runs once when a release is built, after every entry table and the BMRB tables are
               loaded, with the release's DuckDB connection (ReleaseContext). It creates its tables
               (always, if empty) and may add views and rows to chain_sets.

A module defines STAGE (an EntryStage) or STEP (a ReleaseStep), plus its tables in the same format
as schema.py. A stage that is not ENABLED contributes nothing: no tables, no work, no parameters,
so stubs can sit here until they are implemented. Enabling a stage, or changing its PARAMETERS,
changes the work cache key, so every entry is processed again on the next ingest.

A stage that reads files of its own besides the entry's mmCIF (such as NMR restraints) gives a
`sources` function, (archive.Archive, pdb_id) -> [Path]: the files it will read for that entry.
Their sizes and modification times join the entry's work cache key, so that a new or changed file
is picked up, and the stage finds them in EntryData.sources[stage name].

Rules for stage modules, so they stay independent:
  - Import from reboxitory.columns, not reboxitory.schema (schema imports this package).
  - Own your tables: their names must not clash with the core's or another stage's.
  - Keep per-entry work proportionate: the full PDB is about 230,000 entries. Say in the table
    description which models a table covers.
  - Don't bump PIPELINE_VERSION; whoever merges does.
"""

import importlib
from dataclasses import dataclass, field
from typing import Callable, Optional

# The order matters: release steps run in this order, so a step can use the tables of the ones before it.
ENTRY_STAGE_MODULES = (
    'covalent_links',
    'interactions',
    'groups',
    'sidechains',
    'protonation',
    'proton_terms',
    'ensembles',
    'restraints',
    'nucleic',
)
RELEASE_STEP_MODULES = (
    'clusters',
    'bmrb_shifts',
    'nucleic_shifts',
    'referencing',
    'reference_shifts',
    'calibrations',
    'structure_pairs',
    'rci',
    'mr_conversions',
)


@dataclass(frozen=True)
class EntryStage:
    name: str
    tables: dict
    # (EntryData) -> {table name: [row dict, ...]} for every table in `tables`
    run: Callable
    enabled: bool = False
    # Settings that change the rows; part of the work cache key
    parameters: dict = field(default_factory=dict)
    # (archive.Archive, pdb_id) -> [Path]: the files besides the mmCIF that run() reads for the entry
    sources: Optional[Callable] = None


@dataclass(frozen=True)
class ReleaseStep:
    name: str
    tables: dict
    # (ReleaseContext) -> None; creates every table in `tables`
    run: Callable
    enabled: bool = False
    parameters: dict = field(default_factory=dict)


@dataclass
class ReleaseContext:
    con: object  # duckdb.DuckDBPyConnection of the release being built
    settings: object  # reboxitory.config.Settings
    results: dict  # pdb_id -> entry metadata, as process_entries returned it
    bmrb: object  # reboxitory.bmrb.BmrbLinks, or None
    building: object  # pathlib.Path of the release directory being built
    info: dict = field(default_factory=dict)  # added to release.json under the step's name


def _modules(names: tuple) -> list:
    return [importlib.import_module('reboxitory.stages.%s' % name) for name in names]


def entry_stages(include_disabled: bool = False) -> list[EntryStage]:
    stages = [module.STAGE for module in _modules(ENTRY_STAGE_MODULES)]
    return [s for s in stages if s.enabled or include_disabled]


def release_steps(include_disabled: bool = False) -> list[ReleaseStep]:
    steps = [module.STEP for module in _modules(RELEASE_STEP_MODULES)]
    return [s for s in steps if s.enabled or include_disabled]


def entry_stage_tables() -> tuple[str, ...]:
    return tuple(name for stage in entry_stages() for name in stage.tables)


def stage_tables() -> dict:
    """ The tables of every enabled stage and step. """

    tables = {}
    for stage in entry_stages() + release_steps():
        for name, table in stage.tables.items():
            if name in tables:
                raise ValueError('Table %s is defined by two stages' % name)
            tables[name] = table
    return tables


def stage_parameters() -> dict:
    """ For the work cache key and release.json: the enabled stages and their parameters. """

    return {stage.name: stage.parameters for stage in entry_stages()}


def stage_sources(archive, pdb_id: str) -> dict:
    """ {stage name: [Path, ...]}: the files besides the mmCIF that the enabled stages read for an
    entry (EntryStage.sources). Stages without any are left out. """

    found = {}
    for stage in entry_stages():
        if stage.sources is not None:
            paths = list(stage.sources(archive, pdb_id))
            if paths:
                found[stage.name] = paths
    return found
