""" Settings, from environment variables (as docker compose sets them). """

import os
from dataclasses import dataclass, field
from pathlib import Path


def _env_bool(name: str, default: bool) -> bool:
    value = os.environ.get(name)
    if value is None or value == '':
        return default
    return value.strip().lower() in ('1', 'true', 'yes', 'on')


@dataclass
class Settings:
    # Where releases, the per-entry work cache and downloads live
    data_dir: Path = field(default_factory=lambda: Path(os.environ.get('REBOXITORY_DATA', '/data')))
    # The root of a wwPDB FTP tree mirror (the directory holding pub/, or any level below it down to
    #  the divided mmCIF directory itself)
    archive: Path = field(default_factory=lambda: Path(os.environ.get('PDB_ARCHIVE', '/archive')))
    # Fetch entries (and the CCD) missing from the archive from files.wwpdb.org into the data directory
    download_missing: bool = field(default_factory=lambda: _env_bool('REBOXITORY_DOWNLOAD_MISSING', False))
    download_base: str = field(default_factory=lambda: os.environ.get(
        'REBOXITORY_DOWNLOAD_BASE', 'https://files.wwpdb.org/pub/pdb/data'))
    mkdssp: str = field(default_factory=lambda: os.environ.get('REBOXITORY_MKDSSP', 'mkdssp'))
    # The dictionaries that ship with libcifpp (mmcif_pdbx.dic and friends)
    libcifpp_share: Path = field(default_factory=lambda: Path(os.environ.get('LIBCIFPP_SHARE', '/usr/share/libcifpp')))
    # The PDB Chemical Component Dictionary; found in the archive when not set
    ccd: str = field(default_factory=lambda: os.environ.get('REBOXITORY_CCD', ''))
    workers: int = field(default_factory=lambda: int(os.environ.get('REBOXITORY_WORKERS', '0')) or os.cpu_count() or 1)
    keep_releases: int = field(default_factory=lambda: int(os.environ.get('REBOXITORY_KEEP_RELEASES', '3')))

    # API
    query_timeout: float = field(default_factory=lambda: float(os.environ.get('REBOXITORY_QUERY_TIMEOUT', '30')))
    max_rows: int = field(default_factory=lambda: int(os.environ.get('REBOXITORY_MAX_ROWS', '10000')))
    duckdb_threads: int = field(default_factory=lambda: int(os.environ.get('REBOXITORY_DUCKDB_THREADS', '4')))
    duckdb_memory: str = field(default_factory=lambda: os.environ.get('REBOXITORY_DUCKDB_MEMORY', '4GB'))

    @property
    def releases_dir(self) -> Path:
        return self.data_dir / 'releases'

    @property
    def current_release(self) -> Path:
        """ A symlink to the release the API serves. """
        return self.data_dir / 'releases' / 'current'

    @property
    def work_dir(self) -> Path:
        return self.data_dir / 'work'

    @property
    def cache_dir(self) -> Path:
        return self.data_dir / 'cache'


# Processing parameters. They are part of the work cache key, so changing one reprocesses every entry.
CONTACT_CUTOFF = 6.0  # Å, H to ring centroid
SASA_PROBE = 1.4  # Å
# Atoms farther than this from a chain can't touch its solvent accessible surface: twice the
#  largest ProtOr radius plus the probe diameter is under 7 Å
SASA_CONTEXT = 8.0  # Å
