""" Settings, from environment variables (as docker compose sets them). """

import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


@dataclass
class Settings:
    # Releases, the per-entry work cache, and an uncompressed copy of the Chemical Component Dictionary
    data_dir: Path = field(default_factory=lambda: Path(os.environ.get('REBOXITORY_DATA', '/data')))
    # The root of a wwPDB FTP tree mirror (the directory holding pub/, or any level below it down to
    #  the divided mmCIF directory itself). Only ever read.
    archive: Path = field(default_factory=lambda: Path(os.environ.get('PDB_ARCHIVE', '/archive')))
    # The archive's NMR restraint directories (stages/restraints.py), divided like mmCIF: nmr_data
    #  (<id>_nmr-data.str.gz) and nmr_restraints_v2 (<id>_mr.str.gz). Empty: beside the divided
    #  mmCIF directory (divided/nmr_data, divided/nmr_restraints_v2). Missing directories mean no
    #  restraints.
    nmr_data: str = field(default_factory=lambda: os.environ.get('REBOXITORY_NMR_DATA', ''))
    nmr_restraints_v2: str = field(default_factory=lambda: os.environ.get('REBOXITORY_NMR_RESTRAINTS_V2', ''))
    # The archive's original restraint files (<id>.mr.gz), which "reboxitory convert-mr" reads (mr_convert.py).
    #  Empty: divided/nmr_restraints, beside the divided mmCIF directory
    nmr_restraints: str = field(default_factory=lambda: os.environ.get('REBOXITORY_NMR_RESTRAINTS', ''))
    # Where it puts the converted files, for the ingest to find. Default: <data_dir>/mr-converted
    mr_converted: Optional[Path] = field(default_factory=lambda: Path(os.environ['REBOXITORY_MR_CONVERTED'])
                                         if os.environ.get('REBOXITORY_MR_CONVERTED') else None)
    # A Python with wwpdb.utils.nmr (requirements-mr.txt); it can be an environment of its own
    mr_python: str = field(default_factory=lambda: os.environ.get('REBOXITORY_MR_PYTHON', '') or sys.executable)
    # Seconds it may take for one file
    mr_timeout: float = field(default_factory=lambda: float(os.environ.get('REBOXITORY_MR_TIMEOUT', '1800')))
    # Where PISCES lists are downloaded to: the only place the ingest writes anything it downloads.
    #  Default: <data_dir>/pisces
    pisces_dir: Optional[Path] = field(default_factory=lambda: Path(os.environ['REBOXITORY_PISCES_DIR'])
                             if os.environ.get('REBOXITORY_PISCES_DIR') else None)
    # BMRB-PDB links with BMRB entity sequences to process along with any other sets: "postgres" (read
    #  from BMRB's database, below), or a JSON file (or URL) of the same document
    bmrb_links: str = field(default_factory=lambda: os.environ.get('REBOXITORY_BMRB_LINKS', ''))
    # The BMRB API's configuration file (its "postgres" settings), for reading BMRB's database
    #  directly: the BMRB links ("--bmrb postgres") and the shifts (reboxitory.bmrb_db,
    #  stages/bmrb_shifts.py)
    bmrb_api_config: Path = field(default_factory=lambda: Path(os.environ.get('BMRB_API_CONFIG',
                                                                              '/config/configuration.json')))
    # The Python 3 port of the Wishart lab's RCI (stages/rci.py): a directory holding
    #  rci_v_1n_10_6_12_A.py, stats.py, pstat.py and Total_average_coeff_all. Empty: no RCI
    rci_dir: str = field(default_factory=lambda: os.environ.get('REBOXITORY_RCI_DIR', ''))
    mkdssp: str = field(default_factory=lambda: os.environ.get('REBOXITORY_MKDSSP', 'mkdssp'))
    # Reduce, which adds the hydrogens, and its het dictionary (empty: the one it was built with)
    reduce: str = field(default_factory=lambda: os.environ.get('REBOXITORY_REDUCE', 'reduce'))
    reduce_het_dict: str = field(default_factory=lambda: os.environ.get('REBOXITORY_REDUCE_HET_DICT', ''))
    # Seconds Reduce may take for one entry (all its models); an entry it doesn't finish gets its
    #  hydrogens placed without Reduce (entries.hydrogens = 'built')
    reduce_timeout: float = field(default_factory=lambda: float(os.environ.get('REBOXITORY_REDUCE_TIMEOUT', '900')))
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

    def __post_init__(self):
        if self.pisces_dir is None:
            self.pisces_dir = self.data_dir / 'pisces'
        if self.mr_converted is None:
            self.mr_converted = self.data_dir / 'mr-converted'
        # A relative path would be taken as relative to the archive, as those of the archive's directories are
        self.mr_converted = Path(self.mr_converted).absolute()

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
# Rings whose centroid is within this distance of a proton count towards its ring-current factors.
#  The Haigh-Mallion factor falls off as 1/r^3: at 15 Å it is under 1 % of its value at 3 Å.
RING_CURRENT_CUTOFF = 15.0  # Å
