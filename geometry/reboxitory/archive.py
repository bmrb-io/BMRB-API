""" Finding entries and the Chemical Component Dictionary in a wwPDB FTP tree mirror, which is only
ever read. """

import logging
import os
from pathlib import Path
from typing import Optional

from reboxitory.config import Settings

logger = logging.getLogger(__name__)

# Below the mirror root, wherever the mirror starts
_MMCIF_SUBPATHS = ('pub/pdb/data/structures/divided/mmCIF', 'pdb/data/structures/divided/mmCIF',
                   'data/structures/divided/mmCIF', 'structures/divided/mmCIF', 'divided/mmCIF', 'mmCIF', '')
_CCD_SUBPATHS = ('pub/pdb/data/monomers/components.cif.gz', 'pdb/data/monomers/components.cif.gz',
                 'data/monomers/components.cif.gz', 'monomers/components.cif.gz', 'components.cif.gz')


class ArchiveError(Exception):
    pass


def normalize_pdb_id(pdb_id: str) -> str:
    pdb_id = pdb_id.strip().upper()
    if len(pdb_id) != 4 or not pdb_id[0].isdigit() or not pdb_id.isalnum():
        raise ValueError('Not a PDB ID: %r' % pdb_id)
    return pdb_id


def _looks_like_divided(path: Path) -> bool:
    """ A divided directory holds two-character subdirectories, such as ub/ for 1ubq. """

    if not path.is_dir():
        return False
    try:
        with os.scandir(path) as entries:
            for count, entry in enumerate(entries):
                if len(entry.name) == 2 and entry.is_dir():
                    return True
                if count > 50:
                    break
    except OSError:
        return False
    return False


class Archive:
    def __init__(self, settings: Settings):
        self.settings = settings
        self.root = settings.archive
        self.mmcif_dir = next((self.root / sub for sub in _MMCIF_SUBPATHS if _looks_like_divided(self.root / sub)),
                              None)
        if self.mmcif_dir is None:
            raise ArchiveError('No divided mmCIF directory found under %s (looked for %s). Set PDB_ARCHIVE to '
                               'your wwPDB mirror.' % (self.root, ', '.join(s or '.' for s in _MMCIF_SUBPATHS)))

    def entry_path(self, pdb_id: str) -> Optional[Path]:
        """ The mmCIF file of an entry, or None if the archive doesn't have it. """

        lower = pdb_id.lower()
        path = self.mmcif_dir / lower[1:3] / ('%s.cif.gz' % lower)
        return path if path.exists() else None

    def all_entry_ids(self) -> list[str]:
        """ Every entry in the archive (TODO.md: A). For "process the whole PDB": list the divided
        directory (about 230,000 files; fine on local storage). """
        raise NotImplementedError

    def relative(self, path: Path) -> str:
        try:
            return path.relative_to(self.root).as_posix()
        except ValueError:
            return str(path)

    def ccd_path(self) -> Path:
        """ The Chemical Component Dictionary (components.cif.gz), which mkdssp needs. """

        if self.settings.ccd:
            path = Path(self.settings.ccd)
            if not path.exists():
                raise ArchiveError('REBOXITORY_CCD is set to %s, which does not exist.' % path)
            return path
        for sub in _CCD_SUBPATHS:
            if (self.root / sub).exists():
                return self.root / sub
        raise ArchiveError('No components.cif.gz found under %s. Set REBOXITORY_CCD to its path.' % self.root)

