""" Finding entries and the Chemical Component Dictionary in a wwPDB FTP tree mirror. """

import logging
import os
import shutil
import tempfile
import urllib.request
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
        self.download_dir = settings.cache_dir / 'mmCIF'
        if self.mmcif_dir is None and not settings.download_missing:
            raise ArchiveError('No divided mmCIF directory found under %s (looked for %s). Mount the wwPDB '
                               'archive there, or set REBOXITORY_DOWNLOAD_MISSING=1 to download entries.'
                               % (self.root, ', '.join(s or '.' for s in _MMCIF_SUBPATHS)))

    def entry_path(self, pdb_id: str) -> Optional[Path]:
        """ The mmCIF file of an entry, downloading it when allowed; None if there is none. """

        lower = pdb_id.lower()
        relative = Path(lower[1:3]) / ('%s.cif.gz' % lower)
        if self.mmcif_dir is not None:
            path = self.mmcif_dir / relative
            if path.exists():
                return path
        if not self.settings.download_missing:
            return None
        path = self.download_dir / relative
        if not path.exists():
            url = '%s/structures/divided/mmCIF/%s' % (self.settings.download_base, relative.as_posix())
            try:
                _download(url, path)
            except OSError as error:
                logger.warning('Could not download %s: %s', url, error)
                return None
        return path

    def relative(self, path: Path) -> str:
        for base in (self.root, self.settings.cache_dir):
            try:
                return path.relative_to(base).as_posix()
            except ValueError:
                continue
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
        if self.settings.download_missing:
            path = self.settings.cache_dir / 'components.cif.gz'
            if not path.exists():
                _download('%s/monomers/components.cif.gz' % self.settings.download_base, path)
            return path
        raise ArchiveError('No components.cif.gz found under %s. Set REBOXITORY_CCD to its path.' % self.root)


def _download(url: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers={'User-Agent': 'reboxitory'})
    with urllib.request.urlopen(request, timeout=120) as response, \
            tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        shutil.copyfileobj(response, handle)
    os.replace(handle.name, path)
