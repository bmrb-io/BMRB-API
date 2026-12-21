""" Chain sets: the PISCES non-redundant list, and plain lists of PDB IDs. """

import logging
import os
import re
import tempfile
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from reboxitory.archive import normalize_pdb_id

logger = logging.getLogger(__name__)

PISCES_DOWNLOAD = 'https://dunbrack.fccc.edu/pisces/download/'
DEFAULT_PISCES_PATTERN = 'cullpdb_pc25.0_res0.0-2.0_len40-10000_R0.25_Xray'


@dataclass
class SetChain:
    set_name: str
    pdb_id: str
    auth_asym_id: Optional[str]  # None: every protein chain of the entry
    source: str
    length: Optional[int] = None
    method: Optional[str] = None
    resolution: Optional[float] = None
    r_factor: Optional[float] = None
    r_free: Optional[float] = None


def _number(text: str, kind=float):
    try:
        return kind(text)
    except ValueError:
        return None


def parse_pisces(text: str, source: str, set_name: str = 'pisces') -> list[SetChain]:
    """ A PISCES chain list: a header line, then "PDBchain len method resol rfac freerfac", where
    PDBchain is the PDB ID followed by the author chain ID (which can be several characters). """

    chains = []
    for line in text.splitlines():
        fields = line.split()
        if not fields or fields[0] == 'PDBchain' or len(fields[0]) < 5:
            continue
        code = fields[0]
        chains.append(SetChain(
            set_name=set_name, pdb_id=normalize_pdb_id(code[:4]), auth_asym_id=code[4:], source=source,
            length=_number(fields[1], int) if len(fields) > 1 else None,
            method=fields[2] if len(fields) > 2 else None,
            resolution=_number(fields[3]) if len(fields) > 3 else None,
            r_factor=_number(fields[4]) if len(fields) > 4 else None,
            r_free=_number(fields[5]) if len(fields) > 5 else None))
    if not chains:
        raise ValueError('No chains found in the PISCES list %s.' % source)
    return chains


def parse_id_list(text: str, source: str, set_name: str) -> list[SetChain]:
    """ One entry per line: "1ABC" (every protein chain) or "1ABC A" / "1ABC_A" (one chain). """

    chains = []
    for line in text.splitlines():
        line = line.split('#', 1)[0].strip()
        if not line:
            continue
        parts = re.split(r'[\s_:,]+', line)
        chains.append(SetChain(set_name=set_name, pdb_id=normalize_pdb_id(parts[0]),
                               auth_asym_id=parts[1] if len(parts) > 1 and parts[1] else None, source=source))
    return chains


def _fetch(url: str) -> str:
    request = urllib.request.Request(url, headers={'User-Agent': 'reboxitory'})
    with urllib.request.urlopen(request, timeout=600) as response:
        return response.read().decode('utf-8', 'replace')


def read_source(source: str) -> tuple[str, str]:
    """ The text of a file or URL, and a name for it. Nothing is written. """

    if source.startswith(('http://', 'https://')):
        # The name is used as a file name (the release keeps a copy of every set list): the URL's last part
        name = re.sub(r'[^A-Za-z0-9._-]', '_', source.split('?', 1)[0].rstrip('/').rsplit('/', 1)[-1])
        return _fetch(source), name or 'ids'
    path = Path(source)
    return path.read_text(), path.name


def _date(name: str) -> str:
    """ The date in a PISCES list name (..._d2026_11_11_chains9228), for sorting. """

    match = re.search(r'_d(\d{4}_\d{2}_\d{2})', name)
    return match.group(1) if match else ''


def _is_list(name: str, pattern: str) -> bool:
    return name.startswith(pattern) and not name.endswith('.fasta') and _date(name) != ''


def latest_pisces_url(pattern: str = DEFAULT_PISCES_PATTERN) -> str:
    """ The newest precompiled PISCES list whose name starts with `pattern`. """

    index = _fetch(PISCES_DOWNLOAD)
    names = [name for name in set(re.findall(r'href="(%s[^"/]*)"' % re.escape(pattern), index))
             if _is_list(name, pattern)]
    if not names:
        raise ValueError('No PISCES list matching %s at %s.' % (pattern, PISCES_DOWNLOAD))
    return PISCES_DOWNLOAD + max(names, key=_date)


def _download(url: str, target: Path) -> None:
    """ Writes url to target, atomically. The only place the ingest writes a download. """

    handle = None
    try:
        target.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile('w', dir=target.parent, prefix='.download-', delete=False) as handle:
            handle.write(_fetch(url))
    except PermissionError as error:
        raise PermissionError('Cannot write the PISCES list to %s (%s). Make REBOXITORY_PISCES_DIR writable.'
                              % (target.parent, error.strerror))
    except BaseException:
        # A download that failed part-way leaves nothing behind
        if handle is not None and os.path.exists(handle.name):
            os.unlink(handle.name)
        raise
    # Temporary files are created readable by their owner only
    os.chmod(handle.name, 0o644)
    os.replace(handle.name, target)


def resolve_pisces(source: str, pisces_dir: Path, pattern: str = DEFAULT_PISCES_PATTERN) -> Path:
    """ The local file of a PISCES list. `source` is a file path, a URL, or "latest" (the newest list
    whose name starts with `pattern`). Lists are downloaded into pisces_dir, and nowhere else; one
    already there is used as it is. If the PISCES site can't be reached, "latest" falls back to the
    newest matching list already in pisces_dir. """

    if source == 'latest':
        try:
            url = latest_pisces_url(pattern)
        except (OSError, ValueError) as error:
            local = [p for p in pisces_dir.glob(pattern + '*') if _is_list(p.name, pattern)] \
                if pisces_dir.is_dir() else []
            if not local:
                raise RuntimeError('Could not find the latest PISCES list (%s), and %s holds no list matching %s.'
                                   % (error, pisces_dir, pattern))
            newest = max(local, key=lambda p: _date(p.name))
            logger.warning('Could not reach PISCES (%s); using %s', error, newest)
            return newest
    elif source.startswith(('http://', 'https://')):
        url = source
    else:
        return Path(source)

    target = pisces_dir / url.rstrip('/').rsplit('/', 1)[-1]
    if target.exists():
        logger.info('PISCES list %s is already in %s', target.name, pisces_dir)
    else:
        logger.info('Downloading %s to %s', url, pisces_dir)
        _download(url, target)
    return target
