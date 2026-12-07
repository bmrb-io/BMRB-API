""" Chain sets: the PISCES non-redundant list, and plain lists of PDB IDs. """

import re
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from reboxitory.archive import normalize_pdb_id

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
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode('utf-8', 'replace')


def read_source(source: str) -> tuple[str, str]:
    """ The text of a file or URL, and a name for it. """

    if source.startswith(('http://', 'https://')):
        return _fetch(source), source
    path = Path(source)
    return path.read_text(), path.name


def latest_pisces_url(pattern: str = DEFAULT_PISCES_PATTERN) -> str:
    """ The newest precompiled PISCES list whose name starts with `pattern`. Names carry the date
    (..._d2026_11_11_chains9228), so the newest sorts last. """

    index = _fetch(PISCES_DOWNLOAD)
    names = sorted(set(re.findall(r'href="(%s[^"/]*)"' % re.escape(pattern), index)))
    names = [name for name in names if not name.endswith('.fasta') and '_d' in name]
    if not names:
        raise ValueError('No PISCES list matching %s at %s.' % (pattern, PISCES_DOWNLOAD))
    names.sort(key=lambda name: re.search(r'_d(\d{4}_\d{2}_\d{2})', name).group(1) if '_d' in name else '')
    return PISCES_DOWNLOAD + names[-1]
