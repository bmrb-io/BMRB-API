""" Secondary structure from mkdssp (DSSP 4, https://github.com/PDB-REDO/dssp).

mkdssp needs the PDB Chemical Component Dictionary, uncompressed, in the directory LIBCIFPP_DATA_DIR
names, along with the mmCIF dictionaries libcifpp ships with. prepare_data_dir() sets that
directory up once per ingest, before the workers start.
"""

import gzip
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Optional

import gemmi

DSSP_TIMEOUT = 300  # seconds


class DsspError(Exception):
    pass


def prepare_data_dir(ccd: Path, libcifpp_share: Path, data_dir: Path) -> Path:
    """ A LIBCIFPP_DATA_DIR with the dictionaries and an uncompressed components.cif that is as new as `ccd`. """

    data_dir.mkdir(parents=True, exist_ok=True)
    if libcifpp_share.is_dir():
        for dictionary in libcifpp_share.glob('*.dic'):
            link = data_dir / dictionary.name
            if link.is_symlink() and not link.exists():
                link.unlink()  # left dangling by an image whose libcifpp moved
            if not link.exists():
                link.symlink_to(dictionary)

    target = data_dir / 'components.cif'
    if not target.exists() or target.stat().st_mtime < ccd.stat().st_mtime:
        with tempfile.NamedTemporaryFile(dir=data_dir, delete=False) as handle:
            opener = gzip.open if ccd.suffix == '.gz' else open
            with opener(ccd, 'rb') as source:
                shutil.copyfileobj(source, handle, length=1 << 22)
        os.replace(handle.name, target)
        os.utime(target, (ccd.stat().st_atime, ccd.stat().st_mtime))
    return data_dir


def run_dssp(structure: gemmi.Structure, mkdssp: str, data_dir: Optional[Path]) -> dict[tuple[str, int], str]:
    """ DSSP codes keyed by (label_asym_id, label_seq_id). `structure` should hold one model, with
    the protein chains only. """

    env = dict(os.environ)
    if data_dir is not None:
        env['LIBCIFPP_DATA_DIR'] = str(data_dir)
    with tempfile.TemporaryDirectory(prefix='reboxitory-dssp-') as work:
        source, output = Path(work) / 'in.cif', Path(work) / 'out.cif'
        structure.make_mmcif_document().write_file(str(source))
        try:
            process = subprocess.run([mkdssp, '--output-format', 'mmcif', '--quiet', str(source), str(output)],
                                     env=env, capture_output=True, text=True, timeout=DSSP_TIMEOUT)
        except FileNotFoundError:
            raise DsspError('mkdssp not found (%s)' % mkdssp)
        except subprocess.TimeoutExpired:
            raise DsspError('mkdssp took longer than %d s' % DSSP_TIMEOUT)
        if process.returncode != 0 or not output.exists():
            message = (process.stderr or process.stdout).strip().splitlines()
            raise DsspError('mkdssp failed: %s' % (' '.join(message)[:300] or 'exit code %d' % process.returncode))
        return parse_dssp_mmcif(output)


def parse_dssp_mmcif(path: Path) -> dict[tuple[str, int], str]:
    block = gemmi.cif.read(str(path)).sole_block()
    table = block.find('_dssp_struct_summary.', ['label_asym_id', 'label_seq_id', 'secondary_structure'])
    codes = {}
    for row in table:
        code = row[2]
        codes[(row[0], int(row[1]))] = '-' if code in ('.', '?', '', ' ') else code
    return codes
