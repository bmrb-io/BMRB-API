""" The whole PDB: listing the archive, obsolete entries, entries too large for Reduce, and worker
processes that die. """

import gzip
import json
import os
import shutil
from pathlib import Path

import gemmi
import pytest

from reboxitory import structure
from reboxitory.archive import Archive
from reboxitory.config import Settings
from reboxitory.hydrogens import ReduceLimitError, _pdb_input
from reboxitory.ingest import _process, process_entries, run_jobs

DATA = Path(__file__).parent / 'data'
DIVIDED = Path('pub/pdb/data/structures/divided/mmCIF')
OBSOLETE = Path('pub/pdb/data/structures/obsolete/mmCIF')


def _archive(root: Path, ids: list[str], obsolete: list[str] = ()) -> Settings:
    for directory, names in ((DIVIDED, ids), (OBSOLETE, obsolete)):
        for pdb_id in names:
            source = DATA / ('%s.cif.gz' % pdb_id)
            target = root / 'archive' / directory / pdb_id[1:3].lower() / ('%s.cif.gz' % pdb_id.lower())
            target.parent.mkdir(parents=True, exist_ok=True)
            if source.exists():
                shutil.copy(source, target)
            else:
                target.write_bytes(gzip.compress(b'data_x\n'))
    return Settings(data_dir=root / 'data', archive=root / 'archive')


def test_all_entry_ids(tmp_path):
    settings = _archive(tmp_path, ['1UBQ', '4HHB', '1L2Y', '1ABC'])
    divided = settings.archive / DIVIDED
    # Not entries: other files, and files in the divided directory itself
    (divided / 'ub' / 'README').write_text('x')
    (divided / 'ub' / 'pdb_00001ubq.cif.gz').write_text('x')
    (divided / '1ubq.cif.gz').write_text('x')
    assert Archive(settings).all_entry_ids() == ['1ABC', '1L2Y', '1UBQ', '4HHB']


def test_obsolete_entries_leave_the_release(tmp_path):
    """ An entry processed once and then obsoleted is not processed from its old work cache again. """

    settings = _archive(tmp_path, ['1UBQ', '1L2Y'])
    first = process_entries(settings, ['1UBQ', '1L2Y'], use_dssp=False, use_reduce=False)
    assert first['1L2Y']['status'] == 'ok'

    # The mirror moves 1L2Y to obsolete/
    moved = settings.archive / OBSOLETE / 'l2' / '1l2y.cif.gz'
    moved.parent.mkdir(parents=True)
    os.replace(settings.archive / DIVIDED / 'l2' / '1l2y.cif.gz', moved)
    assert Archive(settings).all_entry_ids() == ['1UBQ']
    # Still listed in a set: an error, whatever the work cache holds
    again = process_entries(settings, ['1UBQ', '1L2Y'], use_dssp=False, use_reduce=False)
    assert again['1L2Y']['status'] == 'error'
    assert again['1L2Y']['error'] == 'Not found in the archive (obsolete: it is in the archive\'s obsolete directory)'
    assert again['1UBQ']['processed_at'] == first['1UBQ']['processed_at']
    assert 'cache_key' not in again['1UBQ']


def test_too_many_chains_for_pdb_format():
    """ gemmi runs out of 1- and 2-character chain names beyond 62 + 62 * 62 = 3,906 chains (checked with
    gemmi 0.7.5; it takes ~25 s there, so the test fakes it). """

    class Copy:
        def __init__(self):
            self.chains = [gemmi.Chain('C%d' % i) for i in range(3907)]

        def remove_hydrogens(self):
            pass

        def __getitem__(self, index):
            return self.chains

        def shorten_chain_names(self):
            raise RuntimeError('run out of 1- and 2-letter chain names')

    class Structure:
        def clone(self):
            return Copy()

    with pytest.raises(ReduceLimitError, match='3907 chains do not fit PDB format'):
        _pdb_input(Structure())


def test_too_large_for_reduce_falls_back(tmp_path, monkeypatch):
    real = structure.process_entry

    def process_entry(pdb_id, path, mkdssp, dssp_dir, reduce=None):
        if reduce is not None:
            raise ReduceLimitError('Reduce took longer than 900 seconds')
        return real(pdb_id, path, mkdssp, dssp_dir, None)

    monkeypatch.setattr(structure, 'process_entry', process_entry)
    work = tmp_path / 'work'
    reduce = {'reduce': 'reduce', 'het_dict': None, 'timeout': 900.0}
    entry = _process(('1UBQ', str(DATA / '1UBQ.cif.gz'), '1ubq.cif.gz', str(work), None, None, reduce,
                      {'source_mtime': 0}))
    assert entry['status'] == 'ok' and entry['hydrogens'] == 'built'
    assert entry['error'] == 'Hydrogens placed without Reduce: Reduce took longer than 900 seconds'
    assert json.loads((work / 'entry.json').read_text())['hydrogens'] == 'built'


def _die_on_bad(job):
    """ A worker job (run_jobs) that kills its process for entries named BAD*. """

    if job[0].startswith('BAD'):
        os._exit(9)
    return {'pdb_id': job[0], 'status': 'ok'}


def test_a_dying_worker_fails_only_its_entry(tmp_path):
    jobs = [('%04d' % i if i != 7 else 'BAD1', 'src', 'rel', str(tmp_path / str(i)), None, None, None,
             {'source_mtime': 0}) for i in range(30)]
    reported = []
    run_jobs(jobs, 3, reported.append, function=_die_on_bad)
    by_id = {entry['pdb_id']: entry for entry in reported}
    assert len(reported) == len(by_id) == 30
    assert by_id['BAD1']['status'] == 'error' and 'worker process died' in by_id['BAD1']['error']
    assert all(entry['status'] == 'ok' for pdb_id, entry in by_id.items() if pdb_id != 'BAD1')
    assert json.loads((tmp_path / '7' / 'entry.json').read_text())['status'] == 'error'
