""" NMR distance restraints (stages/restraints.py): finding the files, mapping atoms, expanding
pseudo-atoms, distances in every model, and the restraint file in the work cache key. """

import gzip
import json
import os
import shutil
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace

import gemmi
import numpy as np
import pyarrow.parquet as pq
import pytest

from reboxitory import stages, structure
from reboxitory.archive import Archive
from reboxitory.config import Settings
from reboxitory.ingest import entry_work_dir, process_entries
from reboxitory.stages import restraints

DATA = Path(__file__).parent / 'data'
NMR_DATA = DATA / 'h-restraints' / '1l2y_nmr-data.str.gz'
V2 = DATA / 'h-restraints' / '1l2y_mr.str.gz'


@pytest.fixture(scope='module')
def block():
    return gemmi.cif.read(str(DATA / '1L2Y.cif.gz')).sole_block()


@pytest.fixture(scope='module')
def deposited(block):
    return restraints.deposited_structure(block)


def _atom(structure, model: int, seq: int, name: str) -> np.ndarray:
    for residue in structure[model - 1][0]:
        if residue.label_seq == seq:
            return np.array(residue[name][0].pos.tolist())
    raise KeyError((seq, name))


def _by_restraint(rows: list) -> dict:
    found = defaultdict(list)
    for row in rows:
        found[(row['list_id'], row['restraint_id'])].append(row)
    return found


def test_expand_atom():
    thr = ['H', 'HA', 'HB', 'HG1', 'HG21', 'HG22', 'HG23']
    ile = ['H', 'HA', 'HB', 'HG12', 'HG13', 'HG21', 'HG22', 'HG23', 'HD11', 'HD12', 'HD13']
    leu = ['H', 'HA', 'HB2', 'HB3', 'HG', 'HD11', 'HD12', 'HD13', 'HD21', 'HD22', 'HD23']
    expand = lambda name, names: restraints.expand_atom(name, set(names), names)
    assert expand('HA', thr) == ['HA']
    assert expand('MG', thr) == ['HG21', 'HG22', 'HG23']  # Thr's methyl, not its hydroxyl HG1
    assert expand('MG', ile) == ['HG21', 'HG22', 'HG23']  # not the CH2's HG12/HG13
    assert expand('MD', ile) == ['HD11', 'HD12', 'HD13']
    assert expand('MD1', leu) == ['HD11', 'HD12', 'HD13']
    assert expand('MD', leu) == []  # two methyls: ambiguous, unmapped
    assert expand('QQD', leu) == ['HD11', 'HD12', 'HD13', 'HD21', 'HD22', 'HD23']
    assert expand('QB', leu) == ['HB2', 'HB3']
    assert expand('MB', ['HA', 'HB1', 'HB2', 'HB3']) == ['HB1', 'HB2', 'HB3']
    assert expand('QD', ['HB2', 'HB3', 'HD1', 'HD2', 'HE1', 'HE2', 'HZ']) == ['HD1', 'HD2']
    assert expand('QH1', ['HE', 'HH11', 'HH12', 'HH21', 'HH22']) == ['HH11', 'HH12']
    assert expand('QR', ['HD1', 'HD2', 'HE1', 'HE2', 'HZ']) == []
    assert expand('HB2', ['HB3']) == []


def test_nmr_data_file(deposited):
    """ wwPDB's NMR data file: every atom maps, pseudo-atoms come expanded, and the distance in each
    model is the one between the deposited atoms. """

    out = restraints.restraint_rows('1L2Y', NMR_DATA, deposited)
    rows = out['distance_restraints']
    assert len(rows) == 229 and all(row['source'] == 'nmr_data' and row['coordinates'] == 'deposited' for row in rows)
    assert all(row['p1_atom'] and row['p2_atom'] and len(row['distances']) == 38 for row in rows)
    [listed] = out['restraint_lists']
    assert (listed['constraint_type'], listed['n_restraints'], listed['n_rows'], listed['n_unmapped']) == \
        ('NOE', 169, 229, 0)
    assert listed['file'] == 'h-restraints/1l2y_nmr-data.str.gz' and listed['error'] is None

    first = rows[0]
    assert (first['restraint_id'], first['p1_label_asym_id'], first['p1_label_seq_id'], first['p1_comp_id'],
            first['p1_atom'], first['p2_label_seq_id'], first['p2_atom'], first['lower'], first['upper']) == \
        (1, 'A', 1, 'ASN', 'HA', 2, 'H', 2.5, 3.5)
    assert first['p1_auth_asym_id'] == 'A' and first['p1_auth_seq_id'] == 1 and first['p2_auth_atom'] == 'HN'
    for model in (1, 38):
        expected = np.linalg.norm(_atom(deposited, model, 1, 'HA') - _atom(deposited, model, 2, 'H'))
        assert first['distances'][model - 1] == pytest.approx(expected, abs=1e-3)
    assert first['d_min'] <= first['d_mean'] <= first['d_max']
    assert first['d_min'] == pytest.approx(min(first['distances']), abs=1e-3)

    # HB* of Asn 1, as the depositor wrote it: two alternatives
    second = [row for row in rows if row['restraint_id'] == 2]
    assert [(r['p1_atom'], r['p1_auth_atom'], r['logic_code'], r['member_id']) for r in second] == \
        [('HB2', 'HB*', 'OR', 1), ('HB3', 'HB*', 'OR', 2)]

    # The deposited ensemble satisfies its restraints: the r^-6 sum over each restraint's
    #  alternatives is within the upper bound (+0.5 Å) in nearly every model
    violated = 0
    for members in _by_restraint(rows).values():
        d = np.array([m['distances'] for m in members], dtype=float)
        effective = (d ** -6).sum(axis=0) ** (-1 / 6)
        violated += int((effective > members[0]['upper'] + 0.5).sum())
    assert violated < 0.01 * 169 * 38


def test_v2_file_pseudo_atoms(deposited):
    """ The older remediated file keeps methyl pseudo-atoms; expanded, it gives the same restraints. """

    v2 = restraints.restraint_rows('1L2Y', V2, deposited)['distance_restraints']
    data = restraints.restraint_rows('1L2Y', NMR_DATA, deposited)['distance_restraints']
    assert all(row['source'] == 'nmr_restraints_v2' and row['p1_atom'] and row['p2_atom'] for row in v2)
    assert len(_by_restraint(v2)) == len(_by_restraint(data)) == 169
    # The same atom pairs (in either order) and bounds
    pairs = lambda rows: sorted((*sorted([(r['p1_label_seq_id'], r['p1_atom']), (r['p2_label_seq_id'], r['p2_atom'])]),
                                 r['upper']) for r in rows)
    assert pairs(v2) == pairs(data)

    # Ile 4's HD1 methyl (MD in the file): one file row, three atom pairs sharing member_id
    methyl = [r for r in v2 if r['p2_atom_id'] == 'MD' and r['p2_comp_id'] == 'ILE']
    assert methyl and {r['p2_atom'] for r in methyl} == {'HD11', 'HD12', 'HD13'}
    first = [r for r in methyl if (r['restraint_id'], r['list_id']) == (methyl[0]['restraint_id'], methyl[0]['list_id'])]
    assert len({r['member_id'] for r in first}) == 1 and len(first) == 3
    assert first[0]['p2_auth_atom'] == 'HD1*'


def test_unmapped_and_unreadable(tmp_path, deposited):
    # A structure without residue 20 (Ser): restraints to it are kept, unmapped, without distances
    trimmed = deposited.clone()
    for model in trimmed:
        del model[0][19]
    rows = restraints.restraint_rows('1L2Y', NMR_DATA, trimmed)['distance_restraints']
    unmapped = [r for r in rows if r['p1_label_seq_id'] == 20 or r['p2_label_seq_id'] == 20]
    assert unmapped and all(r['distances'] is None and r['d_min'] is None for r in unmapped)
    assert all((r['p1_atom'] is None) == (r['p1_label_seq_id'] == 20) for r in unmapped)
    assert all(r['p1_comp_id'] for r in unmapped)

    broken = tmp_path / 'xx' / '1xxx_nmr-data.str.gz'
    broken.parent.mkdir()
    with gzip.open(broken, 'wt') as out:
        out.write('data_x\nsave_oops\n_Entry.ID 1\n')  # never closed
    out = restraints.restraint_rows('1XXX', broken, deposited)
    assert out['distance_restraints'] == [] and out['restraint_lists'][0]['list_id'] is None
    assert out['restraint_lists'][0]['error'].startswith('Cannot read the file')

    empty = tmp_path / 'xx' / '1xxy_mr.str.gz'
    with gzip.open(empty, 'wt') as out:
        out.write('data_x\nsave_entry_information\n_Entry.Sf_category entry_information\n_Entry.ID 1\nsave_\n')
    out = restraints.restraint_rows('1XXY', empty, deposited)
    assert out['restraint_lists'][0]['error'] == 'No distance restraints in the file'
    assert out['restraint_lists'][0]['source'] == 'nmr_restraints_v2'


def test_run_without_deposited_hydrogens(deposited):
    """ An entry deposited without hydrogens is measured with Reduce's (the stage's EntryData). """

    data = SimpleNamespace(pdb_id='1L2Y', sources={'restraints': [NMR_DATA]}, built=False, structure=deposited,
                           file=SimpleNamespace(deposited_hydrogens={}, block=None))
    rows = restraints.run(data)['distance_restraints']
    assert len(rows) == 229 and {r['coordinates'] for r in rows} == {'reduce'}
    assert restraints.run(SimpleNamespace(sources={}))['distance_restraints'] == []


def _archive(root: Path) -> Path:
    divided = root / 'archive' / 'pub' / 'pdb' / 'data' / 'structures' / 'divided'
    (divided / 'mmCIF' / 'l2').mkdir(parents=True)
    shutil.copy(DATA / '1L2Y.cif.gz', divided / 'mmCIF' / 'l2' / '1l2y.cif.gz')
    return divided


def test_sources(tmp_path):
    divided = _archive(tmp_path)
    archive = Archive(Settings(data_dir=tmp_path / 'data', archive=tmp_path / 'archive'))
    assert restraints.sources(archive, '1L2Y') == []
    (divided / 'nmr_restraints_v2' / 'l2').mkdir(parents=True)
    shutil.copy(V2, divided / 'nmr_restraints_v2' / 'l2' / '1l2y_mr.str.gz')
    assert restraints.sources(archive, '1L2Y') == [divided / 'nmr_restraints_v2' / 'l2' / '1l2y_mr.str.gz']
    (divided / 'nmr_data' / 'l2').mkdir(parents=True)
    shutil.copy(NMR_DATA, divided / 'nmr_data' / 'l2' / '1l2y_nmr-data.str.gz')
    assert restraints.sources(archive, '1l2y') == [divided / 'nmr_data' / 'l2' / '1l2y_nmr-data.str.gz']

    # Directories set elsewhere (absolute, or relative to the archive root)
    elsewhere = tmp_path / 'restraints' / 'l2'
    elsewhere.mkdir(parents=True)
    shutil.copy(NMR_DATA, elsewhere / '1l2y_nmr-data.str.gz')
    settings = Settings(data_dir=tmp_path / 'data', archive=tmp_path / 'archive', nmr_data=str(elsewhere.parent),
                        nmr_restraints_v2='nowhere')
    assert restraints.sources(Archive(settings), '1L2Y') == [elsewhere / '1l2y_nmr-data.str.gz']


def test_process_entry_with_sources():
    rows = structure.process_entry('1L2Y', DATA / '1L2Y.cif.gz', None, None,
                                   sources={'restraints': [NMR_DATA]})
    assert len(rows['distance_restraints']) == 229 and len(rows['restraint_lists']) == 1
    assert structure.process_entry('1L2Y', DATA / '1L2Y.cif.gz', None, None)['distance_restraints'] == []


def test_restraint_file_in_cache_key(tmp_path):
    """ The ingest finds the restraint file, and a new or changed one has the entry processed again. """

    divided = _archive(tmp_path)
    settings = Settings(data_dir=tmp_path / 'data', archive=tmp_path / 'archive', workers=1)
    first = process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)['1L2Y']
    assert first['status'] == 'ok'
    work = entry_work_dir(settings, '1L2Y')
    key = lambda: json.loads((work / 'entry.json').read_text())['cache_key']
    # Without restraint files the key is as before
    assert 'extra_sources' not in key()
    assert pq.read_table(work / 'distance_restraints.parquet').num_rows == 0

    (divided / 'nmr_restraints_v2' / 'l2').mkdir(parents=True)
    v2 = divided / 'nmr_restraints_v2' / 'l2' / '1l2y_mr.str.gz'
    shutil.copy(V2, v2)
    process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)
    [extra] = key()['extra_sources']['restraints']
    assert extra['file'] == 'pub/pdb/data/structures/divided/nmr_restraints_v2/l2/1l2y_mr.str.gz'
    assert pq.read_table(work / 'distance_restraints.parquet').column('source').to_pylist()[0] == 'nmr_restraints_v2'

    # Unchanged: reused
    (work / 'distance_restraints.parquet').rename(work / 'kept.parquet')
    process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)
    assert not (work / 'distance_restraints.parquet').exists()
    (work / 'kept.parquet').rename(work / 'distance_restraints.parquet')

    # A changed file (its time) is picked up
    os.utime(v2, (v2.stat().st_atime, v2.stat().st_mtime + 100))
    process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)
    assert key()['extra_sources']['restraints'][0]['mtime'] == int(v2.stat().st_mtime)

    # An nmr_data file appearing is preferred, and picked up
    (divided / 'nmr_data' / 'l2').mkdir(parents=True)
    shutil.copy(NMR_DATA, divided / 'nmr_data' / 'l2' / '1l2y_nmr-data.str.gz')
    process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)
    assert pq.read_table(work / 'distance_restraints.parquet').column('source').to_pylist()[0] == 'nmr_data'
    assert pq.read_table(work / 'distance_restraints.parquet').num_rows == 229


def test_stage_registered():
    assert restraints.STAGE in stages.entry_stages()
    assert restraints.STAGE.sources is restraints.sources


def test_duplicate_loops_in_the_statistics_saveframe():
    """ 1AFO's v2 file (like 1AJY's, 1AMB's, ...) has two _Constraint_file loops in its
    constraint_statistics saveframe, which pynmrstar refuses: that saveframe is dropped. """

    path = DATA / 'h-restraints' / '1afo_mr.str.gz'
    with gzip.open(path, 'rt') as handle:
        text = handle.read()
    with pytest.raises(Exception, match='two loops with the same category'):
        restraints.pynmrstar.Entry.from_string(text)
    entry = restraints.read_star(path)
    framecodes = [frame.name for frame in entry.frame_list]
    assert 'constraint_statistics' not in framecodes and 'CNS/XPLOR_distance_constraints_2' in framecodes
    lists = [info for info in restraints.distance_lists(entry) if info['rows']]
    assert lists
