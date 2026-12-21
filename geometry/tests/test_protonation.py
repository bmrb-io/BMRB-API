""" Protonation states, deposited and Reduce's (reboxitory/stages/protonation.py). """

import collections

import pytest

from fake_reduce import DATA, FB9, process
from reboxitory.config import Settings
from reboxitory.hydrogens import reduce_version
from reboxitory.stages import protonation
from reboxitory.stages.protonation import state


def _rows(monkeypatch, path, **kwargs):
    return process(monkeypatch, path, protonation.STAGE, **kwargs)['protonation']


def test_states():
    assert state('HIS_RING', {'ND1': 1, 'NE2': 0}, 'HIS') == 'HID'
    assert state('HIS_RING', {'ND1': 0, 'NE2': 1}, 'HIS') == 'HIE'
    assert state('HIS_RING', {'ND1': 1, 'NE2': 1}, 'HIS') == 'HIP'
    assert state('HIS_RING', {'ND1': 0, 'NE2': 0}, 'HIS') == 'none'
    assert state('LYS_AMINE', {'NZ': 3}, 'LYS') == 'protonated'
    assert state('LYS_AMINE', {'NZ': 2}, 'LYS') == 'unprotonated'
    assert state('LYS_AMINE', {'NZ': 1}, 'LYS') == 'other'
    assert state('ASP_CARBOXYL', {'OD1': 0, 'OD2': 1}, 'ASP') == 'protonated'
    assert state('ARG_GUANIDINIUM', {'NE': 1, 'NH1': 2, 'NH2': 1}, 'ARG') == 'unprotonated'
    assert state('N_TERM', {'N': 2}, 'PRO') == 'protonated'
    assert state('N_TERM', {'N': 2}, 'ALA') == 'unprotonated'
    assert state('C_TERM', {'OXT': 0}, 'SER') == 'unprotonated'


def test_his_tautomer_across_models(monkeypatch):
    """ 1FB9 (salmon calcitonin, 10 models): His17 has HD1 in every model and HE2 only in one. """

    rows = _rows(monkeypatch, FB9)
    his = {r['model']: r for r in rows if r['group_name'] == 'HIS_RING'}
    assert len(his) == 10
    assert collections.Counter(r['deposited_state'] for r in his.values()) == {'HID': 9, 'HIP': 1}
    hip = next(r for r in his.values() if r['deposited_state'] == 'HIP')
    assert hip['deposited_hydrogens'] == ['HD1', 'HE2']
    assert all(r['reduce_hydrogens'] is None and r['reduce_state'] is None for r in rows)

    by_group = collections.defaultdict(set)
    for row in rows:
        by_group[(row['label_seq_id'], row['group_name'])].add(row['deposited_state'])
    # The N terminus is a modified Cys (CSU) with H1-H3; the C terminus is an NH2 cap, so no C_TERM;
    #  Glu15 has no HE2
    assert by_group[(1, 'N_TERM')] == {'protonated'}
    assert by_group[(15, 'GLU_CARBOXYL')] == {'unprotonated'}
    assert by_group[(11, 'LYS_AMINE')] == {'protonated'} and by_group[(22, 'TYR_HYDROXYL')] == {'protonated'}
    assert by_group[(24, 'ARG_GUANIDINIUM')] == {'protonated'}
    assert not any(group == 'C_TERM' for _, group in by_group)


def test_trp_cage(monkeypatch):
    rows = _rows(monkeypatch, DATA / '1L2Y.cif.gz')
    groups = collections.Counter((r['label_seq_id'], r['group_name'], r['deposited_state']) for r in rows)
    assert groups == {(1, 'N_TERM', 'protonated'): 38, (3, 'TYR_HYDROXYL', 'protonated'): 38,
                      (8, 'LYS_AMINE', 'protonated'): 38, (9, 'ASP_CARBOXYL', 'unprotonated'): 38,
                      (16, 'ARG_GUANIDINIUM', 'protonated'): 38, (20, 'C_TERM', 'unprotonated'): 38}
    asp = next(r for r in rows if r['group_name'] == 'ASP_CARBOXYL')
    assert asp['deposited_hydrogens'] == []


def test_nothing_to_report(monkeypatch):
    """ X-ray without deposited hydrogens and without Reduce: no rows. """

    assert _rows(monkeypatch, DATA / '1UBQ.cif.gz') == []


def test_reduce_hydrogens_by_geometry(monkeypatch):
    """ With the deposited hydrogens standing in for Reduce's, Reduce's states, read from geometry,
    are the deposited ones, read from names. """

    rows = _rows(monkeypatch, FB9, reduce=True)
    assert rows and all(r['reduce_state'] == r['deposited_state'] for r in rows)
    assert all(sorted(r['reduce_hydrogens']) == sorted(r['deposited_hydrogens']) for r in rows)


def test_reduce():
    """ With Reduce itself: skipped without it. """

    settings = Settings()
    if reduce_version(settings.reduce) is None:
        pytest.skip('Reduce is not available')
    from reboxitory import structure
    reduce = structure.ReduceSettings(settings.reduce, settings.reduce_het_dict or None, settings.reduce_timeout)
    rows = structure.process_entry('1UBQ', DATA / '1UBQ.cif.gz', None, None, reduce)['protonation']
    states = {(r['label_seq_id'], r['group_name']): r['reduce_state'] for r in rows}
    assert states[(68, 'HIS_RING')] in ('HID', 'HIE', 'HIP')
    assert {s for (_, group), s in states.items() if group == 'LYS_AMINE'} == {'protonated'}
    assert all(r['deposited_state'] is None for r in rows)
