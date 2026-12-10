""" Chi angles and rotamer bins (reboxitory/stages/sidechains.py). """

import collections
import gzip
import io
import warnings

import pytest
from Bio.PDB import MMCIFParser

from fake_reduce import DATA, FB9, Flip, process
from reboxitory.stages import sidechains


def _rows(monkeypatch, path, **kwargs):
    return process(monkeypatch, path, sidechains.STAGE, **kwargs)['sidechains']


def test_letters():
    assert [sidechains.letter(x) for x in (0, 60, 119.9, 120, 180, -180, -120.1, -120, -60, -0.1, 300)] == \
        ['p', 'p', 'p', 't', 't', 't', 't', 'm', 'm', 'm', 'm']
    assert sidechains.fold(100) == pytest.approx(-80) and sidechains.fold(-90) == pytest.approx(90)
    assert sidechains.fold(90) == 90 and sidechains.fold(-89) == -89
    assert sidechains.rotamer('LEU', [-65, 175]) == 'mt' and sidechains.rotamer('LEU', [-65, None]) is None
    assert sidechains.rotamer('PHE', [-65, 95]) == 'm' and sidechains.rotamer('PRO', [30, -35]) is None
    assert sidechains.rotamer('ARG', [62, 180, 65, 85, 0]) == 'ptp'


@pytest.mark.parametrize('name', ['1UBQ', '4HHB'])
def test_against_biopython(monkeypatch, name):
    """ The same angles as Biopython's internal coordinates (Bio/PDB/ic_data.py), folded where
    IUPAC Rule 2.3.2 says. """

    path = DATA / ('%s.cif.gz' % name)
    rows = _rows(monkeypatch, path)
    model = MMCIFParser(QUIET=True).get_structure(name, io.StringIO(gzip.open(path, 'rt').read()))[0]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for chain in model:
            chain.atom_to_internal_coordinates()
    expected = {(chain.id, residue.id[1]): [residue.internal_coord.get_angle('chi%d' % k) for k in range(1, 6)]
                for chain in model for residue in chain if residue.internal_coord is not None}
    compared = 0
    for row in rows:
        reference = expected[(row['auth_asym_id'], row['auth_seq_id'])]
        for k in range(5):
            mine, theirs = row['chi%d' % (k + 1)], reference[k]
            assert (mine is None) == (theirs is None), row
            if mine is None:
                continue
            if (row['comp_id'], k + 1) in sidechains.FOLDED:
                theirs = sidechains.fold(theirs)
                assert -90 < mine <= 90
            assert abs((mine - theirs + 180) % 360 - 180) < 1e-3
            compared += 1
    assert compared > 150


def test_every_model(monkeypatch):
    rows = _rows(monkeypatch, DATA / '1L2Y.cif.gz')
    assert {r['model'] for r in rows} == set(range(1, 39))
    # Trp-cage: Asn1, Leu2, Tyr3, Ile4, Gln5, Trp6, Leu7, Lys8, Asp9, Pro12, Ser13, Ser14, Arg16, Pro17-19, Ser20
    assert len(rows) == 38 * 17
    leu2 = collections.Counter(r['rotamer'] for r in rows if r['label_seq_id'] == 2)
    assert sum(leu2.values()) == 38 and all(len(name) == 2 for name in leu2)
    assert all(r['rotamer'] is None for r in rows if r['comp_id'] == 'PRO')
    assert all(r['reduce_flipped'] is None for r in rows)


def test_deposited_coordinates_and_flips(monkeypatch):
    """ With Reduce, the angles stay those of the deposited atoms even where Reduce moved them, and
    its decision is reported for model 1. """

    built = {(r['model'], r['label_seq_id']): r for r in _rows(monkeypatch, FB9)}

    def swap_asn3(structure):
        for model in structure:
            residue = next(r for r in model[0] if r.seqid.num == 3)
            od1, nd2 = residue['OD1'][0], residue['ND2'][0]
            od1.pos, nd2.pos = nd2.pos, od1.pos

    rows = _rows(monkeypatch, FB9, reduce=True, move=swap_asn3,
                 flips={('A', 3, ''): Flip(True, 'F', 'FLIP  amide'), ('A', 17, ''): Flip(False, 'K', '     no HE2')})
    for row in rows:
        before = built[(row['model'], row['label_seq_id'])]
        assert [row['chi%d' % k] for k in range(1, 6)] == [before['chi%d' % k] for k in range(1, 6)]
        if row['model'] == 1 and row['label_seq_id'] in (3, 17):
            assert row['reduce_flipped'] is (row['label_seq_id'] == 3)
        else:
            assert row['reduce_flipped'] is None
