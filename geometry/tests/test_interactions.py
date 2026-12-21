""" Interactions found by geometry (stages/interactions.py), and metal_coordination, on known cases:
ubiquitin's salt bridges, sheet H-bonds and water bridges (1UBQ), BPTI's disulfides (5PTI), the
iron of rubredoxin (1IRO), hemoglobin's heme irons (4HHB), a lactam crosslink (6OBW), and a
peptide bound covalently to His (8PAY). Without Reduce (as the tests run here), the hydrogens
are built; the Reduce test skips if Reduce is not installed. """

import collections
import functools
from pathlib import Path

import pytest

from reboxitory import structure
from reboxitory.config import Settings
from reboxitory.hydrogens import reduce_version
from reboxitory.stages import interactions

DATA = Path(__file__).parent / 'data'
BC = DATA / 'bc-interactions'
SYMMETRIC_KINDS = ('hbond', 'salt_bridge', 'covalent', 'disulfide', 'xh_pi', 'ch_pi', 'cation_pi')


def _path(pdb_id: str) -> Path:
    path = DATA / ('%s.cif.gz' % pdb_id)
    return path if path.exists() else BC / ('%s.cif.gz' % pdb_id)


def _process(pdb_id: str, reduce=None) -> tuple[dict, object]:
    """ The entry's rows with only this stage, and the EntryData it saw. """

    seen = {}

    def run(data):
        seen['data'] = data
        return interactions.run(data)

    stage = interactions.EntryStage(name='interactions', tables=interactions.TABLES, run=run, enabled=True)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(structure, 'entry_stages', lambda: [stage])
        return structure.process_entry(pdb_id, _path(pdb_id), None, None, reduce), seen['data']


@functools.lru_cache(maxsize=None)
def entry(pdb_id: str) -> dict:
    return _process(pdb_id)[0]


def rows(pdb_id: str, kind: str = None, **where) -> list[dict]:
    return [r for r in entry(pdb_id)['interactions']
            if (kind is None or r['kind'] == kind) and all(r[k] == v for k, v in where.items())]


def test_enabled_and_columns():
    assert interactions.STAGE.enabled
    names = [c[0] for c in interactions.TABLES['interactions']['columns']]
    for row in entry('4HHB')['interactions'][:50]:
        assert set(row) == set(names)
    names = [c[0] for c in interactions.TABLES['metal_coordination']['columns']]
    for row in entry('4HHB')['metal_coordination']:
        assert set(row) == set(names)


def test_salt_bridge():
    """ Ubiquitin's Lys27-Asp52 and Lys11-Glu34 salt bridges, listed from both sides. """

    lys27 = rows('1UBQ', 'salt_bridge', a_comp_id='LYS', a_label_seq_id=27, b_label_seq_id=52)
    assert len(lys27) == 1
    row = lys27[0]
    assert (row['a_atom'], row['a_role'], row['b_comp_id'], row['b_role'], row['mirror']) == \
        ('NZ', 'cation', 'ASP', 'anion', False)
    assert row['distance'] < 3.0 and row['group_distance'] < 3.5 and row['seq_sep'] == 25
    assert row['interchain'] is False
    mirror = rows('1UBQ', 'salt_bridge', a_label_seq_id=52, b_label_seq_id=27)
    assert len(mirror) == 1 and mirror[0]['mirror'] and mirror[0]['a_role'] == 'anion'
    assert mirror[0]['distance'] == pytest.approx(row['distance'])
    assert rows('1UBQ', 'salt_bridge', a_label_seq_id=11, b_label_seq_id=34)[0]['distance'] < 3.5


def test_mirror_listing():
    """ In a single-chain entry every protein-protein interaction is listed twice, once each way. """

    for pdb_id in ('1UBQ', '5PTI', '1L2Y'):
        protein = [r for r in entry(pdb_id)['interactions'] if r['kind'] in SYMMETRIC_KINDS and r['b_kind'] == 'protein'
                   and r['b_operator'] == r['a_operator']]
        counts = collections.Counter(r['mirror'] for r in protein)
        assert counts[True] == counts[False] > 0, pdb_id


def test_backbone_hbond():
    """ A sheet H-bond of ubiquitin: Val5 N-H to Ile13 O, with the built H. """

    found = rows('1UBQ', 'hbond', a_label_seq_id=5, a_atom='N', b_label_seq_id=13, b_atom='O')
    assert len(found) == 1
    row = found[0]
    assert (row['a_role'], row['a_h_atom'], row['b_role'], row['a_ambiguity'], row['mirror']) == \
        ('donor', 'H', 'acceptor', None, False)
    assert row['distance'] < 3.0 and row['h_distance'] < 2.0 and row['angle'] > 150
    assert row['donor_angle'] > 100 and row['acceptor_angle'] > 140
    # Never between the N of one residue and the O of the one before (two bonds apart)
    for r in rows('1UBQ', 'hbond', a_atom='N', b_atom='O'):
        assert r['seq_sep'] != -1


def test_hydroxyl_without_reduce():
    """ Without Reduce there is no hydroxyl H: Thr OG1 rows are heavy-atom rows, flagged rotor as
    donors, and listed both ways round between two hydroxyls. """

    donors = rows('1UBQ', 'hbond', a_comp_id='THR', a_atom='OG1', a_role='donor')
    assert donors and all(r['a_h_atom'] is None and r['h_distance'] is None and r['a_ambiguity'] == 'rotor'
                          for r in donors)
    both = rows('1UBQ', 'hbond', a_label_seq_id=7, a_atom='OG1', b_label_seq_id=9, b_atom='OG1')
    assert sorted(r['a_role'] for r in both) == ['acceptor', 'donor']


def test_water_bridge():
    """ Waters are both donor and acceptor, without H; a water-mediated H-bond is two rows sharing
    the water. Ubiquitin's water 107 bridges Thr7 O and Gly10 N. """

    water = [r for r in rows('1UBQ', 'hbond', b_kind='water') if r['b_auth_seq_id'] == 107 and r['distance'] < 3.2]
    assert {(r['a_label_seq_id'], r['a_atom'], r['a_role'], r['b_role']) for r in water} >= \
        {(7, 'O', 'acceptor', 'donor'), (10, 'N', 'donor', 'acceptor')}
    for r in water:
        assert r['b_comp_id'] == 'HOH' and r['b_h_atom'] is None and r['b_label_seq_id'] is None
        assert r['interchain'] is None and r['seq_sep'] is None and r['mirror'] is False


def test_disulfides():
    found = rows('5PTI', 'disulfide', mirror=False)
    assert sorted((r['a_label_seq_id'], r['b_label_seq_id']) for r in found) == [(5, 55), (14, 38), (30, 51)]
    assert all(r['recorded'] and 1.9 < r['distance'] < 2.2 and r['a_atom'] == r['b_atom'] == 'SG' for r in found)
    # A Cys SG in a disulfide is not taken as a donor (H-bond or S-H...pi)
    sg = {(r['a_label_seq_id']) for r in found} | {(r['b_label_seq_id']) for r in found}
    for r in entry('5PTI')['interactions']:
        if r['kind'] in ('hbond', 'xh_pi'):
            for side in ('a_', 'b_'):
                if r[side + 'atom'] == 'SG' and r[side + 'label_seq_id'] in sg:
                    assert r[side + 'role'] not in ('donor', 'xh')
    assert not rows('5PTI', 'covalent')


def test_metal_ion():
    """ Rubredoxin's Fe(Cys)4, in interactions and in metal_coordination. """

    found = rows('1IRO', 'metal')
    assert sorted(r['a_label_seq_id'] for r in found) == [6, 9, 39, 42]
    assert {(r['a_atom'], r['a_role'], r['b_comp_id'], r['b_element'], r['b_kind'], r['b_role'], r['recorded'])
            for r in found} == {('SG', 'ligand', 'FE', 'Fe', 'metal', 'metal', True)}
    coordination = entry('1IRO')['metal_coordination']
    assert sorted(r['partner_label_seq_id'] for r in coordination if r['distance'] <= 2.5) == [6, 9, 39, 42]
    assert all(r['metal_comp_id'] == 'FE' and r['metal_kind'] == 'metal' for r in coordination)


def test_heme_iron():
    """ The heme iron (a metal atom of a ligand): four porphyrin N of its own residue and the proximal
    His; the His NE2 row is recorded in the file. """

    found = rows('4HHB', 'metal', a_label_asym_id='A')
    assert [(r['a_label_seq_id'], r['a_atom'], r['b_comp_id'], r['b_kind'], r['recorded']) for r in found] == \
        [(87, 'NE2', 'HEM', 'ligand', True)]
    heme = [r for r in entry('4HHB')['metal_coordination'] if r['metal_label_asym_id'] == 'E' and r['distance'] < 2.5]
    assert sorted((r['partner_comp_id'], r['partner_atom'], r['same_residue']) for r in heme) == \
        [('HEM', 'NA', True), ('HEM', 'NB', True), ('HEM', 'NC', True), ('HEM', 'ND', True), ('HIS', 'NE2', False)]
    # Ligand atoms are H-bond partners too
    assert rows('4HHB', 'hbond', b_comp_id='HEM')
    # Poor backbone geometry between peptide-bonded residues is not a "covalent" crosslink
    assert not rows('4HHB', 'covalent')


def test_crosslinks():
    """ The lactam of 6OBW and the His-peptide bond of 8PAY are found by distance, and the file records
    them; without the file's records, they are still found, as not recorded. """

    lactam = rows('6OBW', 'covalent', mirror=False)
    assert [(r['a_comp_id'], r['a_atom'], r['b_comp_id'], r['b_atom'], r['recorded']) for r in lactam] == \
        [('LYS', 'CE', 'ASN', 'ND2', True)]
    his = rows('8PAY', 'covalent', a_comp_id='HIS')
    assert [(r['a_atom'], r['b_comp_id'], r['b_atom'], r['interchain'], r['recorded']) for r in his] == \
        [('NE2', 'LV8', 'CE', True, True)]

    _, data = _process('6OBW')
    table = data.file.block.find_mmcif_category('_struct_conn.')
    if table:
        table.erase()
    else:  # a single record, written as key-value pairs
        for tag in [item.pair[0] for item in data.file.block if item.pair and item.pair[0].startswith('_struct_conn.')]:
            data.file.block.set_pair(tag, '?')
    again = [r for r in interactions.run(data)['interactions'] if r['kind'] == 'covalent' and not r['mirror']]
    assert [(r['a_atom'], r['b_atom'], r['recorded']) for r in again] == [('CE', 'ND2', False)]


def test_pi():
    """ X-H...pi and cation-pi rows: the ring side's atom is the ring name; an aromatic C-H is a donor. """

    pi = rows('5PTI', 'xh_pi')
    assert pi
    for r in pi:
        ring_side = 'b_' if r['a_role'] == 'xh' else 'a_'
        assert r[ring_side + 'role'] == 'ring' and r[ring_side + 'atom'] in ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS')
        assert r[ring_side + 'element'] is None and r['mirror'] == (ring_side == 'a_')
        assert r['distance'] <= interactions.PARAMETERS['xh_pi_max'] and r['offset'] <= r['distance']
        # The H's in-plane offset: with an H, within the H-centroid distance and within an X-H bond of X's offset
        h_side = 'a_' if ring_side == 'b_' else 'b_'
        assert (r['h_offset'] is None) == (r[h_side + 'h_atom'] is None)
        if r['h_offset'] is not None:
            assert r['h_offset'] <= r['h_distance'] + 1e-9 and abs(r['h_offset'] - r['offset']) <= 1.1
    assert any(r['h_offset'] is not None for r in pi)
    assert any(r['a_element'] == 'C' and r['a_role'] == 'xh' and r['a_h_atom'] for r in rows('4HHB', 'xh_pi'))
    # C-H to the amide, carboxylate and guanidinium planes of Brandl et al. 2001: carbon donors only, the
    #  plane's name on the ring side, and the same measures as xh_pi
    ch = rows('4HHB', 'ch_pi')
    assert {r['b_atom'] for r in ch if not r['mirror']} == {'AMIDE', 'CARBOXYLATE', 'GUANIDINIUM'}
    for r in ch:
        xh, ring = ('a_', 'b_') if not r['mirror'] else ('b_', 'a_')
        assert r[xh + 'role'] == 'xh' and r[xh + 'element'] == 'C' and r[ring + 'role'] == 'ring'
        assert r[ring + 'comp_id'] in {'AMIDE': ('ASN', 'GLN'), 'CARBOXYLATE': ('ASP', 'GLU'),
                                       'GUANIDINIUM': ('ARG',)}[r[ring + 'atom']]
        assert r['distance'] <= 4.5 and r['angle'] >= 120 and r['h_offset'] <= r['h_distance']
    # Brandl's three criteria select some (Tyr CE1-H over an Arg guanidinium, among others)
    limit = {'GUANIDINIUM': 1.2, 'AMIDE': 1.0, 'CARBOXYLATE': 1.0}
    assert any(r['h_offset'] < limit[r['b_atom']] for r in ch if not r['mirror'])
    cation = rows('4HHB', 'cation_pi', mirror=False)
    assert cation and all(r['a_atom'] in ('NZ', 'CZ') and r['distance'] <= 7.0 for r in cation)


def test_assembly_copies():
    """ Non-polymer atoms are placed in every copy of the assembly: rubredoxin's assembly has three
    operators, and waters of the other copies H-bond to the reference chain. """

    operators = {r['b_operator'] for r in rows('1IRO', 'hbond', b_kind='water')}
    assert operators >= {'1', '2'}
    other = rows('8PAY', 'salt_bridge', b_operator='2')
    assert other and all(r['interchain'] for r in other)


def test_reduce():
    settings = Settings()
    if reduce_version(settings.reduce) is None:
        pytest.skip('Reduce is not available')
    reduce = structure.ReduceSettings(reduce=settings.reduce, het_dict=settings.reduce_het_dict or None,
                                      timeout=settings.reduce_timeout)
    result, data = _process('1UBQ', reduce)
    assert not data.built
    found = result['interactions']
    # With Reduce, hydroxyl donors have their H (still flagged rotor), and the same heavy-atom rows exist
    # (the side-chain OG/OG1 only: Ser and Thr backbone N-H donors have H and no ambiguity)
    hydroxyl = [r for r in found if r['kind'] == 'hbond' and r['a_comp_id'] in ('SER', 'THR')
                and r['a_atom'] in ('OG', 'OG1') and r['a_role'] == 'donor']
    wrong = [(r['a_label_seq_id'], r['a_atom'], r['a_h_atom'], r['a_ambiguity']) for r in hydroxyl
             if r['a_h_atom'] not in ('HG', 'HG1') or r['a_ambiguity'] != 'rotor']
    assert hydroxyl and not wrong, wrong
    built = {(r['a_label_seq_id'], r['a_atom'], r['b_label_seq_id'], r['b_atom'])
             for r in rows('1UBQ', 'hbond') if r['a_comp_id'] in ('SER', 'THR') and r['a_atom'] in ('OG', 'OG1')
             and r['a_role'] == 'donor' and r['b_atom'] == 'O'}
    assert built == {(r['a_label_seq_id'], r['a_atom'], r['b_label_seq_id'], r['b_atom']) for r in hydroxyl if r['b_atom'] == 'O'}
    # Aliphatic C-H...pi needs Reduce's hydrogens
    assert any(r['kind'] == 'xh_pi' and r['a_element'] == 'C' and r['a_atom'] not in ('CD1', 'CD2', 'CE1', 'CE2', 'CZ')
               for r in found)
