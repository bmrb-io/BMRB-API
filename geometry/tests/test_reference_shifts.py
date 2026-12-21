""" Reference shifts (stages/reference_shifts.py) from made-up shifts, without PostgreSQL: the
random-coil values against an independent port of the authors' calculator, the statistics' handling
of duplicate rows, and the pairs of related atoms. """

import duckdb
import pyarrow as pa
import pytest

from reboxitory.schema import arrow_schema
from reboxitory.stages import ReleaseContext, bmrb_shifts, reference_shifts
from reboxitory.stages.reference_shifts import RC_ARRAYS

SEQUENCE = 'MGDHEPWQIGKAY'
ONE_TO_THREE = dict(zip('ACDEFGHIKLMNPQRSTVWY', reference_shifts.RC_ORDER))
ATOMS = ('CA', 'CB', 'C', 'N', 'H', 'HA')


def calculator(sequence: str, temperature_c: float, ph: float) -> list[dict]:
    """ The calculator's run() (randomchemicalshifts1 page), ported line by line: CA, CB, CO, N, HN,
    HA of each residue, Gly with its own CA/CO/N corrections, Asp/Glu/His by pH. Acid constants as
    on the page. """

    key = 'ACDEFGHIKLMNPQRSTVWY'
    padded = [20, 20] + [key.index(c) for c in sequence] + [20, 20]
    ka = {2: 7.78e-5, 3: 3.43e-5, 6: 1.67e-7}
    states = {2: RC_ARRAYS['asp_ph_0'], 3: RC_ARRAYS['glu_ph_0'], 6: RC_ARRAYS['his_ph_0']}
    rows = []
    for i in range(2, len(padded) - 2):
        residue, values = padded[i], {}
        for j, prefix in enumerate(('ca', 'cb', 'co', 'n', 'hn', 'ha')):
            if residue in states:
                fraction = ka[residue] / (ka[residue] + 10 ** -ph)
                value = fraction * states[residue][1][j] + (1 - fraction) * states[residue][0][j]
            else:
                value = RC_ARRAYS[prefix + '_av'][residue]
            name = 'gly_' + prefix if residue == 5 and prefix in ('ca', 'co', 'n') else prefix
            value += (RC_ARRAYS[name + '_a'][padded[i + 2]] + RC_ARRAYS[name + '_b'][padded[i + 1]]
                      + RC_ARRAYS[name + '_c'][padded[i - 1]] + RC_ARRAYS[name + '_d'][padded[i - 2]]
                      + (temperature_c - 5) * RC_ARRAYS[prefix + '_t'][residue] / 1000)
            values[('CA', 'CB', 'C', 'N', 'H', 'HA')[j]] = value
        rows.append(values)
    return rows


def _table(con, name: str, rows: list) -> None:
    con.register('rows_arrow', pa.Table.from_pylist(rows, schema=arrow_schema(name)))
    con.execute('CREATE TABLE %s AS SELECT * FROM rows_arrow' % name)
    con.unregister('rows_arrow')


def _shift(entry, list_id, index, comp, atom, value, ambiguity=1, assembly=1):
    return {'entry_id': entry, 'assigned_chem_shift_list_id': list_id, 'shift_id': None,
            'entity_assembly_id': assembly, 'entity_id': '1', 'comp_index_id': index, 'comp_id': comp,
            'atom_id': atom, 'atom_type': atom[0], 'isotope': None, 'value': value, 'value_error': None,
            'ambiguity_code': ambiguity, 'ambiguity_set_id': None}


@pytest.fixture(scope='module')
def con():
    con = duckdb.connect()
    shifts = []
    for list_id in (1, 2):
        for index, letter in enumerate(SEQUENCE, 1):
            for atom in ATOMS:
                if (letter == 'G' and atom in ('CB', 'HA')) or (letter == 'P' and atom in ('N', 'H')):
                    continue
                shifts.append(_shift('100', list_id, index, ONE_TO_THREE[letter], atom, 50.0))
            if letter == 'G':
                shifts += [_shift('100', list_id, index, 'GLY', 'HA2', 4.0, 2), _shift('100', list_id, index, 'GLY',
                                                                                         'HA3', 3.9, 2)]
    shifts += [
        # Duplicates: the same value twice counts once; conflicting values leave the atom out
        _shift('100', 1, 12, 'ALA', 'HB1', 1.4), _shift('100', 1, 12, 'ALA', 'HB1', 1.4),
        _shift('100', 1, 11, 'LYS', 'HB2', 1.7, 2), _shift('100', 1, 11, 'LYS', 'HB2', 1.9, 2),
        _shift('100', 1, 11, 'LYS', 'HB3', 1.6, 2),
        # A Tyr ring flipping fast (one averaged value for both sides), and one side of HE only
        _shift('100', 1, 13, 'TYR', 'HD1', 7.1, 3), _shift('100', 1, 13, 'TYR', 'HD2', 7.1, 3),
        _shift('100', 1, 13, 'TYR', 'HE1', 6.8, 1),
        # Another entry: no residues in bmrb_sequences (neighbours unknown count as chain ends)
        _shift('200', 1, 1, 'SER', 'CA', 58.0),
    ]
    _table(con, 'bmrb_shifts', shifts)
    _table(con, 'bmrb_sequences', [{'entry_id': '100', 'entity_id': '1', 'comp_index_id': i,
                                    'comp_id': ONE_TO_THREE[c], 'entity_length': len(SEQUENCE)}
                                   for i, c in enumerate(SEQUENCE, 1)])
    lists = [{'entry_id': '100', 'assigned_chem_shift_list_id': 1, 'temperature_k': 298.15, 'ph': 7.0},
             {'entry_id': '100', 'assigned_chem_shift_list_id': 2},
             {'entry_id': '200', 'assigned_chem_shift_list_id': 1, 'temperature_k': 25.0, 'ph': 6.0,
              'temperature_flag': 'recorded in K but below 150 K; probably °C'}]
    _table(con, 'bmrb_shift_lists', lists)
    for name in ('bmrb_entity_map', 'bmrb_residue_map', 'chains', 'residues'):
        _table(con, name, [])
    reference_shifts.run(ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=None))
    return con


def test_random_coil_matches_the_calculator(con):
    rows = con.execute("SELECT assigned_chem_shift_list_id, comp_index_id, atom_id, rc_value, rc_sequence, "
                       "temperature_corrected, ph_corrected, neighbors_standard FROM shift_random_coil "
                       "WHERE entry_id = '100'").fetchall()
    at_25 = calculator(SEQUENCE, 25.0, 7.0)
    seen = 0
    for list_id, index, atom, rc_value, rc_sequence, temperature_corrected, ph_corrected, standard in rows:
        letter = SEQUENCE[index - 1]
        expected_atom = 'HA' if atom in ('HA2', 'HA3') else atom
        assert standard
        if list_id == 1:
            assert temperature_corrected and ph_corrected == (letter in 'DEH')
            assert rc_value == pytest.approx(at_25[index - 1][expected_atom], abs=1e-9), (index, atom)
        else:
            # No conditions: the reference values (5 °C, and pH 6.5 for Asp, Glu, His) with the neighbours
            assert not temperature_corrected and not ph_corrected
            if letter not in 'DEH':
                assert rc_value == pytest.approx(calculator(SEQUENCE, 5.0, 7.0)[index - 1][expected_atom], abs=1e-9)
            assert rc_value == rc_sequence
        seen += 1
    # 13 residues x 6 atoms, less Gly CB and HA (but HA2 and HA3), Pro N and H; in two lists
    assert seen == 2 * (13 * 6 - 2 * 2 + 2 * 2 - 2)
    # Pro after Asp: the large i+1 effect of proline on CA (ca_b[P])
    assert RC_ARRAYS['ca_b'][12] == -2.249


def test_random_coil_without_neighbours_or_flagged_temperature(con):
    row = con.execute("SELECT rc_value, temperature_corrected, ph_corrected FROM shift_random_coil "
                      "WHERE entry_id = '200'").fetchone()
    # 25 "K" is flagged (probably °C), so no temperature correction; Ser isn't pH-dependent
    assert row == (pytest.approx(RC_ARRAYS['ca_av'][15]), False, False)


def test_neighbours_are_those_of_the_shift_s_own_entity():
    """ Two entities of one entry, their shifts without an Entity_assembly_ID, and the same residue
    number in both: each gets the neighbour corrections of its own sequence, once. """

    con = duckdb.connect()
    sequences = {'1': 'GAG', '2': 'PAP'}
    _table(con, 'bmrb_shifts', [dict(_shift('300', 1, 2, 'ALA', 'CA', 52.0, assembly=None), entity_id=entity)
                                for entity in sequences])
    _table(con, 'bmrb_sequences', [{'entry_id': '300', 'entity_id': entity, 'comp_index_id': i,
                                    'comp_id': ONE_TO_THREE[c], 'entity_length': 3}
                                   for entity, sequence in sequences.items() for i, c in enumerate(sequence, 1)])
    _table(con, 'bmrb_shift_lists', [{'entry_id': '300', 'assigned_chem_shift_list_id': 1}])
    for name in ('bmrb_entity_map', 'bmrb_residue_map', 'chains', 'residues'):
        _table(con, name, [])
    reference_shifts.run(ReleaseContext(con=con, settings=None, results={}, bmrb=None, building=None))
    found = dict(con.execute("SELECT entity_id, rc_sequence FROM shift_random_coil WHERE entry_id = '300'").fetchall())
    for entity, sequence in sequences.items():
        assert found[entity] == pytest.approx(calculator(sequence, 5.0, 7.0)[1]['CA'], abs=1e-9), entity


def test_random_coil_tables(con):
    assert con.execute("SELECT count(*) FROM random_coil_shifts WHERE state = 'reference'").fetchone()[0] \
        == 20 * 6 - 3  # no Gly CB, Pro N, Pro H
    assert con.execute("SELECT value, ka FROM random_coil_shifts WHERE comp_id = 'HIS' AND atom_id = 'CA' "
                       "AND state = 'deprotonated'").fetchone() == (56.69, 1.67e-7)
    # Gln is the reference neighbour of the QQXQQ peptides: its general corrections are 0
    assert con.execute("SELECT max(abs(correction)) FROM random_coil_corrections WHERE applies_to = 'ALL' "
                       "AND neighbor_comp_id = 'GLN'").fetchone()[0] == 0


def test_statistics_merge_duplicates(con):
    rows = dict(((comp, atom), n) for comp, atom, n in con.execute(
        "SELECT comp_id, atom_id, n FROM shift_statistics WHERE subset = 'all' AND dssp IS NULL").fetchall())
    assert rows[('ALA', 'HB1')] == 1
    assert ('LYS', 'HB2') not in rows and rows[('LYS', 'HB3')] == 1
    # Nothing is mapped to a structure here
    assert con.execute("SELECT count(*) FROM shift_statistics WHERE subset = 'mapped'").fetchone()[0] == 0


def test_pairs(con):
    pairs = {(r[0], r[1]): r[2:] for r in con.execute(
        "SELECT comp_index_id, atom1, value1, value2, ambiguity_code1, ambiguity_code2, difference, n_reported, "
        "conflicting FROM shift_pairs WHERE entry_id = '100' AND assigned_chem_shift_list_id = 1").fetchall()}
    assert pairs[(2, 'HA2')] == (4.0, 3.9, 2, 2, pytest.approx(0.1), 2, False)
    assert pairs[(11, 'HB2')] == (None, 1.6, 2, 2, None, 1, True)
    assert pairs[(13, 'HD1')] == (7.1, 7.1, 3, 3, 0.0, 2, False)
    assert pairs[(13, 'HE1')] == (6.8, None, 1, None, None, 1, False)
    assert (13, 'CD1') not in pairs


def test_definitions():
    names = set(bmrb_shifts.TABLES) | set(reference_shifts.TABLES)
    assert 'bmrb_shifts_mapped' in names and bmrb_shifts.TABLES['bmrb_shifts_mapped']['view']
    kinds = {kind for _, kind, _, _ in reference_shifts.PAIR_ATOMS}
    assert kinds == {'CH2', 'NH2', 'geminal groups', 'ring sides'}
