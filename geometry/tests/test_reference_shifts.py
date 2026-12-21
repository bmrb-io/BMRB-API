""" Reference shifts (stages/reference_shifts.py) from made-up shifts, without PostgreSQL: the
random-coil values against an independent port of the authors' calculator, the statistics' handling
of duplicate rows, and the pairs of related atoms. """

import hashlib
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import duckdb
import pyarrow as pa
import pytest

from reboxitory import vendor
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
                       "WHERE entry_id = '100' AND is_default").fetchall()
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
                      "WHERE entry_id = '200' AND is_default").fetchone()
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
    found = dict(con.execute("SELECT entity_id, rc_sequence FROM shift_random_coil WHERE entry_id = '300' "
                             "AND is_default").fetchall())
    for entity, sequence in sequences.items():
        assert found[entity] == pytest.approx(calculator(sequence, 5.0, 7.0)[1]['CA'], abs=1e-9), entity


def test_random_coil_tables(con):
    assert con.execute("SELECT count(*) FROM random_coil_shifts WHERE state = 'reference' AND source = ?",
                       [reference_shifts.SOURCE]).fetchone()[0] == 20 * 6 - 3  # no Gly CB, Pro N, Pro H
    assert con.execute("SELECT value, ka FROM random_coil_shifts WHERE comp_id = 'HIS' AND atom_id = 'CA' "
                       "AND state = 'deprotonated'").fetchone() == (56.69, 1.67e-7)
    # Gln is the reference neighbour of the QQXQQ peptides: its general corrections are 0
    assert con.execute("SELECT max(abs(correction)) FROM random_coil_corrections WHERE applies_to = 'ALL' "
                       "AND neighbor_comp_id = 'GLN' AND source = ?", [reference_shifts.SOURCE]).fetchone()[0] == 0


def test_schwarzinger_transcription():
    """ Every correction of Schwarzinger et al. 2001 (Tables 1-5) is its glycine's shift in GGXGG less the
    same glycine's in GGGGG (the Gly row), eqs 1-4: recomputed from the transcribed shifts, this catches a
    misread digit in either. The one exception is printed in the paper: Pro's B for CA (footnote e). """

    _, tables = reference_shifts.schwarzinger_tables()
    assert set(tables) == {'HA', 'CA', 'H', 'N', 'C'}
    for atom, rows in tables.items():
        assert set(rows) == set(reference_shifts.RC_ORDER), atom
        reference, zeros = rows['GLY']
        assert zeros == (0, 0, 0, 0)
        for comp, (shifts, factors) in rows.items():
            for letter, shift, ref, factor in zip('ABCD', shifts, reference, factors):
                if (atom, comp, letter) == ('CA', 'PRO', 'B'):
                    assert (round(shift - ref, 2), factor) == (-0.77, -2.0)
                    continue
                assert factor == pytest.approx(shift - ref, abs=0.0101), (atom, comp, letter)


def test_schwarzinger_values(con):
    values = {(c, a, s): v for c, a, s, v in con.execute(
        "SELECT comp_id, atom_id, state, value FROM random_coil_shifts WHERE source = ?",
        [reference_shifts.SCHWARZINGER_SOURCE]).fetchall()}
    # Schwarzinger et al. 2000, Table 1 (checked against the page)
    assert values[('ALA', 'CA', 'reference')] == 52.8 and values[('ALA', 'C', 'reference')] == 178.5
    assert values[('CYS', 'CB', 'reference')] == 28.3 and values[('CYS', 'CB', 'oxidized')] == 41.2
    assert values[('PRO', 'CA', 'reference')] == 63.7 and values[('PRO', 'CA', 'cis')] == 63.0
    assert ('PRO', 'N', 'reference') not in values and ('PRO', 'C', 'cis') not in values
    assert ('GLY', 'CB', 'reference') not in values and values[('GLY', 'HA', 'reference')] == 4.02
    assert sum(1 for k in values if k[2] == 'reference') == 20 * 6 - 3
    # A, B, C, D are the neighbours at +2, +1, -1, -2: Pro after a residue lowers its C' by 2.84 (B)
    assert con.execute("SELECT correction FROM random_coil_corrections WHERE source = ? AND atom_id = 'C' "
                       "AND neighbor_offset = 1 AND neighbor_comp_id = 'PRO'",
                       [reference_shifts.SCHWARZINGER_SOURCE]).fetchone() == (-2.84,)


def test_schwarzinger_random_coil(con):
    """ Eq. 5 of Schwarzinger et al. 2001 on the test sequence, by hand from the tables: no temperature or
    pH correction for this source; CB has no neighbour corrections. """

    base, tables = reference_shifts.schwarzinger_tables()
    residues = [ONE_TO_THREE[c] for c in SEQUENCE]
    rows = con.execute("SELECT assigned_chem_shift_list_id, comp_index_id, atom_id, rc_value, rc_sequence, "
                       "temperature_corrected, ph_corrected, neighbors_standard, is_default FROM shift_random_coil "
                       "WHERE entry_id = '100' AND source = ?", [reference_shifts.SCHWARZINGER_SOURCE]).fetchall()
    assert rows
    for list_id, index, atom, rc_value, rc_sequence, t_corrected, ph_corrected, standard, default in rows:
        comp, rc_atom = residues[index - 1], 'HA' if atom in ('HA2', 'HA3') else atom
        expected = base[(comp, 'reference')][rc_atom]
        for letter, offset in reference_shifts.SCHWARZINGER_OFFSETS.items():
            j = index - 1 + offset
            if rc_atom in tables and 0 <= j < len(residues):
                expected += tables[rc_atom][residues[j]][1]['ABCD'.index(letter)]
        assert rc_value == rc_sequence == pytest.approx(expected, abs=1e-9), (index, atom)
        assert standard and not t_corrected and not ph_corrected and not default
    # Every default row has a Schwarzinger row too (both sources cover the same atoms here)
    assert len(rows) == con.execute("SELECT count(*) FROM shift_random_coil WHERE entry_id = '100' "
                                    "AND is_default").fetchone()[0]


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


def _potenci_command_line(tmp_path, seq: str, ph: float, temperature_k: float, ion: float) -> dict:
    """ POTENCI's own command line (the vendored script, run as a program): {(position, atom): shift},
    as it prints them (3 decimals). """

    script = Path(reference_shifts.__file__).resolve().parent.parent / 'vendor' / 'potenci.py'
    subprocess.run([sys.executable, str(script), seq, str(ph), str(temperature_k), str(ion)], cwd=tmp_path,
                   check=True, capture_output=True)
    out = next(tmp_path.glob('outPOTENCI_*.txt'))
    values = {}
    header = ['N', 'C', 'CA', 'CB', 'H', 'HA', 'HB']
    for line in out.read_text().splitlines()[1:]:
        parts = line.split()
        if len(parts) == 2 + len(header):
            for atom, value in zip(header, parts[2:]):
                if float(value) != 0.0:
                    values[(int(parts[0]), atom)] = float(value)
    return values


def test_potenci_is_unchanged():
    """ The vendored POTENCI is upstream's potenci.py3 but for its line endings and the main() guard. """

    path = Path(reference_shifts.__file__).resolve().parent.parent / 'vendor' / 'potenci.py'
    text = path.read_text()
    guard = "\nif __name__ == '__main__':\n    main()\n"
    assert text.endswith(guard)
    upstream = (text[:-len(guard)] + '\nmain()\n').replace('\n', '\r\n').encode()
    assert hashlib.sha256(upstream).hexdigest() == vendor.POTENCI_SHA256


def test_potenci_matches_its_command_line(tmp_path):
    """ The release's POTENCI values are what its own program prints for the list's sequence and
    conditions, with the pH correction (pH 4.5, 15 °C, 150 mM) and without (no conditions). """

    con = duckdb.connect()
    _table(con, 'bmrb_shifts', [_shift('400', list_id, index, ONE_TO_THREE[letter], atom, 50.0)
                                for list_id in (1, 2) for index, letter in enumerate(SEQUENCE, 1) for atom in ATOMS
                                if not ((letter == 'G' and atom in ('CB', 'HA')) or (letter == 'P' and atom == 'H'))])
    _table(con, 'bmrb_sequences', [{'entry_id': '400', 'entity_id': '1', 'comp_index_id': i,
                                    'comp_id': ONE_TO_THREE[c], 'entity_length': len(SEQUENCE)}
                                   for i, c in enumerate(SEQUENCE, 1)])
    _table(con, 'bmrb_shift_lists', [
        {'entry_id': '400', 'assigned_chem_shift_list_id': 1, 'temperature_k': 288.15, 'ph': 4.5,
         'ionic_strength': 150.0, 'ionic_strength_units': 'mM'},
        {'entry_id': '400', 'assigned_chem_shift_list_id': 2}])
    for name in ('bmrb_entity_map', 'bmrb_residue_map', 'chains', 'residues'):
        _table(con, name, [])
    # Two workers: the two lists' runs go to the process pool, as on the server
    reference_shifts.run(ReleaseContext(con=con, settings=SimpleNamespace(workers=2), results={}, bmrb=None,
                                        building=None))

    lists = {r[0]: r[1:] for r in con.execute(
        "SELECT assigned_chem_shift_list_id, status, n_residues, n_predicted, temperature_k, temperature_corrected, "
        "ph, ph_corrected, ionic_strength_m, ionic_strength_assumed FROM potenci_lists").fetchall()}
    assert lists == {1: ('ok', 13, 11, 288.15, True, 4.5, True, pytest.approx(0.15), False),
                     2: ('ok', 13, 11, 298.0, False, None, False, 0.1, True)}
    for list_id, (ph, temperature_k, ion) in {1: (4.5, 288.15, 0.15), 2: (7.0, 298.0, 0.1)}.items():
        expected = _potenci_command_line(tmp_path / str(list_id), SEQUENCE, ph, temperature_k, ion) \
            if (tmp_path / str(list_id)).mkdir() is None else None
        rows = con.execute("SELECT comp_index_id, atom_id, rc_value, rc_sequence, delta, value, is_default, "
                           "temperature_corrected, ph_corrected FROM shift_random_coil WHERE entry_id = '400' "
                           "AND assigned_chem_shift_list_id = ? AND source = ?",
                           [list_id, reference_shifts.POTENCI_SOURCE]).fetchall()
        # Every residue but the two ends, each backbone atom it has a shift for (none here for Gly HA;
        #  POTENCI has no Gly CB or Pro H)
        assert {(r[0], r[1]) for r in rows} == {(position, atom) for position, atom in expected if atom != 'HB'
                                                and not (SEQUENCE[position - 1] == 'G' and atom == 'HA')}
        assert len(rows) > 50
        for index, atom, rc_value, rc_sequence, delta, value, default, t_corrected, ph_corrected in rows:
            assert rc_value == pytest.approx(expected[(index, atom)], abs=6e-4), (list_id, index, atom)
            assert delta == pytest.approx(value - rc_value) and not default
            assert (t_corrected, ph_corrected) == ((True, True) if list_id == 1 else (False, False))
            if list_id == 2:
                assert rc_value == rc_sequence
    # The pH correction moves the acidic residues: Asp3 CB at pH 4.5 against pH 7
    asp = dict(con.execute("SELECT assigned_chem_shift_list_id, rc_value - rc_sequence FROM potenci_random_coil "
                           "WHERE comp_index_id = 3 AND atom_id = 'CB'").fetchall())
    assert asp[1] < -0.3 and asp[2] == 0


def test_potenci_conditions():
    c = reference_shifts.potenci_conditions
    assert c(None, None, None, None, None) == dict(temperature_k=298.0, temperature_corrected=False, ph=None,
                                                   ph_corrected=False, ionic_strength_m=0.1,
                                                   ionic_strength_assumed=True)
    # Flagged temperatures aren't used; M and mM are; anything else, or an implausible value, is assumed
    assert c(25.0, 'probably °C', 6.0, 0.05, 'M')['temperature_k'] == 298.0
    assert c(300.0, None, 6.0, 0.05, 'M')['ionic_strength_m'] == 0.05
    assert c(300.0, None, 6.0, 50, 'mM')['ionic_strength_m'] == pytest.approx(0.05)
    for value, unit in ((500, 'M'), (0.15, 'mu'), (90, 'mEq'), (150, None)):
        assert c(300.0, None, 6.0, value, unit)['ionic_strength_assumed'], (value, unit)


def test_potenci_reference_rows(con):
    """ POTENCI's own tables in random_coil_shifts and random_coil_corrections, for reference: its
    central shifts at 298 K, pH 7 (its program's, which differ from the paper's Table 2 by up to
    0.18 ppm: Asp N 121.575 there) and its neighbour corrections. """

    value = dict(con.execute("SELECT comp_id || ' ' || atom_id, value FROM random_coil_shifts WHERE source = ?",
                             [reference_shifts.POTENCI_SOURCE]).fetchall())
    assert value['ALA N'] == 125.40155 and value['ASP N'] == pytest.approx(121.75726)
    assert 'GLY CB' not in value and 'PRO H' not in value and len(value) == 20 * 6 - 2
    assert con.execute("SELECT count(*) FROM random_coil_corrections WHERE source = ?",
                       [reference_shifts.POTENCI_SOURCE]).fetchone()[0] == 20 * 6 * 4
    # The module fixture's lists: entry 100 has a sequence, entry 200 none
    statuses = dict(con.execute("SELECT entry_id || ':' || assigned_chem_shift_list_id, status "
                                "FROM potenci_lists").fetchall())
    assert statuses == {'100:1': 'ok', '100:2': 'ok', '200:1': 'no sequence'}
