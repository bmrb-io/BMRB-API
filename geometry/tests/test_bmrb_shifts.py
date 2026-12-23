""" BMRB's database read directly (reboxitory.bmrb_db, stages/bmrb_shifts.py): the links, and a
release with shifts joined to geometry.

Needs a PostgreSQL server where the PG* user may create databases (claude-box: eval "$(pg-tmp)");
skipped when PGHOST is not set. A database of BMRB tables laid out as dbloader loads them (every
column text) is made for the module and dropped afterwards. The link rows are those of the BMRB API's
own fixture (server/wsgi/bmrbapi/mcp/tests/test_molecule_entry_tools.py), and the expected links
are what its /mappings/bmrb/pdb/sequences endpoint returned for them.
"""

import json
import os
import re
import shutil
from pathlib import Path

import duckdb
import gemmi
import pytest

psycopg = pytest.importorskip('psycopg')

from reboxitory import bmrb_db  # noqa: E402
from reboxitory.config import Settings  # noqa: E402
from reboxitory.ingest import build_release, process_entries  # noqa: E402

pytestmark = pytest.mark.skipif(not os.environ.get('PGHOST'), reason='PGHOST is not set')

DATA = Path(__file__).parent / 'data'
README = Path(__file__).parents[1] / 'README.md'
DATABASE = 'reboxitory_test_shifts_%d' % os.getpid()

CONVERT_TO_NUMERIC = '''
CREATE FUNCTION web.convert_to_numeric(text) RETURNS numeric AS $func$
BEGIN
    RETURN $1::numeric;
EXCEPTION WHEN OTHERS THEN
   RETURN NULL;
END
$func$ LANGUAGE plpgsql IMMUTABLE;'''

TABLES = {
    'Entity': ['Entry_ID', 'ID', 'Name', 'Polymer_type'],
    'Entity_poly_seq': ['Entry_ID', 'Entity_ID', 'Comp_index_ID', 'Mon_ID'],
    'Related_entries': ['Entry_ID', 'Database_name', 'Database_accession_code', 'Relationship'],
    'Entity_db_link': ['Entry_ID', 'Entity_ID', 'Database_code', 'Accession_code', 'Author_supplied', 'Entry_mol_code',
                       'Seq_identity', 'Seq_query_to_submitted_percent', 'Entry_details'],
    'Assembly_db_link': ['Entry_ID', 'Database_code', 'Accession_code', 'Author_supplied', 'Entry_details'],
    'Atom_chem_shift': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'ID', 'Entity_assembly_ID', 'Entity_ID',
                        'Comp_index_ID', 'Comp_ID', 'Atom_ID', 'Atom_type', 'Atom_isotope_number', 'Val', 'Val_err',
                        'Ambiguity_code', 'Ambiguity_set_ID'],
    'Assigned_chem_shift_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID'],
    'Sample_condition_variable': ['Entry_ID', 'Sample_condition_list_ID', 'Type', 'Val', 'Val_units'],
    'Chem_shift_experiment': ['Entry_ID', 'Assigned_chem_shift_list_ID', 'Experiment_ID', 'Sample_ID'],
    'Sample': ['Entry_ID', 'ID', 'Solvent_system'],
    'Experiment': ['Entry_ID', 'ID', 'NMR_spectrometer_ID'],
    'NMR_spectrometer': ['Entry_ID', 'ID', 'Field_strength'],
    'Order_param': ['Entry_ID', 'Order_parameter_list_ID', 'ID', 'Entity_assembly_ID', 'Entity_ID', 'Comp_index_ID',
                    'Comp_ID', 'Atom_ID', 'Atom_type', 'Atom_isotope_number', 'Order_param_val',
                    'Order_param_val_fit_err', 'Tau_e_val', 'Tau_e_val_fit_err', 'Tau_f_val', 'Tau_f_val_fit_err',
                    'Tau_s_val', 'Tau_s_val_fit_err', 'Rex_val', 'Rex_val_fit_err', 'Sf2_val', 'Ss2_val', 'Model_fit',
                    'Model_free_sum_squared_errs'],
    'Order_parameter_list': ['Entry_ID', 'ID', 'Sample_condition_list_ID', 'Tau_e_val_units', 'Tau_f_val_units',
                             'Tau_s_val_units', 'Rex_val_units', 'Rex_field_strength'],
}


def _order_param(entry, ordinal, index, comp, atom, s2, tau_e=None, entity='1', model=None):
    return (entry, '1', str(ordinal), '1', entity, str(index), comp, atom, atom[0], None, s2, '0.01', tau_e, None,
            None, None, None, None, None, None, None, None, model, None)


def _ubiquitin() -> list[str]:
    structure = gemmi.read_structure(str(DATA / '1UBQ.cif.gz'))
    structure.setup_entities()
    return list(structure.entities[0].full_sequence)


def _shift(entry, list_id, ordinal, index, comp, atom, value, ambiguity='1', assembly='1', entity='1'):
    return (entry, list_id, str(ordinal), assembly, entity, str(index), comp, atom, atom[0], None, value, None,
            ambiguity, None)


def _rows() -> dict:
    ubiquitin = _ubiquitin()
    shifts = [
        # 201, list 1 (25 °C): ubiquitin Phe4 (comp_index_id 4) and Phe45, Ile3 and Gln2's NH2
        _shift('201', '1', 1, 2, 'GLN', 'HE21', '7.50', '2'), _shift('201', '1', 2, 2, 'GLN', 'HE22', '6.80', '2'),
        _shift('201', '1', 3, 3, 'ILE', 'CA', '59.8'), _shift('201', '1', 4, 3, 'ILE', 'H', '8.30'),
        _shift('201', '1', 5, 4, 'PHE', 'HB2', '3.01', '2'), _shift('201', '1', 6, 4, 'PHE', 'HB3', '2.80', '2'),
        _shift('201', '1', 7, 4, 'PHE', 'HD1', '7.10', '3'), _shift('201', '1', 8, 4, 'PHE', 'HD2', '7.10', '3'),
        _shift('201', '1', 9, 45, 'PHE', 'HD1', '7.30', '1'), _shift('201', '1', 10, 45, 'PHE', 'HD2', '6.50', '1'),
        _shift('201', '1', 11, 4, 'PHE', 'CA', 'n/a'),  # not a number: left out
        # 201, list 2 (no linked experiments)
        _shift('201', '2', 1, 3, 'ILE', 'CA', '59.9'),
        # 205: an RNA, the 2KOC hairpin with a G before it, so numbered one higher; not in bmrb_shifts
        _shift('205', '1', 1, 2, 'G', "H1'", '5.8'), _shift('205', '1', 2, 7, 'U', 'H6', '7.7'),
        _shift('205', '1', 3, 10, 'G', 'H8', '7.8'),
        # 206: a disordered peptide with no structure, kept
        _shift('206', '1', 1, 1, 'SER', 'CA', '58.4'), _shift('206', '1', 2, 2, 'GLY', 'CA', '45.1'),
    ]
    return {
        'Entity': [('201', '1', 'ubiquitin', 'polypeptide(L)'), ('201', '2', 'zinc', None),
                   ('202', '1', 'ubiquitin', 'polypeptide(L)'), ('203', '1', 'ubiquitin L8A', 'polypeptide(L)'),
                   ('204', '1', 'lysozyme', 'polypeptide(L)'), ('205', '1', 'RNA', 'polyribonucleotide'),
                   ('206', '1', 'peptide', 'polypeptide(L)')],
        'Entity_poly_seq': [('201', '1', str(i), comp) for i, comp in enumerate(ubiquitin, 1)]
        + [('202', '1', '1', 'MET'), ('202', '1', '2', 'gln'), ('206', '1', '1', 'SER'), ('206', '1', '2', 'GLY'),
           *[('205', '1', str(i), comp) for i, comp in enumerate('GGGCACUUCGGUGCC', 1)]],
        'Related_entries': [('205', 'PDB', '2KOC', 'The hairpin'), ('202', 'PDB', '1ubq', 'Same protein'), ('202', 'PDB', '9XYZ', 'BMRB Entry Tracking System')],
        'Entity_db_link': [
            ('201', '1', 'PDB', '1UBQ', 'yes', 'A', None, None, 'Ubiquitin'),
            ('201', '1', 'PDB', '3ABC', 'no', 'B', '98.0', '100', 'Ubiquitin fusion'),
            ('203', '1', 'PDB', '1UBQ', None, 'A', '98.7', '100', None),
            ('204', '1', 'PDB', '4LYZ', None, None, None, None, None),
            ('201', '1', 'SP', 'P0CG48', 'no', None, '100', '100', None),
        ],
        'Assembly_db_link': [('204', 'PDB', '4LYZ', 'yes', 'Lysozyme crystal structure')],
        'Atom_chem_shift': shifts,
        'Assigned_chem_shift_list': [('201', '1', '1'), ('201', '2', '2'), ('205', '1', '1'), ('206', '1', '1'),
                                     ('207', '1', '1'), ('207', '2', '2'), ('207', '3', '3'), ('208', '1', '1'),
                                     ('208', '2', '2')],
        'Sample_condition_variable': [('201', '1', 'pH', '7.0', 'pH'), ('201', '1', 'temperature', '25', 'C'),
                                      ('201', '1', 'pressure', '1', 'atm'),
                                      ('201', '1', 'ionic strength', '150', 'mM'),
                                      ('201', '2', 'temperature', '310', 'K'), ('201', '2', 'pH', '5.5', 'pH'),
                                      ('206', '1', 'temperature', '5', 'K'),
                                      # 207: "pH" in a D2O sample (list 1), pH* by type (list 2), pD by unit
                                      #  (list 3, also an H2O sample); 208: no samples linked, the entry's
                                      #  samples are H2O and D2O; list 2 a "pH" with pH*-labelled units
                                      ('207', '1', 'pH', '6.5', 'pH'), ('207', '2', 'pH*', '7.0', 'n/a'),
                                      ('207', '3', 'pH', '7.4', 'pD'), ('208', '1', 'pH', '6.0', 'pH'),
                                      ('208', '2', 'pH', '5.0', 'pH*')],
        'Chem_shift_experiment': [('201', '1', '1', '1'), ('207', '1', '1', '1'), ('207', '2', '1', '2'),
                                  ('207', '3', '1', '3')],
        'Sample': [('201', '1', '90% H2O/10% D2O'), ('207', '1', '100% D2O'), ('207', '2', '99.9% D2O'),
                   ('207', '3', '90% H2O/10% D2O or 100% D2O'), ('208', '1', '95% H2O/5% D2O'),
                   ('208', '2', 'D2O')],
        'Experiment': [('201', '1', '1')],
        'NMR_spectrometer': [('201', '1', '600'), ('201', '2', '18.8 T')],
        # 201: ubiquitin Ile3 N, its CD1 methyl (by the carbon) and CG2 methyl (by a proton, HG2), Gln2 CB (no
        #  vector), a value that isn't a number (kept, null); 205: the RNA, left out
        'Order_param': [_order_param('201', 1, 3, 'ILE', 'N', '0.86', '25.0', model='2'),
                        _order_param('201', 2, 3, 'ILE', 'CD1', '0.62'),
                        _order_param('201', 3, 3, 'ILE', 'HG2', '0.71'),
                        _order_param('201', 4, 2, 'GLN', 'CB', '0.80'),
                        _order_param('201', 5, 4, 'PHE', 'N', 'n/a'),
                        _order_param('205', 1, 1, 'G', "C1'", '0.9')],
        'Order_parameter_list': [('201', '1', '1', 'ps', None, None, 's-1', '600 MHz')],
    }


@pytest.fixture(scope='module')
def settings(tmp_path_factory):
    with psycopg.connect(autocommit=True) as conn:
        conn.execute('DROP DATABASE IF EXISTS %s' % DATABASE)
        conn.execute("CREATE DATABASE %s ENCODING 'UTF8' TEMPLATE template0" % DATABASE)
    try:
        with psycopg.connect(dbname=DATABASE) as conn:
            conn.execute('CREATE SCHEMA macromolecules')
            conn.execute('CREATE SCHEMA web')
            conn.execute(CONVERT_TO_NUMERIC)
            conn.execute('CREATE TABLE web.pdb_link (bmrb_id text NOT NULL, pdb_id text NOT NULL)')
            conn.execute("INSERT INTO web.pdb_link VALUES ('201', '1UBQ')")
            rows = _rows()
            for table, columns in TABLES.items():
                conn.execute('CREATE TABLE macromolecules."%s" (%s)' % (table, ', '.join('"%s" text' % c for c in columns)))
                with conn.cursor() as cur:
                    cur.executemany('INSERT INTO macromolecules."%s" VALUES (%s)' % (table, ', '.join(['%s'] * len(columns))),
                                    rows.get(table, []))
        root = tmp_path_factory.mktemp('reboxitory-shifts')
        config = root / 'configuration.json'
        config.write_text(json.dumps({'postgres': {
            'host': os.environ['PGHOST'], 'port': int(os.environ.get('PGPORT', 5432)),
            'user': os.environ.get('PGUSER', 'postgres'), 'database': DATABASE, 'reload_user': 'not used'}}))
        archive = root / 'archive' / 'mmCIF'
        (archive / 'ub').mkdir(parents=True)
        shutil.copy(DATA / '1UBQ.cif.gz', archive / 'ub' / '1ubq.cif.gz')
        (archive / 'ko').mkdir()
        shutil.copy(DATA / 'nucleic' / '2KOC.cif.gz', archive / 'ko' / '2koc.cif.gz')
        yield Settings(data_dir=root / 'data', archive=root / 'archive', bmrb_api_config=config)
    finally:
        with psycopg.connect(autocommit=True) as conn:
            conn.execute('DROP DATABASE IF EXISTS %s WITH (FORCE)' % DATABASE)


@pytest.fixture(scope='module')
def release(settings):
    bmrb = bmrb_db.read_links(settings)
    results = process_entries(settings, bmrb.pdb_ids(), use_dssp=False, use_reduce=False)
    path = build_release(settings, results, [], {}, use_dssp=False, bmrb=bmrb, use_reduce=False)
    con = duckdb.connect(str(path / 'reboxitory.duckdb'), read_only=True)
    yield path, con
    con.close()


def test_links_as_the_api_gave_them(settings):
    document = bmrb_db.read_links_document(settings)
    # What the API's test_bmrb_pdb_sequences expected of /mappings/bmrb/pdb/sequences on these rows
    assert [(l['entry_id'], l['entity_id'], l['pdb_id'], l['match_type'], l['pdb_chain'])
            for l in document['links']] == [
        ('201', '1', '1UBQ', 'author', 'A'),
        ('201', None, '1UBQ', 'exact', None),
        ('202', None, '1UBQ', 'author', None),
        ('204', '1', '4LYZ', 'author', None),
        ('204', None, '4LYZ', 'author', None),
        ('205', None, '2KOC', 'author', None),
    ]
    entities = {(e['entry_id'], e['entity_id']): e for e in document['entities']}
    # Protein entities of linked entries only (206 isn't linked, 203 only by BLAST), upper-cased
    assert set(entities) == {('201', '1'), ('202', '1')}
    assert entities[('202', '1')]['comp_ids'] == ['MET', 'GLN'] and entities[('202', '1')]['comp_index_ids'] == [1, 2]
    links = bmrb_db.read_links(settings)
    assert links.pdb_ids() == ['1UBQ', '4LYZ', '2KOC'] and links.source.startswith('postgres://')


def test_read_only(settings):
    with bmrb_db.connect(settings) as connection:
        with pytest.raises(psycopg.errors.ReadOnlySqlTransaction):
            connection.execute("INSERT INTO web.pdb_link VALUES ('1', '1ABC')")


def test_missing_configuration(tmp_path):
    with pytest.raises(RuntimeError, match='BMRB_API_CONFIG'):
        bmrb_db.read_links(Settings(bmrb_api_config=tmp_path / 'none.json'))


def test_temperature_and_field_rules(settings):
    """ The rules shared with the API's semantics.py and dbloader's web.temperature_k: a unit written in
    the value wins over the units tag, and a decimal comma is read as a point. """

    from reboxitory.stages.bmrb_shifts import _field_strength_mhz, _temperature_k

    with psycopg.connect(dbname=DATABASE) as conn:
        def value_of(expression, **params):
            return float(conn.execute('SELECT ' + expression, params).fetchone()[0])

        temperature = _temperature_k('%(v)s::text', '%(u)s::text')
        assert value_of(temperature, v='298 K', u='C') == 298.0
        assert value_of(temperature, v='25 C', u='K') == 298.15
        assert value_of(temperature, v='25', u='C') == 298.15
        assert value_of(temperature, v='298', u='K') == 298.0
        assert value_of(_field_strength_mhz('%(v)s::text'), v='600,13 MHz') == 600.13
        assert value_of(_field_strength_mhz('%(v)s::text'), v='14.1 T') == 600.0


def test_shifts(release):
    _, con = release
    rows = con.execute("SELECT entry_id, assigned_chem_shift_list_id, shift_id, entity_assembly_id, entity_id, "
                       "comp_index_id, comp_id, atom_id, atom_type, value, ambiguity_code FROM bmrb_shifts "
                       "WHERE entry_id = '201' AND comp_index_id = 4 ORDER BY shift_id").fetchall()
    assert rows == [('201', 1, 5, 1, '1', 4, 'PHE', 'HB2', 'H', 3.01, 2), ('201', 1, 6, 1, '1', 4, 'PHE', 'HB3', 'H', 2.8, 2),
                    ('201', 1, 7, 1, '1', 4, 'PHE', 'HD1', 'H', 7.1, 3), ('201', 1, 8, 1, '1', 4, 'PHE', 'HD2', 'H', 7.1, 3)]
    # Every protein entry, linked or not; nucleic acids and non-numbers left out
    assert con.execute("SELECT entry_id, count(*) FROM bmrb_shifts GROUP BY 1 ORDER BY 1").fetchall() == \
        [('201', 11), ('206', 2)]
    assert con.execute("SELECT entry_id, count(*), max(entity_length) FROM bmrb_sequences GROUP BY 1 "
                       "ORDER BY 1").fetchall() == [('201', 76, 76), ('202', 2, 2), ('206', 2, 2)]


def test_order_parameters(release):
    _, con = release
    rows = con.execute("SELECT entry_id, order_parameter_list_id, sample_condition_list_id, comp_index_id, comp_id, "
                       "atom_id, vector, s2, s2_err, tau_e, tau_e_units, rex_units, rex_field_strength, model_fit "
                       "FROM bmrb_order_parameters ORDER BY comp_index_id, atom_id").fetchall()
    assert rows == [
        ('201', 1, 1, 2, 'GLN', 'CB', None, 0.8, 0.01, None, 'ps', 's-1', '600 MHz', None),
        ('201', 1, 1, 3, 'ILE', 'CD1', 'CG1-CD1', 0.62, 0.01, None, 'ps', 's-1', '600 MHz', None),
        ('201', 1, 1, 3, 'ILE', 'HG2', 'CB-CG2', 0.71, 0.01, None, 'ps', 's-1', '600 MHz', None),
        ('201', 1, 1, 3, 'ILE', 'N', 'N-H', 0.86, 0.01, 25.0, 'ps', 's-1', '600 MHz', '2'),
        ('201', 1, 1, 4, 'PHE', 'N', 'N-H', None, 0.01, None, 'ps', 's-1', '600 MHz', None)]
    names = [d[0] for d in con.execute('SELECT * FROM bmrb_order_parameters LIMIT 0').description]
    from reboxitory.stages.bmrb_shifts import TABLES as STEP_TABLES
    assert names == [c[0] for c in STEP_TABLES['bmrb_order_parameters']['columns']]
    # Mapped to 1UBQ, ready to join bond_order on its vector
    mapped = con.execute("SELECT pdb_id, label_seq_id, atom_id, vector FROM bmrb_order_parameters_mapped "
                         "WHERE list_contains(match_types, 'exact') ORDER BY label_seq_id, atom_id").fetchall()
    assert ('1UBQ', 3, 'N', 'N-H') in mapped and ('1UBQ', 3, 'CD1', 'CG1-CD1') in mapped


def test_order_parameter_vectors():
    from reboxitory.stages import bmrb_shifts, ensembles

    vectors = {(c, a): v for c, a, v in bmrb_shifts.order_parameter_vectors()}
    # Every methyl axis bond_order has, by its carbon and its protons
    for comp, axes in ensembles.SIDECHAIN_VECTORS.items():
        for vector, kind, _, carbon in axes:
            if comp != 'MSE':
                assert vectors[(comp, carbon)] == vector and vectors[(comp, 'H' + carbon[1:] + '1')] == vector
    assert ('PRO', 'N') not in vectors and ('GLY', 'CA') not in vectors and vectors[('THR', 'HG2')] == 'CB-CG2'
    assert ('THR', 'HG1') not in vectors  # Thr HG1 is the hydroxyl
    assert vectors[('ALA', 'HB')] == 'CA-CB' and vectors[('MET', 'HE')] == 'SD-CE'


def test_shift_lists(release):
    _, con = release
    rows = {r[1]: r for r in con.execute(
        "SELECT entry_id, assigned_chem_shift_list_id, ph, temperature_k, temperature_raw, temperature_flag, pressure, "
        "pressure_units, ionic_strength, ionic_strength_units, field_strengths_mhz, field_strength_source, "
        "experiment_count, n_shifts FROM bmrb_shift_lists WHERE entry_id = '201'").fetchall()}
    assert rows[1][2:] == (7.0, 298.15, '25 C', None, 1.0, 'atm', 150.0, 'mM', [600.0], 'shift list experiments', 1, 10)
    # No experiments linked: every spectrometer of the entry, 18.8 T as MHz
    assert rows[2][2:4] == (5.5, 310.0)
    assert rows[2][10:13] == ([600.0, 800.0], 'all spectrometers in the entry', 0)
    flagged = con.execute("SELECT temperature_k, temperature_flag FROM bmrb_shift_lists WHERE entry_id = '206'").fetchone()
    assert flagged[0] == 5.0 and 'probably' in flagged[1]
    assert con.execute("SELECT n_shifts FROM bmrb_shift_lists WHERE entry_id = '205'").fetchone() == (0,)


def test_ph_scales(release):
    _, con = release
    rows = {(r[0], r[1]): r[2:] for r in con.execute(
        "SELECT entry_id, assigned_chem_shift_list_id, ph, ph_deposited, ph_deposited_type, ph_scale, "
        "ph_scale_assumed, ph_conversion, solvent_systems, solvent_source, d2o_only FROM bmrb_shift_lists "
        "WHERE entry_id IN ('201', '207', '208')").fetchall()}
    # An H2O sample: as deposited
    assert rows[('201', 1)] == (7.0, 7.0, 'pH', 'pH', False, 'as deposited', ['90% H2O/10% D2O'],
                                'shift list experiments', False)
    # "pH" in a D2O sample: taken as pH*, converted with Krężel & Bal
    assert rows[('207', 1)][0] == pytest.approx(0.929 * 6.5 + 0.42)
    assert rows[('207', 1)][1:] == (6.5, 'pH', 'pH*', True, 'krezel_bal_2004', ['100% D2O'],
                                    'shift list experiments', True)
    # Labelled pH*: converted, not assumed
    assert rows[('207', 2)][0] == pytest.approx(0.929 * 7.0 + 0.42) and rows[('207', 2)][3:5] == ('pH*', False)
    # Labelled pD by its unit: back to pH* (Glasoe & Long), then Krężel & Bal; "... or 100% D2O" names two
    #  D2O fractions, so not D2O-only
    assert rows[('207', 3)][0] == pytest.approx(0.929 * (7.4 - 0.40) + 0.42)
    assert rows[('207', 3)][3:6] == ('pD', False, 'glasoe_long_1960+krezel_bal_2004')
    assert rows[('207', 3)][8] is False
    # No samples linked: the entry's, one of which is H2O, so not D2O-only; "pH*" units count
    assert rows[('208', 1)][:6] == (6.0, 6.0, 'pH', 'pH', False, 'as deposited')
    assert rows[('208', 1)][6:] == (['95% H2O/5% D2O', 'D2O'], 'all samples in the entry', False)
    assert rows[('208', 2)][0] == pytest.approx(0.929 * 5.0 + 0.42) and rows[('208', 2)][3:5] == ('pH*', False)
    # No pH deposited: every pH column empty
    assert con.execute("SELECT ph, ph_scale, ph_scale_assumed, ph_conversion FROM bmrb_shift_lists "
                       "WHERE entry_id = '206'").fetchone() == (None, None, False, None)
    assert con.execute("SELECT conversion, slope, intercept FROM ph_conversions").fetchall() == \
        [('krezel_bal_2004', 0.929, 0.42), ('glasoe_long_1960', 1.0, -0.40)]


def test_shifts_with_geometry(release):
    path, con = release
    # One query from a shift to the structure: Phe45's ring protons in 1UBQ, through the view
    rows = con.execute("""
SELECT s.atom_id, s.value, s.ambiguity_code, c.auth_asym_id, p.auth_seq_id, p.g_phe_assembly IS NOT NULL
FROM bmrb_shifts_mapped AS s
JOIN chains AS c ON c.pdb_id = s.pdb_id AND c.entity_id = s.pdb_entity_id
JOIN ring_protons AS p ON p.pdb_id = c.pdb_id AND p.label_asym_id = c.label_asym_id
 AND p.label_seq_id = s.label_seq_id AND p.atom = s.atom_id
WHERE s.entry_id = '201' AND s.comp_index_id = 45 AND list_contains(s.match_types, 'exact')
ORDER BY 1""").fetchall()
    assert rows == [('HD1', 7.3, 1, 'A', 45, True), ('HD2', 6.5, 1, 'A', 45, True)]
    # The view is not exported as Parquet (its tables are)
    assert (path / 'parquet' / 'bmrb_shifts.parquet').exists()
    assert not (path / 'parquet' / 'bmrb_shifts_mapped.parquet').exists()
    info = json.loads((path / 'release.json').read_text())
    assert info['release_steps']['bmrb_shifts']['bmrb_shifts']['rows'] == 13
    # Views aren't counted at release time (counting one runs its join)
    assert 'bmrb_shifts_mapped' not in info['counts'] and info['counts']['bmrb_shifts'] == 13
    assert con.execute('SELECT count(*) FROM bmrb_shifts_mapped').fetchone()[0] == 10 + 1  # 201's, one PDB entity


def test_nucleic_shifts(release):
    """ The RNA's shifts are in tables of their own, mapped to the RNA's PDB residues and what they touch. """

    path, con = release
    assert con.execute("SELECT count(*) FROM bmrb_shifts WHERE entry_id = '205'").fetchone()[0] == 0
    assert con.execute("SELECT count(*) FROM bmrb_residue_map WHERE entry_id = '205'").fetchone()[0] == 0
    rows = con.execute("""SELECT comp_index_id, comp_id, atom_id, value, pdb_id, label_seq_id, pdb_comp_id, identical,
        match_types FROM bmrb_nucleic_shifts_mapped ORDER BY 1""").fetchall()
    assert rows == [(2, 'G', "H1'", 5.8, '2KOC', 1, 'G', True, ['author']), (7, 'U', 'H6', 7.7, '2KOC', 6, 'U', True, ['author']),
                    (10, 'G', 'H8', 7.8, '2KOC', 9, 'G', True, ['author'])]
    # From a shift to the structure: G9 H8 (10 in BMRB), and the U it pairs with in the loop
    pair = con.execute("""
SELECT DISTINCT s.value, h.b_comp_id, h.b_auth_seq_id, h.b_atom, count(DISTINCT h.model)
FROM bmrb_nucleic_shifts_mapped AS s
JOIN nucleic_chains AS c ON c.pdb_id = s.pdb_id AND c.entity_id = s.pdb_entity_id
JOIN nucleic_hbonds AS h ON h.pdb_id = c.pdb_id AND h.a_label_asym_id = c.label_asym_id AND h.a_label_seq_id = s.label_seq_id
WHERE s.atom_id = 'H8' AND h.a_atom = 'N1' AND h.a_role = 'donor' AND h.distance <= 3.5 AND h.angle >= 120
GROUP BY ALL""").fetchall()
    assert pair == [(7.8, 'U', 6, 'O2', 5)]
    # The README's examples about nucleic acids are valid queries
    sections = [README.read_text().split('\n### %s\n' % title)[1].split('\n### ')[0]
                for title in ('Nucleic acids', 'NMR restraints')]
    examples = re.findall('```sql\n(.*?)```', ''.join(sections), re.DOTALL)
    assert len(examples) == 3
    for example in examples:
        con.execute(example).fetchall()
    info = json.loads((path / 'release.json').read_text())['release_steps']['nucleic_shifts']
    assert (info['shifts'], info['entities'], info['entities_mapped']) == (3, 1, 1)


def test_nucleic_residue_map():
    from reboxitory.stages.nucleic_shifts import residue_map

    links = [{'entry_id': '1', 'entity_id': None, 'pdb_id': '1ABC', 'match_type': 'exact'},
             {'entry_id': '1', 'entity_id': '2', 'pdb_id': '1ABC', 'match_type': 'author'},
             {'entry_id': '1', 'entity_id': None, 'pdb_id': '9ZZZ', 'match_type': 'exact'}]
    strands = ['DC', 'DG', 'DT', 'DA', 'DG'], ['DC', 'DT', 'DA', 'DC', 'DG']
    bmrb = {('1', str(n)): list(enumerate(strand, 1)) for n, strand in enumerate(strands, 1)}
    rows = residue_map(links, bmrb, {'1ABC': {'3': strands[1], '4': strands[0], '5': strands[1], '6': ['DA'] * 5}})
    # Each strand to its own, and to both where the PDB entry has it as two entities
    assert {(r['entity_id'], r['pdb_entity_id']) for r in rows} == {('1', '4'), ('2', '3'), ('2', '5')}
    assert all(r['identical'] and r['comp_index_id'] == r['label_seq_id'] and r['identity'] == 1 for r in rows)
    assert {tuple(r['match_types']) for r in rows if r['entity_id'] == '2'} == {('exact', 'author')}
    # A modified nucleotide counts as its parent; a different sequence isn't mapped
    rows = residue_map(links[:1], {('1', '1'): list(enumerate(['G', 'PSU', 'C', 'A'], 1))},
                       {'1ABC': {'1': ['G', 'U', 'C', 'A'], '2': ['C', 'C', 'C', 'C']}})
    assert [(r['bmrb_comp_id'], r['pdb_comp_id'], r['identical']) for r in rows][1] == ('PSU', 'U', True)
    assert {r['pdb_entity_id'] for r in rows} == {'1'}


def test_reference_tables(release):
    _, con = release
    # Without DSSP, only the totals; the mapped subset has 201's shifts
    assert con.execute("SELECT n FROM shift_statistics WHERE subset = 'mapped' AND comp_id = 'ILE' AND atom_id = 'CA' "
                       "AND dssp IS NULL").fetchone() == (2,)
    pairs = con.execute("SELECT comp_index_id, atom1, difference, ambiguity_code1 FROM shift_pairs "
                        "WHERE entry_id = '201' ORDER BY 1, 2").fetchall()
    assert pairs == [(2, 'HE21', pytest.approx(0.7), 2), (4, 'HB2', pytest.approx(0.21), 2), (4, 'HD1', 0.0, 3),
                     (45, 'HD1', pytest.approx(0.8), 1)]
    # One row per shift and random-coil source
    assert con.execute("SELECT count(*), count(*) FILTER (WHERE is_default) FROM shift_random_coil "
                       "WHERE entry_id = '206'").fetchone() == (4, 2)
