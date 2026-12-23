""" Converting original restraint files (mr_convert.py, mr_worker.py, stages/mr_conversions.py). The parser,
wwpdb.utils.nmr, is replaced by fake_mr_python.py, but for test_parser, which runs if
REBOXITORY_MR_PYTHON is a Python that has it. """

import gzip
import json
import os
import shutil
from pathlib import Path

import duckdb
import gemmi
import pynmrstar
import pytest

from reboxitory import cli, mr_convert
from reboxitory.archive import Archive
from reboxitory.config import Settings
from reboxitory.ingest import entry_work_dir, process_entries
from reboxitory.stages import ReleaseContext, mr_conversions, restraints

DATA = Path(__file__).parent / 'data'
FIXTURES = DATA / 'h-restraints'
REAL_PYTHON = os.environ.get('REBOXITORY_MR_PYTHON')
CIF = DATA / '1L2Y.cif.gz'


def _structure(path: Path) -> gemmi.Structure:
    return restraints.deposited_structure(gemmi.cif.read(str(path)).sole_block())


@pytest.fixture
def settings(tmp_path):
    """ An archive with 1L2Y and an original restraint file, and no other. """

    data = tmp_path / 'archive' / 'pub' / 'pdb' / 'data'
    divided = data / 'structures' / 'divided'
    for name in ('mmCIF', 'nmr_restraints'):
        (divided / name / 'l2').mkdir(parents=True)
    shutil.copy(CIF, divided / 'mmCIF' / 'l2' / '1l2y.cif.gz')
    (data / 'monomers').mkdir()
    components = {value for row in gemmi.cif.read(str(CIF)).sole_block().find(['_chem_comp.id']) for value in row}
    with gzip.open(data / 'monomers' / 'components.cif.gz', 'wt') as handle:
        for name in sorted(components | {'ZZZ'}):
            handle.write('data_%s\n#\n_chem_comp.id %s\n' % (name, name))
    out = Settings(data_dir=tmp_path / 'data', archive=tmp_path / 'archive', workers=1, mr_timeout=60,
                   mr_python=str(Path(__file__).with_name('fake_mr_python.py')))
    _write_mr(out, 'restraints\n')
    return out


def _mr_path(settings: Settings) -> Path:
    return settings.archive / 'pub/pdb/data/structures/divided/nmr_restraints/l2/1l2y.mr.gz'


def _write_mr(settings: Settings, text: str) -> None:
    _mr_path(settings).write_bytes(gzip.compress(text.encode()))


def test_comment_stray_text():
    text = ('*HEADER\n# a comment wrapped\nonto a second line\n &rst\n  iat=1,2, r1=1.8,\n  r2=2.0, &end\nNOTE these\n'
            '&rst iat=3,4, /\n\n   ATOM      1  N\nATOM      1  N   ASN A   1\n')
    assert mr_convert.comment_stray_text(text) == (
        '*HEADER\n# a comment wrapped\n# onto a second line\n &rst\n  iat=1,2, r1=1.8,\n  r2=2.0, &end\n# NOTE these\n'
        '&rst iat=3,4, /\n\n# ATOM      1  N\nATOM      1  N   ASN A   1\n')
    # Nothing to change, and not AMBER's format
    assert mr_convert.comment_stray_text('# a comment\n&rst iat=1,2, &end\n') is None
    assert mr_convert.comment_stray_text('assign (resid 1 and name HA) (resid 2 and name HN) 3.0 0.5 0.5\n') is None


def _entry(rows: list) -> pynmrstar.Entry:
    """ rows: (comp, atom, author's atom name) of the first atom of each distance restraint. """

    frame = pynmrstar.Saveframe.from_scratch('distances', '_Gen_dist_constraint_list')
    frame.add_tag('Sf_category', 'general_distance_constraints')
    frame.add_tag('ID', '1')
    loop = pynmrstar.Loop.from_scratch('_Gen_dist_constraint')
    loop.add_tag(['ID'] + ['%s_%d' % (tag, n) for n in (1, 2) for tag in ('Comp_ID', 'Atom_ID', 'Auth_atom_ID',
                                                                        'Auth_atom_name')])
    for n, (comp, atom, author) in enumerate(rows, 1):
        loop.add_data([str(n), comp, atom, atom, author, 'G', 'H8', 'H8', 'H8'])
    frame.add_loop(loop)
    entry = pynmrstar.Entry.from_scratch('test')
    entry.add_saveframe(frame)
    return entry


def test_correct_atom_names():
    rows = [('A', "HO2'", "H2''"), ('U', "HO2'", "HO2'"), ('DA', "H2''", "H2''")]
    atoms = lambda entry: [row[2:4] for row in entry.get_loops_by_category('_Gen_dist_constraint')[0].data]
    entry = _entry(rows)
    assert mr_convert.correct_atom_names(entry) == {"RNA H2'': HO2' -> H2'": 1}
    assert atoms(entry) == [["H2'"] * 2, ["HO2'"] * 2, ["H2''"] * 2]
    # A file that also has H2' means something else by H2''
    entry = _entry(rows + [('C', "H2'", "H2'")])
    assert mr_convert.correct_atom_names(entry) == {}
    assert atoms(entry)[0] == ["HO2'"] * 2


def test_check_and_keep(tmp_path):
    path = FIXTURES / '1l2y_nmr-data.str.gz'
    rows = restraints.restraint_rows('1L2Y', path, _structure(CIF))
    [group], members = mr_convert.check(rows)
    assert (group['chains'], group['n_restraints'], group['kept'], group['reason']) == (['A'], 169, True, None)
    assert group['fit'] > 0.95 and group['placement'] > 0.95 and group['n_checked'] == 169

    upper = [row['upper'] for row in rows['distance_restraints']]
    far = lambda row: abs(row['p1_label_seq_id'] - row['p2_label_seq_id']) > 1
    # Missed by a little: a poor fit, in the right place
    for row in rows['distance_restraints']:
        row['upper'] = row['d_min'] - 1
    [group], _ = mr_convert.check(rows)
    assert group['fit'] < 0.2 and group['placement'] > 0.7 and group['kept']
    # Only those reaching past the next residue count for placement
    for row, value in zip(rows['distance_restraints'], upper):
        row['upper'] = -1.0 if far(row) else value
    [group], members = mr_convert.check(rows)
    assert group['fit'] > 0.5 and group['placement'] < 0.1 and not group['kept']
    assert group['reason'] == 'not satisfied by the models'
    # Atoms not found: nothing to go by
    for row in rows['distance_restraints']:
        row['distances'] = None
    [group], members = mr_convert.check(rows)
    assert group['fit'] is None and not group['kept'] and group['reason'].startswith('cannot be checked')
    entry = mr_convert.keep_groups(restraints.read_star(path), [group], members)
    assert [frame.category for frame in entry] == ['assembly']


def test_check_torsions_and_rdcs(tmp_path):
    """ Torsion angles by their ranges; RDCs, which can't be checked, are kept. What is written reads the
    same as before. """

    path, coordinates = FIXTURES / '2m76_nmr-data.str.gz', _structure(FIXTURES / '2M76.cif.gz')
    rows = restraints.restraint_rows('2M76', path, coordinates)
    groups, members = mr_convert.check(rows)
    assert [(g['kind'], g['list_id'], g['n_restraints'], g['kept']) for g in groups] == [
        ('torsion', 1, 52, True), ('rdc', 1, 24, True), ('rdc', 2, 24, True), ('rdc', 3, 22, True)]
    # Torsion angles and RDCs go by their chain's distances too
    chain = rows['torsion_restraints'][0]['p1_label_asym_id']
    distances = [{'list_id': 1, 'restraint_id': n, 'upper': 5.0, 'lower': None, 'distances': [30.0],
                  'p1_label_asym_id': chain, 'p1_label_seq_id': 1, 'p2_label_asym_id': chain, 'p2_label_seq_id': 9}
                 for n in range(5)]
    listed = dict(rows['restraint_lists'][0], kind='distance', list_id=1)
    with_distances, _ = mr_convert.check(dict(rows, distance_restraints=distances,
                                              restraint_lists=rows['restraint_lists'] + [listed]))
    assert [g['kept'] for g in with_distances] == [False] * 5
    assert with_distances[1]['reason'].startswith('the distance restraints of the chain')
    # A torsion fit of 0.8: enough only if the chain's distances are where they should be
    torsions = [dict(row, violations=[0.0] * 8 + [90.0] * 2) for row in rows['torsion_restraints']]
    [group, *_], _ = mr_convert.check(dict(rows, torsion_restraints=torsions))
    assert (group['fit'], group['kept'], group['reason']) == (0.8, False, 'not satisfied by the models')
    right = [dict(row, distances=[4.0]) for row in distances] + [dict(distances[0], list_id=2)]
    groups, _ = mr_convert.check(dict(rows, torsion_restraints=torsions, distance_restraints=right, restraint_lists=(
        rows['restraint_lists'] + [listed, dict(listed, list_id=2)])))
    assert [(g['kind'], g['kept']) for g in groups[:3]] == [('distance', True), ('distance', False), ('torsion', False)]
    groups, _ = mr_convert.check(dict(rows, torsion_restraints=torsions, distance_restraints=right[:5],
                                      restraint_lists=rows['restraint_lists'] + [listed]))
    assert [(g['kind'], g['kept']) for g in groups[:2]] == [('distance', True), ('torsion', True)]
    groups, members = mr_convert.check(rows)
    groups[2]['kept'] = False
    star = str(mr_convert.keep_groups(restraints.read_star(path), groups, members))
    again = mr_convert._measure('2M76', star, tmp_path, coordinates)
    assert {row['source'] for row in again['torsion_restraints']} == {'mr_converted'}
    without = lambda table: [{k: v for k, v in row.items() if k != 'source'} for row in table]
    assert without(again['torsion_restraints']) == without(rows['torsion_restraints'])
    assert without(again['rdc_restraints']) == without(r for r in rows['rdc_restraints'] if r['list_id'] != 2)


def test_drop_chirality():
    coordinates = _structure(CIF)
    row = lambda n, seq, *atoms: dict({'list_id': 1, 'restraint_id': n}, **{
        name: value for i, atom in enumerate(atoms, 1) for name, value in (
            ('p%d_label_asym_id' % i, 'A'), ('p%d_label_seq_id' % i, seq), ('p%d_atom_id' % i, atom))})
    torsions = [row(1, 6, 'N', 'CA', 'CB', 'CG'), row(2, 6, 'H', 'N', 'CA', 'HA'), row(5, 6, 'N', 'CA', 'XX', 'CG')]
    chirality = [row(3, 6, 'N', 'C', 'HA', 'CB'), row(4, 6, 'CA', 'CG', 'HB2', 'HB3')]
    rows = {'torsion_restraints': torsions + chirality}
    assert mr_convert.drop_chirality(rows, coordinates) == 2
    assert rows['torsion_restraints'] == torsions


def test_convert_and_ingest(settings, monkeypatch):
    """ From the original file to the tables: converted once, again when something changed, and removed
    when the archive has a better file. """

    archive = Archive(settings)
    assert restraints.sources(archive, '1L2Y') == []
    [record] = mr_convert.convert_all(settings)
    converted, record_file = mr_convert.output_paths(settings, '1L2Y')
    assert record['status'] == 'converted' and record['message'] is None and len(record['attempts']) == 1
    assert record['problems']['counts'] == {'unsupported_mr_data': 2}
    assert json.loads(record_file.read_text()) == record
    assert restraints.sources(archive, '1L2Y') == [converted]
    assert not list((settings.cache_dir / 'mr-work').iterdir())
    components = settings.cache_dir / 'mr-components'
    assert (components / 'T' / 'TRP' / 'TRP.cif').exists() and not (components / 'Z').exists()

    process_entries(settings, ['1L2Y'], use_dssp=False, use_reduce=False)
    work = entry_work_dir(settings, '1L2Y')
    con = duckdb.connect()
    count = lambda: con.execute("SELECT source, count(*), count(DISTINCT restraint_id) FROM '%s' GROUP BY 1"
                                % (work / 'distance_restraints.parquet')).fetchall()
    assert count() == [('mr_converted', 229, 169)]

    # Unchanged: not converted again. A new parser version: converted, but the same result is not a new file
    assert mr_convert.convert_all(settings) == [record]
    before = converted.stat().st_mtime_ns
    monkeypatch.setenv('FAKE_MR_VERSION', '0.2')
    [newer] = mr_convert.convert_all(settings)
    assert newer['key']['parser_version'] == '0.2' and converted.stat().st_mtime_ns == before
    # A changed original
    _write_mr(settings, 'these are wrong\n')
    [record] = mr_convert.convert_all(settings)
    assert record['status'] == 'rejected' and not converted.exists() and restraints.sources(archive, '1L2Y') == []

    # The archive gets a file of its own: ours goes
    _write_mr(settings, 'restraints again\n')
    assert mr_convert.convert_all(settings)[0]['status'] == 'converted'
    other = archive.mmcif_dir.parent
    # Another entry that still needs converting, so that there is something to do
    (other / 'nmr_restraints' / 'm7').mkdir()
    (other / 'mmCIF' / 'm7').mkdir()
    shutil.copy(_mr_path(settings), other / 'nmr_restraints' / 'm7' / '2m76.mr.gz')
    shutil.copy(FIXTURES / '2M76.cif.gz', other / 'mmCIF' / 'm7' / '2m76.cif.gz')
    (other / 'nmr_data' / 'l2').mkdir(parents=True)
    shutil.copy(FIXTURES / '1l2y_nmr-data.str.gz', other / 'nmr_data' / 'l2' / '1l2y_nmr-data.str.gz')
    assert list(mr_convert.candidates(archive)) == ['2M76']
    mr_convert.convert_all(settings)
    assert not converted.exists() and not record_file.exists()


def _error_file() -> bytes:
    """ An nmr_restraints_v2 file whose conversion failed: a restraint list with only errors. """

    return gzip.compress(b"""data_1l2y
save_distances
   _Gen_dist_constraint_list.Sf_category  general_distance_constraints
   _Gen_dist_constraint_list.ID           1
   loop_
      _Gen_dist_constraint_conv_err.ID
      _Gen_dist_constraint_conv_err.Conv_error_note
     1 "Not handling restraint 1"
   stop_
save_
""")


@pytest.mark.parametrize('content', [_error_file(), gzip.compress(b''), b'', b'not gzip', _error_file()[:60]])
def test_has_no_restraints(tmp_path, content):
    path = tmp_path / '1l2y_mr.str.gz'
    path.write_bytes(content)
    assert not restraints.has_restraints(path)
    [row] = restraints.restraint_rows('1L2Y', path, None)['restraint_lists']
    assert row['kind'] is None and row['error']


def test_has_restraints(tmp_path):
    for path in FIXTURES.glob('*.str.gz'):
        assert restraints.has_restraints(path) == any(
            row['kind'] for row in restraints.restraint_rows(
                path.name[:4].upper(), path, _structure(CIF))['restraint_lists']), path
    # A tag across two of the pieces it is read in
    path = tmp_path / 'long.str.gz'
    path.write_bytes(gzip.compress(b'#' * ((1 << 18) - 10) + b'\n   _RDC_constraint.ID\n'))
    assert restraints.has_restraints(path)
    with pytest.raises(OSError):  # The disk's problem: not a file without restraints
        restraints.has_restraints(tmp_path / 'missing.str.gz')


def test_replaces_failed_conversion(settings):
    """ An entry whose file from wwPDB has no restraints is converted, and ours is used until wwPDB's changes. """

    archive = Archive(settings)
    theirs = archive.mmcif_dir.parent / 'nmr_restraints_v2' / 'l2' / '1l2y_mr.str.gz'
    theirs.parent.mkdir(parents=True)
    theirs.write_bytes(_error_file())
    assert restraints.sources(archive, '1L2Y') == [theirs]
    [record] = mr_convert.convert_all(settings)
    converted, _ = mr_convert.output_paths(settings, '1L2Y')
    assert record['status'] == 'converted' and record['key']['replaces'] == restraints.file_stamp(theirs)
    assert restraints.sources(archive, '1L2Y') == [converted]
    assert mr_convert.convert_all(settings) == [record]

    # wwPDB's newer file is used at once, before convert-mr has run again
    better = archive.mmcif_dir.parent / 'nmr_data' / 'l2' / '1l2y_nmr-data.str.gz'
    better.parent.mkdir(parents=True)
    shutil.copy(FIXTURES / '1l2y_nmr-data.str.gz', better)
    assert restraints.sources(archive, '1L2Y') == [better]
    assert mr_convert.candidates(archive) == {}


def test_archive_without_originals(settings):
    """ A missing directory (not mirrored, not mounted) is an error, and removes nothing. """

    mr_convert.convert_all(settings)
    converted, _ = mr_convert.output_paths(settings, '1L2Y')
    _mr_path(settings).unlink()
    with pytest.raises(RuntimeError, match='No original restraint file'):
        mr_convert.convert_all(settings)
    shutil.rmtree(_mr_path(settings).parents[1])
    with pytest.raises(RuntimeError, match='mirror it'):
        mr_convert.convert_all(settings)
    assert converted.exists()


@pytest.mark.parametrize('text, status, message, attempts', [
    # Refused, then converted with the stray text commented out
    ('&rst iat=1,2, &end\nstray text\n', 'converted', None, [None, 'stray text commented out']),
    # Refused, and not a format whose text can be cleaned
    ('stray text\n', 'none', 'No restraints found', [None]),
    ('crash\n', 'failed', 'The parser died', [None]),
    ('sleep\n', 'failed', 'Not finished after 2 s', [None]),
])
def test_attempts(settings, text, status, message, attempts):
    _write_mr(settings, text)
    if 'sleep' in text:
        settings.mr_timeout = 2
    [record] = mr_convert.convert_all(settings)
    assert record['status'] == status and [a['changed'] for a in record['attempts']] == attempts
    assert record['message'] is None if message is None else record['message'].startswith(message)
    assert mr_convert.output_paths(settings, '1L2Y')[0].exists() == (status == 'converted')


def test_seeds(settings):
    """ The parser's result can depend on the hash seed: others are tried if most of the file is lost. """

    [record] = mr_convert.convert_all(settings)
    assert [one['seed'] for one in record['seeds']] == [0]
    _write_mr(settings, 'unlucky\n')
    [record] = mr_convert.convert_all(settings)
    assert record['status'] == 'converted' and record['attempts'][0]['seed'] == 1
    assert [(one['seed'], one['status'], one['kept']) for one in record['seeds']] == [
        (0, 'rejected', 0), (1, 'converted', 169), (2, 'rejected', 0)]
    assert mr_convert.output_paths(settings, '1L2Y')[0].exists()
    # All the same: the first stays
    _write_mr(settings, 'wrong\n')
    [record] = mr_convert.convert_all(settings)
    assert record['status'] == 'rejected' and record['attempts'][0]['seed'] == 0 and len(record['seeds']) == 3
    assert mr_convert.convert_all(settings) == [record]


def test_records_without_seeds(settings):
    """ Files converted before there were seeds are done again if most was lost, and only then. """

    for text, again in (('restraints\n', False), ('unlucky\n', True), ('crash\n', False)):
        _write_mr(settings, text)
        mr_convert.convert_all(settings)
        record_file = mr_convert.output_paths(settings, '1L2Y')[1]
        record = json.loads(record_file.read_text())
        del record['seeds']
        if again:
            record.update(status='partly', groups=[dict(record['groups'][0], n_restraints=35, kept=True),
                                                   dict(record['groups'][0], n_restraints=46, kept=False)])
        record_file.write_text(json.dumps(record))
        [new] = mr_convert.convert_all(settings)
        assert ('seeds' in new) == again
        if again:
            assert new['status'] == 'converted' and mr_convert.counts(new)['distance'] == 169


def test_problems(tmp_path):
    """ The parser's report: items are records, or now and then only a text (1PJF, 5OEO). """

    assert mr_convert._problems(tmp_path) == {'counts': {}, 'examples': []}
    (tmp_path / 'log.json').write_text(json.dumps({
        'error': {'total': 3, 'format_issue': [{'description': 'one\ntwo\n'}, 'three']}, 'warning': None}))
    assert mr_convert._problems(tmp_path) == {
        'counts': {'format_issue': 3}, 'examples': ['format_issue: one', 'format_issue: two', 'format_issue: three']}


def test_no_parser(settings):
    settings.mr_python = '/nonexistent/python'
    with pytest.raises(RuntimeError, match='requirements-mr.txt'):
        mr_convert.convert_all(settings)


def test_release_step(settings, tmp_path):
    [record] = mr_convert.convert_all(settings)
    tables = {}
    ok = {'1L2Y': {'status': 'ok'}}
    for name, results, source, kind in (('used', ok, 'mr_converted', 'distance'), ('other file', ok, 'nmr_data', 'distance'),
                                        ('other file without restraints', ok, 'nmr_data', None),
                                        ('not in the release', {}, None, None)):
        con = duckdb.connect()
        con.execute('CREATE TABLE restraint_lists (pdb_id VARCHAR, source VARCHAR, kind VARCHAR)')
        if source:
            con.execute('INSERT INTO restraint_lists VALUES (?, ?, ?)', ['1L2Y', source, kind])
        mr_conversions.run(ReleaseContext(con=con, settings=settings, results=results, bmrb=None, building=tmp_path))
        tables[name] = [con.execute('SELECT * FROM %s' % table).fetchall() for table in mr_conversions.TABLES]
    assert tables['other file'] == tables['not in the release'] == [[], []]
    assert tables['other file without restraints'] == tables['used']
    [[conversion], [group]] = tables['used']
    assert conversion[:7] == ('1L2Y', 'converted', None, 169, 0, 0, 2)
    assert group[:7] == ('1L2Y', 'distance', 1, 'NOE', '1l2y.mr', ['A'], 169) and group[10:] == (True, None)


def test_command(settings, tmp_path, monkeypatch, capsys):
    """ --ids into a directory of their own, and comparing two versions of the parser. """

    for name, value in (('PDB_ARCHIVE', settings.archive), ('REBOXITORY_DATA', settings.data_dir),
                        ('REBOXITORY_MR_PYTHON', settings.mr_python)):
        monkeypatch.setenv(name, str(value))
    ids = tmp_path / 'ids.txt'
    ids.write_text('1l2y\n')
    assert cli.main(['convert-mr', '--ids', str(ids)]) == 2  # not into the ingest's directory
    command = ['convert-mr', '--workers', '1', '--ids', str(ids)]
    assert cli.main(command + ['--output', str(tmp_path / 'old'), '--summary', str(tmp_path / 'old.json'),
                               '--keep-work', str(tmp_path / 'work')]) == 0
    assert (tmp_path / 'old' / 'l2' / '1l2y_mr-converted.str.gz').exists() and not settings.mr_converted.exists()
    assert (tmp_path / 'work' / '1l2y' / 'log.json').exists()
    assert json.loads((tmp_path / 'old.json').read_text())['entries']['1L2Y']['distance'] == 169
    capsys.readouterr()
    # The IDs can come from the summary
    assert cli.main(['convert-mr', '--workers', '1', '--ids', str(tmp_path / 'old.json'), '--output', str(tmp_path / 'same'),
                     '--compare', str(tmp_path / 'old.json')]) == 0
    assert capsys.readouterr().out.startswith('No differences')
    _write_mr(settings, 'wrong\n')
    assert cli.main(command + ['--output', str(tmp_path / 'new'), '--compare', str(tmp_path / 'old.json')]) == 0
    assert capsys.readouterr().out == ('1L2Y: status converted -> rejected, distance 169 -> 0, distance_left_out 0 -> '
                                       '169\n')


@pytest.mark.skipif(not REAL_PYTHON, reason='REBOXITORY_MR_PYTHON is not set')
def test_parser(settings):
    """ The real parser, on a small CYANA file. """

    settings.mr_python = REAL_PYTHON
    _write_mr(settings, ''.join('%4d %-4s %-5s %4d %-4s %-5s %8.2f\n' % row for row in (
        (3, 'TYR', 'HA', 6, 'TRP', 'H', 4.5), (3, 'TYR', 'HA', 6, 'TRP', 'QB', 4.0), (6, 'TRP', 'HE3', 7, 'LEU', 'HA', 5.5),
        (6, 'TRP', 'HZ2', 18, 'PRO', 'HA', 5.0), (6, 'TRP', 'HA', 9, 'ASP', 'HB2', 5.0), (2, 'LEU', 'HA', 5, 'GLN', 'H', 4.5),
        (4, 'ILE', 'HA', 7, 'LEU', 'H', 4.5), (6, 'TRP', 'HD1', 16, 'ARG', 'HA', 5.5))))
    [record] = mr_convert.convert_all(settings)
    assert record['status'] == 'converted' and mr_convert.counts(record)['distance'] == 8, record
