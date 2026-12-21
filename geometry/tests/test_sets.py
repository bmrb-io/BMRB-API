""" PISCES lists: finding the newest, downloading only into the PISCES directory, and working offline. """

import urllib.error

import pytest

from reboxitory import sets
from reboxitory.sets import PISCES_DOWNLOAD, parse_id_list, parse_pisces, resolve_pisces

PATTERN = 'cullpdb_pc25.0_res0.0-2.0_len40-10000_R0.25_Xray'
OLD = PATTERN + '_d2026_11_04_chains9200'
NEW = PATTERN + '_d2026_11_11_chains9228'
INDEX = ''.join('<a href="%s">x</a>' % name for name in
                [OLD, NEW, NEW + '.fasta', PATTERN.replace('pc25.0', 'pc50.0') + '_d2026_12_01_chains20000'])
LIST = 'PDBchain   len  method   resol   rfac  freerfac\n1UBQA  76  XRAY  1.80  0.176  NA\n7AF2AAA 379 XRAY 0.79 0.12 0.13\n'


@pytest.fixture
def site(monkeypatch):
    """ A fake PISCES site; records the URLs fetched. """

    fetched = []

    def fetch(url):
        fetched.append(url)
        if url == PISCES_DOWNLOAD:
            return INDEX
        if url.startswith(PISCES_DOWNLOAD):
            return LIST
        raise AssertionError(url)

    monkeypatch.setattr(sets, '_fetch', fetch)
    return fetched


def test_latest_is_downloaded_into_the_pisces_dir(tmp_path, site):
    pisces_dir = tmp_path / 'pisces'
    path = resolve_pisces('latest', pisces_dir, PATTERN)
    assert path == pisces_dir / NEW
    assert path.read_text() == LIST
    assert site == [PISCES_DOWNLOAD, PISCES_DOWNLOAD + NEW]
    # Nothing else was written, anywhere under tmp_path
    assert sorted(p.relative_to(tmp_path).as_posix() for p in tmp_path.rglob('*')) == ['pisces', 'pisces/' + NEW]


def test_a_list_already_there_is_reused(tmp_path, site):
    (tmp_path / NEW).write_text('already here\n')
    path = resolve_pisces('latest', tmp_path, PATTERN)
    assert path.read_text() == 'already here\n'
    assert site == [PISCES_DOWNLOAD]


def test_offline_uses_the_newest_local_list(tmp_path, monkeypatch):
    def offline(url):
        raise urllib.error.URLError('no network')

    monkeypatch.setattr(sets, '_fetch', offline)
    with pytest.raises(RuntimeError, match='holds no list'):
        resolve_pisces('latest', tmp_path, PATTERN)
    (tmp_path / OLD).write_text(LIST)
    (tmp_path / NEW).write_text(LIST)
    (tmp_path / (NEW + '.fasta')).write_text('>x\n')
    assert resolve_pisces('latest', tmp_path, PATTERN) == tmp_path / NEW


def test_urls_and_files(tmp_path, site):
    assert resolve_pisces(PISCES_DOWNLOAD + OLD, tmp_path, PATTERN) == tmp_path / OLD
    assert (tmp_path / OLD).exists()
    local = tmp_path / 'mine.txt'
    assert resolve_pisces(str(local), tmp_path / 'elsewhere', PATTERN) == local
    assert not (tmp_path / 'elsewhere').exists()


def test_parsing():
    chains = parse_pisces(LIST, 'list')
    assert [(c.pdb_id, c.auth_asym_id, c.resolution) for c in chains] == [('1UBQ', 'A', 1.8), ('7AF2', 'AAA', 0.79)]
    ids = parse_id_list('1d3z\n2K39 B  # comment\n\n# only a comment\n1UBQ_A\n', 'ids', 'bmrb')
    assert [(c.pdb_id, c.auth_asym_id) for c in ids] == [('1D3Z', None), ('2K39', 'B'), ('1UBQ', 'A')]


def test_a_url_source_is_named_by_its_last_part(monkeypatch):
    """ The name becomes a file name in the release's sets directory, so it can't hold a slash. """

    from reboxitory import sets

    monkeypatch.setattr(sets, '_fetch', lambda url: '1UBQ\n')
    text, name = sets.read_source('https://example.org/lists/nmr ids.txt?download=1')
    assert (text, name) == ('1UBQ\n', 'nmr_ids.txt')
    assert sets.read_source('https://example.org/')[1] == 'example.org'
