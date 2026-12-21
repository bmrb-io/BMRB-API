""" Shared test setup. """

import gzip
import io
from pathlib import Path

import pytest

CLUSTER_DATA = Path(__file__).parent / 'data' / 'a-scale'


class FakeResponse(io.BytesIO):
    def __init__(self, data: bytes, last_modified: str):
        super().__init__(data)
        self.headers = {'Last-Modified': last_modified}


def serve_clusters(url: str, last_modified: str = 'Sat, 05 Dec 2026 23:48:59 GMT') -> FakeResponse:
    """ The RCSB's cluster files, from excerpts in tests/data/a-scale (the lines with the test
    entries' entities, and the last line of each file). """

    name = url.rsplit('/', 1)[-1]
    return FakeResponse(gzip.decompress((CLUSTER_DATA / (name + '.gz')).read_bytes()), last_modified)


@pytest.fixture(autouse=True, scope='session')
def offline_clusters():
    """ No test downloads the RCSB's sequence clusters (stages/clusters.py): they come from the
    excerpts. Session-wide, so that module fixtures building releases get them too. """

    from reboxitory.stages import clusters

    patch = pytest.MonkeyPatch()
    patch.setattr(clusters, '_open', serve_clusters)
    yield
    patch.undo()
