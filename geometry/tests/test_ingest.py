from reboxitory import PIPELINE_VERSION
from reboxitory.config import Settings
from reboxitory.ingest import prune_work


def test_prune_work_removes_earlier_versions(tmp_path):
    settings = Settings(data_dir=tmp_path)
    for version in range(1, PIPELINE_VERSION + 2):
        (settings.work_dir / ('v%d' % version) / 'ub' / '1UBQ').mkdir(parents=True)
    (settings.work_dir / 'notes').mkdir()

    prune_work(settings)

    assert sorted(p.name for p in settings.work_dir.iterdir()) == sorted(
        ['notes', 'v%d' % PIPELINE_VERSION, 'v%d' % (PIPELINE_VERSION + 1)])


def test_prune_work_without_work_dir(tmp_path):
    prune_work(Settings(data_dir=tmp_path))
