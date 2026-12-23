# Structure geometry (geometry/)

Read [TODO.md](TODO.md) first: it is the working plan for this directory and for the BMRB API's
MCP and `/tools` structure endpoints. Keep it current as you work: tick what you finish, update
your workstream's Status line, record decisions and surprises there.

- Python package `reboxitory` (Python 3.12+); tests: `python -m pytest` from this directory.
- New tables go in `reboxitory/stages/` (EntryStage per entry, ReleaseStep per release), not in
  `structure.py`/`ingest.py`/`schema.py`; read `reboxitory/stages/__init__.py` for the rules.
- Keep this directory separate from the API's code in `../server`: the two meet only through
  the HTTP calls in `../server/wsgi/bmrbapi/utils/reboxitory.py` and the compose file.
- Literature constants go in tables with citations, checked against the source; never from memory.
- Don't bump `PIPELINE_VERSION` on a workstream branch; it is bumped when merging.
- Original restraint files (`reboxitory convert-mr`) and their parser, `wwpdb.utils.nmr`: read
  `MR_CONVERSION.md` before changing or upgrading either, and keep it and `reboxitory/data/mr_baseline.json`
  current.
