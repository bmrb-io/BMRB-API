# The documentation

The source of [bmrb-api.readthedocs.io](https://bmrb-api.readthedocs.io/): Sphinx, with the pages in
Markdown (MyST). Read the Docs builds it from `.readthedocs.yaml` in the repository root, with warnings
treated as errors.

To build it locally:

```bash
python3 -m venv /tmp/docs-env
/tmp/docs-env/bin/pip install -r docs/requirements.txt
/tmp/docs-env/bin/sphinx-build -W --keep-going -b html docs docs/_build/html
```

(or `make html` in this directory, with Sphinx on the path).

## The MCP tool reference

`mcp/tools.md` is rendered by the local extension `_ext/mcp_tools.py` from `mcp/tools.json`, a snapshot
of the server's `GET /tools/` listing: every tool's description and JSON input schema, and the server's
instructions. Nothing about a tool's arguments is written by hand.

After a release that adds or changes tools, refresh the snapshot and commit it:

```bash
python3 docs/update_mcp_tools.py                               # from https://api.bmrb.io/v2/tools/
python3 docs/update_mcp_tools.py http://localhost:9000/tools/   # or from a development server
```

A tool that is new in the snapshot must be added to one of the `mcp-tools` directives in
`mcp/tools.md`; until it is, the build fails with a warning naming it.
