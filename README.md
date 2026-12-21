# BMRB API

The REST API and MCP server of the [Biological Magnetic Resonance Data Bank](https://bmrb.io) (BMRB), the
archive of biomolecular NMR data. It is free to use, with no account or API key.

**Documentation: [bmrb-api.readthedocs.io](https://bmrb-api.readthedocs.io/)**

## Quick start

The API is served at [api.bmrb.io](https://api.bmrb.io/). Put the version in the path: `v2` for software you
release, or `current` for whichever version is current. [api.bmrb.io/v2/](https://api.bmrb.io/v2/) lists every
endpoint.

```bash
curl https://api.bmrb.io/v2/entry/15000?tag=Entry.Title
curl 'https://api.bmrb.io/v2/search/chemical_shifts?atom_id=CA&comp_id=ALA&shift=52.5&threshold=0.01'
```

- Results are JSON unless you ask for another format.
- If your application is distributed to others, please send the header `Application: <name> <version>`.
- Each IP address may send up to 50 requests per second; beyond that you get HTTP 403 for at least 10 seconds.

See [Getting started](https://bmrb-api.readthedocs.io/en/latest/getting-started.html) and the
[REST API reference](https://bmrb-api.readthedocs.io/en/latest/rest/index.html).

## MCP server

AI assistants that support MCP connectors (such as Claude and ChatGPT) can use BMRB directly by adding

```
https://api.bmrb.io/v2/mcp
```

The same tools are available as plain HTTP endpoints at `https://api.bmrb.io/v2/tools/<tool>`. See
[the MCP documentation](https://bmrb-api.readthedocs.io/en/latest/mcp/index.html) and the
[tool reference](https://bmrb-api.readthedocs.io/en/latest/mcp/tools.html).

## Also useful

- [PyNMR-STAR](https://github.com/bmrb-io/PyNMRSTAR), a Python library for NMR-STAR that can fetch entries
  from this API.
- An interactive [Jupyter notebook](https://mybinder.org/v2/gh/bmrb-io/BMRB-API/master?filepath=documentation%2Fnotebooks)
  that uses the BMRB and PDB APIs.

## This repository

| Directory | Contents |
|---|---|
| `server/` | The API server (Flask), with its Docker files |
| `geometry/` | The structure geometry service behind the structure tools ([README](geometry/README.md)) |
| `docs/` | The documentation, published on Read the Docs ([how to build it](docs/README.md)) |

Questions and problems: <help@bmrb.io>, or [open an issue](https://github.com/bmrb-io/BMRB-API/issues).
