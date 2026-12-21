# BMRB API

The [Biological Magnetic Resonance Data Bank](https://bmrb.io) (BMRB) API gives programmatic access to
the BMRB archive of biomolecular NMR data: the macromolecule and metabolomics entries, their chemical
shifts and other data, and links to the PDB, UniProt and other resources. It is free to use and needs
no account or API key.

The API is served at [api.bmrb.io](https://api.bmrb.io/) and offers it in three ways:

**The REST API**
: Plain HTTP endpoints that return JSON: fetch an entry or parts of it, search chemical shifts and
  sequences, and map BMRB entries to PDB and UniProt. Start with {doc}`getting-started`, then see the
  {doc}`rest/index`.

**The MCP server**
: An [MCP](https://modelcontextprotocol.io) server for AI assistants such as Claude and ChatGPT. Its
  tools answer questions across the whole archive, aggregating on BMRB's servers, and every answer
  records which data it came from. See {doc}`mcp/index`.

**The MCP tools over HTTP**
: The same tools as ordinary HTTP endpoints, for scripts and agents without an MCP client. See
  {doc}`mcp/http`.

```{toctree}
:caption: REST API
:maxdepth: 2

getting-started
rest/index
rest/entries
rest/search
rest/links
rest/other
rest/entry-json
```

```{toctree}
:caption: MCP
:maxdepth: 2

mcp/index
mcp/connecting
mcp/http
mcp/tools
mcp/interpreting
```

## Help and feedback

For questions, or to report a problem, write to <help@bmrb.io> or open an issue on
[GitHub](https://github.com/bmrb-io/BMRB-API/issues).

To work with NMR-STAR files in Python, see [PyNMR-STAR](https://pynmrstar.readthedocs.io/), which can
also fetch entries from this API. An interactive Jupyter notebook that uses the BMRB and PDB APIs is
available on
[Binder](https://mybinder.org/v2/gh/bmrb-io/BMRB-API/master?filepath=documentation%2Fnotebooks).
