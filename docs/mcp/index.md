# The BMRB MCP server

```{image} ../_static/bmrb-mcp-logo.png
:alt: BMRB MCP logo
:width: 220px
:align: center
:class: mcp-logo
```

The BMRB API runs an [MCP (Model Context Protocol)](https://modelcontextprotocol.io) server, which lets
AI assistants such as Claude and ChatGPT look up and analyze BMRB data directly. You ask a scientific
question in plain language, the assistant calls the server's tools, and BMRB does the searching and the
number crunching on its own servers. Nothing has to be downloaded and uploaded again, and every answer
records which data it was based on, so that it can be reproduced. It is read-only and free to use, with
no account needed.

:::{note}
The MCP server, and the same tools over HTTP, are in **beta**: they work, but they may change, or be
renamed, without a new API version. The [status page](https://api.bmrb.io/v2/mcp/status) says what it offers now and what is
planned.
:::

## Two ways to use the tools

**Through MCP**, at `https://api.bmrb.io/v2/mcp`
: Add this URL to an assistant that supports MCP connectors, and it can call the tools itself. See
  {doc}`connecting`, which also describes the protocol for those writing their own client.

**Over plain HTTP**, at `https://api.bmrb.io/v2/tools/<tool>`
: Every tool is also an ordinary HTTP endpoint, for scripts, notebooks and agents without an MCP client.
  Each endpoint *is* the MCP tool: the same arguments, validation, errors and results. See {doc}`http`.

## The tools

They answer questions across the whole archive: chemical shift statistics, shift records with their
experimental conditions, any NMR-STAR category, molecules and sequences, links to PDB structures, and
geometry computed from PDB structures. Each is described, with all of its arguments, in the
{doc}`tools`.

```{mcp-tool-index}
```

(mcp-instructions)=
## What the server tells assistants

When an assistant connects, the server gives it these instructions: the conventions to follow in
reading the results, and which tool to start with for which question. They are a good summary for
people too.

```{mcp-instructions}
```

Before reading a count as a finding, see {doc}`interpreting`.
