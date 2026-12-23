""" The MCP tools. Each module registers its tools with @bmrbapi.mcp.tool when imported, except the
structure geometry tools, which are registered only when the Reboxitory service is configured. """

from bmrbapi.mcp.tools import discovery, shifts, molecules, entries, rings, structures, compare  # noqa: F401
from bmrbapi.utils import reboxitory

if reboxitory.configured():
    structures.register()
