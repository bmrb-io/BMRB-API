""" The BMRB MCP (Model Context Protocol) server, served by the API at /v2/mcp.

See bmrbapi/mcp/progress.py for what is planned and implemented, which is also shown on
the /v2/mcp/status page.
"""

# Implemented MCP tools, keyed by tool name. The status page marks a planned tool as done
# once it appears here, so the page can't fall out of date with the code.
TOOLS: dict = {}
