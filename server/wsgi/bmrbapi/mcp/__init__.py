""" The BMRB MCP (Model Context Protocol) server, served by the API at /v2/mcp.

Tools register themselves with the @tool decorator. The status page lists a planned tool as
available once it is registered here, so the page can't fall out of date with the code.
"""

from dataclasses import dataclass
from typing import Callable, Optional


@dataclass
class Tool:
    name: str
    title: str
    description: str
    input_schema: dict
    function: Callable[[dict], dict]
    output_schema: Optional[dict] = None

    def describe(self) -> dict:
        """ The tool as tools/list presents it. """

        description = {
            'name': self.name,
            'title': self.title,
            'description': self.description,
            'inputSchema': self.input_schema,
            # Every tool only reads, always gives the same answer for the same snapshot, and only reads
            #  BMRB's own data.
            'annotations': {'title': self.title, 'readOnlyHint': True, 'destructiveHint': False,
                            'idempotentHint': True, 'openWorldHint': False},
        }
        if self.output_schema:
            description['outputSchema'] = self.output_schema
        return description


# Registered tools, in the order they were registered, keyed by name
TOOLS: dict[str, Tool] = {}


def tool(name: str, title: str, description: str, input_schema: dict, output_schema: dict = None):
    """ Registers a function as an MCP tool.

    The function receives the validated arguments (with schema defaults filled in) as a dict, and
    returns a JSON-serializable dict. Raise RequestException for problems the caller can fix; its
    message is shown to the model so that it can correct the call. """

    def register(function: Callable[[dict], dict]) -> Callable[[dict], dict]:
        if name in TOOLS:
            raise ValueError('MCP tool registered twice: %s' % name)
        TOOLS[name] = Tool(name=name, title=title, description=description, input_schema=input_schema,
                           function=function, output_schema=output_schema)
        return function

    return register
