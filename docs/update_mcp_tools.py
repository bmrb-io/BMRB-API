#!/usr/bin/env python3
""" Refreshes mcp/tools.json, the snapshot of the MCP tools that the documentation's tool reference
is rendered from, from an API server's GET /tools/ listing.

    python3 update_mcp_tools.py                                  # the public server
    python3 update_mcp_tools.py http://localhost:9000/tools/      # a development server

Run it after a release that adds or changes tools, and commit the result. A tool that is new in the
snapshot must then be placed on a page (an mcp-tools directive in mcp/tools.md), or the build warns.
"""

import datetime
import json
import os
import sys
import urllib.request

DEFAULT_SOURCE = 'https://api.bmrb.io/v2/tools/'
OUTPUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'mcp', 'tools.json')


def main():
    source = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_SOURCE
    request = urllib.request.Request(source, headers={'Application': 'BMRB-API documentation build'})
    with urllib.request.urlopen(request, timeout=60) as response:
        listing = json.load(response)

    snapshot = {
        'source': source,
        'retrieved': datetime.date.today().isoformat(),
        'instructions': listing['instructions'],
        'tools': listing['tools'],
    }
    with open(OUTPUT, 'w', encoding='utf-8') as handle:
        json.dump(snapshot, handle, indent=1, ensure_ascii=False)
        handle.write('\n')
    print('Wrote %d tools to %s' % (len(snapshot['tools']), OUTPUT))


if __name__ == '__main__':
    main()
