# The MCP tools over HTTP

Every MCP tool is also an ordinary HTTP endpoint, for people, scripts and agents without an MCP client:

```
https://api.bmrb.io/v2/tools/<tool name>
```

(`/current/tools/` works too.) Each endpoint *is* the MCP tool: the same name, the same arguments (a
JSON schema), the same validation and error messages, and the same result, provenance included. They
are generated from the MCP server's list of tools, so the two can't drift apart.

:::{note}
**Beta:** like the MCP server, these endpoints may change, or be renamed, without a new API version. If
you build something on them, expect to adjust it.
:::

## Discovering the tools

```bash
curl https://api.bmrb.io/v2/tools/
```

returns:

- `tools`: every tool, as MCP's `tools/list` describes it: `name`, `title`, `description`,
  `inputSchema` (the JSON schema of its arguments, with their descriptions and defaults), plus `path`,
  the tool's path below the version root (`tools/<name>`);
- `instructions`: the MCP server's {ref}`instructions <mcp-instructions>`: conventions for reading the
  results, and which tool to start with for which question;
- `how_to_call`: the rules below, in short.

This listing is the authoritative list of the tools and their arguments; the {doc}`tools` is generated
from it.

## Calling a tool

Either **POST** the arguments as a JSON object:

```bash
curl -X POST https://api.bmrb.io/v2/tools/aggregate_shifts \
     -H 'Content-Type: application/json' \
     -d '{"residue_types": ["PHE", "TYR"], "pairs": [["HD1", "HD2"], ["HE1", "HE2"]],
          "group_by": ["residue_type"]}'
```

or **GET**, with the arguments as query parameters:

```bash
curl -G https://api.bmrb.io/v2/tools/query_nmrstar \
     --data-urlencode category=NMR_spectrometer \
     --data-urlencode count_by=Manufacturer \
     --data-urlencode limit=3

curl 'https://api.bmrb.io/v2/tools/get_entry?entry_id=15000'
```

Arguments left out take the defaults in the tool's schema. The result says which values were used
(`provenance.arguments`).

In Python:

```python
import requests

result = requests.post('https://api.bmrb.io/v2/tools/get_shift_records',
                       json={'entry_ids': ['15000'], 'atom_names': ['CA'], 'limit': 5},
                       headers={'Application': 'My Application 1.0'}).json()

# Tools that return many rows give them as columns and rows
records = [dict(zip(result['columns'], row)) for row in result['rows']]
```

### Query parameters

A query parameter is always text, so the tool's schema decides how it is read:

- An argument that can be a string is taken as it is: `entry_id=15000`, `category=Entity`. The exception
  is `null`, which means null where the schema allows null (`set_name=null`).
- Any other argument (a number, integer, boolean or object) is read as JSON: `limit=50`,
  `distinct=true`, `ph_range=[6,7.5]`, `filters={"tag":"Type","op":"eq","value":"polymer"}`.
- An array can be given by repeating the parameter, one item each time
  (`residue_types=PHE&residue_types=TYR`), or once, as a JSON array (`residue_types=["PHE","TYR"]`).
  Items follow the two rules above.
- For an array of arrays, such as the `pairs` of `aggregate_shifts`, each repetition is one inner array
  (`pairs=["HD1","HD2"]&pairs=["HE1","HE2"]`), and a value starting with `[[` is the whole array
  (`pairs=[["HD1","HD2"],["HE1","HE2"]]`).
- Giving an argument that isn't an array more than once is an error.

Remember to URL-encode the values (`curl -G --data-urlencode` does it for you). For anything with nested
structure, POST is simpler. A POST reads its arguments only from the JSON body: sending query parameters
with it as well is an error.

(provenance)=
## Results and provenance

The result is the tool's JSON result, exactly as the MCP tool returns it. Every result carries a
`provenance` block so that its numbers can be reproduced and cited. For example, `query_nmrstar` with
`category=NMR_spectrometer&count_by=Manufacturer&limit=3`:

```json
{
  "category": "NMR_spectrometer",
  "count_by": ["Manufacturer"],
  "counts": [["Bruker", 19037], ["Varian", 5436], ["unknown", 1309]],
  "total_groups": 85, "returned": 3, "total": 85, "truncated": true, "next_offset": 3,
  "provenance": {
    "source": "BMRB (Biological Magnetic Resonance Data Bank), https://bmrb.io",
    "tool": "query_nmrstar",
    "arguments": {"category": "NMR_spectrometer", "count_by": ["Manufacturer"], "limit": 3,
                  "database": "macromolecules", "distinct": false, "offset": 0},
    "snapshot": {"database": "macromolecules", "data_as_of": "2026-12-09T16:59:06+00:00",
                 "entries_loaded_at": "2026-12-04T00:21:35+00:00", "queried_at": "2026-12-09T21:05:21+00:00"},
    "tables": ["NMR_spectrometer"],
    "counting_unit": "one count per distinct combination of the count_by tags",
    "notes": ["Read from the BMRB relational database, ..."],
    "server_version": "v2.0"
  }
}
```

- `arguments`: every argument the tool used, defaults included. Calling the tool again with them gives
  the same answer from the same data.
- `snapshot`: which state of the data the answer came from.
- `tables`, `counting_unit`, `notes`: what was read, what one counted item is, and the choices and
  caveats that apply (how duplicates were handled, which criteria were used, and so on).

Keep the provenance with any numbers you report.

The structure geometry tools give the same block, with the geometry service's release as the
`snapshot`: its `release_id`, when it was built, the version of the pipeline, and the sets of chains it
holds.

(mcp-http-errors)=
## Errors

An error is returned as `{"error": "<message>"}`, with the same message the MCP tool would give, and an
HTTP status:

| Status | Meaning |
|---|---|
| 400 | Invalid arguments (the message names each problem), a malformed request, or a request the tool can't answer as asked (for example, a filter that is required is missing). Fix the request. |
| 404 | No tool by that name. (A structure the geometry service doesn't have is not an error: `get_structure_geometry` lists it under `not_available`.) |
| 422 | From the structure tools: the geometry service rejected the arguments. Fix the request. |
| 503 | BMRB is answering many tool calls right now, or the structure geometry service is unavailable. Wait a few seconds (see the `Retry-After` header) and try again. |
| 504 | The query took too long and was stopped. Retrying won't help: add filters, or, where rows were asked for, a count or statistics instead. (A structure geometry query that runs too long is reported as a 400 with the same advice.) |
| 500 | An error on BMRB's side. It has been reported to us. |

(mcp-limits)=
## Limits

The HTTP endpoints and MCP share the same limits:

- every query is read-only, and stops after about 25 seconds (each database statement of a tool;
  structure geometry queries after 60 seconds);
- a dozen tool calls run at once across the server, shared between MCP and these endpoints (beyond
  that, a call waits up to two seconds for its turn, and then gets a 503);
- each tool limits how many rows or groups it returns (see `limit`, `max_rows`, `max_groups` and the
  like in its schema), and says when a result was cut short;
- the API's {ref}`rate limit <rate-limiting>` applies.

Prefer asking a tool to aggregate on the server over fetching many rows.
