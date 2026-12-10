# Beta endpoints: the BMRB MCP tools over plain HTTP

The BMRB API runs an [MCP](https://modelcontextprotocol.io) server at `https://api.bmrb.io/v2/mcp`
for AI assistants. Its tools answer questions across the whole archive: chemical shift statistics,
shift records with their experimental conditions, any NMR-STAR category, molecules and
sequences, links to PDB structures, and (where the structure geometry service runs) geometry
computed from PDB structures.

The same tools are also available as ordinary HTTP endpoints, for people, scripts, and agents
without an MCP client:

```
https://api.bmrb.io/v2/beta/<tool name>
```

(`/current/beta/` works too.) Each endpoint *is* the MCP tool: the same name, the same arguments
(a JSON schema), the same validation and error messages, and the same result, including its
provenance. They are generated from the MCP server's list of tools, so they can't drift apart.

**Beta:** these endpoints may change, or be renamed, without a new API version. If you build
something on them, expect to adjust it.

## Discovering the tools

```bash
curl https://api.bmrb.io/v2/beta/
```

returns:

* `tools`: every tool, as MCP's `tools/list` describes it: `name`, `title`, `description`,
  `inputSchema` (the JSON schema of its arguments, with their descriptions and defaults), plus
  `path`, the tool's path below the API version root (`beta/<name>`);
* `instructions`: the MCP server's instructions: conventions for reading the results, and which
  tool to start with for which question;
* `how_to_call`: the rules below, in short.

This listing is the authoritative list of tools and their arguments. At the time of writing they
are:

| Tool | What it does |
|---|---|
| `get_entry` | Parts of one entry (NMR-STAR): with only `entry_id`, a list of its saveframes and loops |
| `query_nmrstar` | Any NMR-STAR category across the archive: choose tags, filter, page, or count |
| `get_entity_sequences` | The molecules and sequences of entries |
| `find_related_entries` | Entries for the same molecule (by entry, UniProt accession, or sequence) |
| `get_pdb_links` | PDB structures for BMRB entries, and BMRB entries for PDB structures |
| `get_experimental_conditions` | pH, temperature and field strengths of shift lists |
| `get_shift_records` | Individual chemical shifts, filtered, with their conditions |
| `aggregate_shifts` | Shift statistics, or comparisons of atom pairs within residues |
| `aromatic_ring_flip_stats` | Phe/Tyr rings in slow exchange (two sides with different shifts) |
| `get_structure_geometry` | Geometry of one PDB structure, or of the structures of a BMRB entry |
| `count_nh_pi_contacts` | N-H...aromatic ring hydrogen bonds across a set of PDB chains |
| `residue_exposure_stats` | Solvent exposure of residue types across a set of PDB chains |
| `query_structure_geometry` | SQL over the structure geometry tables |

The last four, the structure geometry tools, are listed only on servers where the structure
geometry service is running.

## Calling a tool

Either **POST** the arguments as a JSON object:

```bash
curl -X POST https://api.bmrb.io/v2/beta/aggregate_shifts \
     -H 'Content-Type: application/json' \
     -d '{"residue_types": ["PHE", "TYR"], "pairs": [["HD1", "HD2"], ["HE1", "HE2"]],
          "group_by": ["residue_type"]}'
```

or **GET** with the arguments as query parameters:

```bash
curl -G https://api.bmrb.io/v2/beta/query_nmrstar \
     --data-urlencode category=NMR_spectrometer \
     --data-urlencode count_by=Manufacturer \
     --data-urlencode limit=3

curl 'https://api.bmrb.io/v2/beta/get_entry?entry_id=15000'
```

Arguments left out take the defaults in the tool's schema. The result of a call says which
values were used (`provenance.arguments`).

### Query parameters

A query parameter is always text, so the tool's schema decides how it is read:

* An argument that can be a string is taken as it is: `entry_id=15000`, `category=Entity`.
  The exception is `null`, which means null where the schema allows null (`set_name=null`).
* Any other argument (a number, integer, boolean or object) is read as JSON:
  `limit=50`, `distinct=true`, `ph_range=[6,7.5]`,
  `filters={"tag":"Type","op":"eq","value":"polymer"}`.
* An array can be given by repeating the parameter, one item each time
  (`residue_types=PHE&residue_types=TYR`), or once, as a JSON array
  (`residue_types=["PHE","TYR"]`). Items follow the two rules above.
* For an array of arrays, such as the `pairs` of `aggregate_shifts`, each repetition is one inner
  array (`pairs=["HD1","HD2"]&pairs=["HE1","HE2"]`), and a value starting with `[[` is the whole
  array (`pairs=[["HD1","HD2"],["HE1","HE2"]]`).
* Giving an argument that isn't an array more than once is an error.

Remember to URL-encode the values (`curl -G --data-urlencode` does it for you). For anything with
nested structure, POST is simpler. A POST reads its arguments only from the JSON body; sending
query parameters with it as well is an error.

## Results and provenance

The result is the tool's JSON result, exactly as the MCP tool returns it. Every result carries a
`provenance` block so that the numbers can be reproduced and cited. For example,
`query_nmrstar` with `category=NMR_spectrometer&count_by=Manufacturer&limit=3`:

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

* `arguments`: every argument the tool used, defaults included. Calling the tool again with them
  gives the same answer from the same data.
* `snapshot`: which state of the data the answer came from.
* `tables`, `counting_unit`, `notes`: what was read, what one counted item is, and the choices
  and caveats that apply (how duplicates were handled, which criteria were used, and so on).

Keep the provenance with any numbers you report.

The structure geometry tools give the same block, with the geometry service's release as the
`snapshot`: its `release_id`, when it was built, the version of the pipeline, and the sets of
chains it holds.

## Structure geometry

The structure geometry tools read geometry computed from PDB structures: secondary structure
(DSSP), solvent accessibility, aromatic rings, N-H groups with built hydrogens, N-H...ring
contacts, ring-current factors for aromatic protons, and maps from BMRB entities and residues to
PDB chains and residues.

The statistics tools (`count_nh_pi_contacts`, `residue_exposure_stats`) count over one set of
chains, chosen with `set_name`:

* `pisces` (the default): a non-redundant set of high resolution X-ray chains from PISCES
  (at most 25 % sequence identity, 2.0 Å resolution or better);
* `cluster95` and `cluster30`: one representative chain per RCSB sequence cluster at 95 % or 30 %
  sequence identity. The representative is chosen X-ray first, then EM, then NMR, then by best
  resolution, then by the most modelled residues. Unlike `pisces`, these include NMR and EM
  structures;
* `bmrb`: the chains of PDB structures linked to BMRB entries (redundant: many entries per
  protein). `bmrb_match_types` chooses which links: `exact` (deposited with the BMRB entry, the
  default) or also `author` (named by the depositors);
* `null`: every processed chain, redundant ones included.

The choice changes the answer, so it is reported in the result's provenance. For example:

```bash
curl -X POST https://api.bmrb.io/v2/beta/count_nh_pi_contacts \
     -H 'Content-Type: application/json' \
     -d '{"set_name": "cluster30", "group_by": ["ring_name"]}'

curl -G https://api.bmrb.io/v2/beta/residue_exposure_stats \
     --data-urlencode set_name=pisces --data-urlencode residues=TRP --data-urlencode histogram=true
```

`query_structure_geometry` without `sql` describes every table and column. With `sql`, it runs
one read-only SELECT (DuckDB dialect). The table `release_info` says how the current release was
built: tool versions, parameters, sets and row counts.

## Errors

An error is returned as `{"error": "<message>"}`, with the same message the MCP tool would give,
and an HTTP status:

| Status | Meaning |
|---|---|
| 400 | Invalid arguments (the message names each problem), a malformed request, or a request the tool can't answer as asked (for example, a filter that is required is missing). Fix the request. |
| 404 | No tool by that name (or, from the structure tools, something the geometry service doesn't have). |
| 503 | BMRB is answering many tool calls right now, or the structure geometry service is unavailable. Wait a few seconds (see `Retry-After`) and try again. |
| 504 | The query took too long and was stopped. Retrying won't help: add filters, or ask for aggregated results instead of rows. |
| 500 | An error on BMRB's side. It has been reported to us. |

## Limits

The beta endpoints share the MCP tools' limits:

* every query is read-only and stops after about 25 seconds;
* only a few tool calls run at once across the server, shared between MCP and these endpoints
  (beyond that you get a 503);
* each tool limits how many rows or groups it returns (see `limit`, `max_rows`, `max_groups` and
  the like in its schema), and says when a result was cut short;
* the API's [rate limit](../README.md#rate-limiting) applies.

Prefer asking a tool to aggregate on the server over fetching many rows.

## MCP

If your assistant supports MCP connectors, adding `https://api.bmrb.io/v2/mcp` gives it the same
tools directly. See [api.bmrb.io/v2/mcp/status](https://api.bmrb.io/v2/mcp/status).
