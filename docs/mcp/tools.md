# Tool reference

Every tool of the MCP server, with all of its arguments. Each can be called over
{doc}`MCP <connecting>` by its name, or over {doc}`HTTP <http>` at `https://api.bmrb.io/v2/tools/<name>`.

This reference is generated from the server's own list of tools, so the descriptions are the ones
assistants see. Every result carries a {ref}`provenance <provenance>` block; before reading a count as
a finding, see {doc}`interpreting`.

```{mcp-snapshot}
```

```{mcp-tool-index}
```

## Entries and molecules

```{mcp-tools}
:tools: search_entries get_entry describe_nmrstar query_nmrstar get_entity_sequences find_related_entries get_pdb_links
```

## Chemical shifts

```{mcp-tools}
:tools: get_shift_records get_experimental_conditions aggregate_shifts aromatic_ring_flip_stats
```

## Structure geometry

Tools that read geometry computed from PDB structures: see {ref}`structure-geometry` for what the
tables hold and how the sets of chains are chosen. These tools are offered only where the structure
geometry service runs, as it does on `api.bmrb.io`.

```{mcp-tools}
:tools: get_structure_geometry count_nh_pi_contacts residue_exposure_stats query_structure_geometry
```
