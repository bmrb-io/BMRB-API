# REST API reference

All paths are relative to a version root, such as `https://api.bmrb.io/v2`. See {doc}`../getting-started`
for versions, databases, errors and rate limits.

## Entries

| Endpoint | Description |
|---|---|
| `GET /list_entries` | {ref}`The IDs of every entry <list-entries>` |
| `GET /entry/{entry_id}` | {ref}`An entry <get-entry>`, or {ref}`some of its saveframes, loops or tags <entry-parts>` |
| `POST /entry` | {ref}`Upload an entry of your own <store-entry>` |
| `GET /entry/{entry_id}/citation` | {ref}`How to cite an entry <entry-citation>` |
| `GET /entry/{entry_id}/experiments` | {ref}`The NMR experiments of an entry <entry-experiments>` |
| `GET /entry/{entry_id}/software` | {ref}`The software used for an entry <entry-software>` |
| `GET /entry/{entry_id}/validate` | {ref}`Validate the chemical shift assignments <validate-entry>` |
| `GET /entry/{entry_id}/simulate_hsqc` | {ref}`A simulated ¹H-¹⁵N HSQC spectrum <simulate-hsqc>` |

## Searching

| Endpoint | Description |
|---|---|
| `GET /search/instant` | {ref}`General search, as on the BMRB website <instant-search>` |
| `GET /search/chemical_shifts` | {ref}`Chemical shifts matching filters <chemical-shift-search>` |
| `GET /search/multiple_shift_search` | {ref}`Entries matching a list of peaks <multiple-shift-search>` |
| `GET /search/fasta/{sequence}` | {ref}`Sequence search <fasta-search>` |
| `GET /search/get_id_by_tag_value/{tag}/{value}` | {ref}`Entries with a given tag value <tag-value-search>` |
| `GET /search/get_all_values_for_tag/{tag}` | {ref}`Every value of a tag <tag-values>` |
| `POST /select` | {ref}`Advanced query of one NMR-STAR category <select-query>` |

## Links to PDB and UniProt

| Endpoint | Description |
|---|---|
| `GET /search/get_pdb_ids_from_bmrb_id/{entry_id}` | {ref}`PDB structures of a BMRB entry <pdb-of-entry>` |
| `GET /search/get_bmrb_ids_from_pdb_id/{pdb_id}` | {ref}`BMRB entries of a PDB structure <entries-of-pdb>` |
| `GET /search/get_bmrb_data_from_pdb_id/{pdb_id}` | {ref}`BMRB entries of a PDB structure, with their data <entries-of-pdb>` |
| `GET /mappings/{bmrb,pdb,uniprot}/{bmrb,pdb,uniprot}` | {ref}`Every BMRB-PDB or BMRB-UniProt link <bulk-mappings>` |
| `GET /protein/uniprot[/{accession}]` | {ref}`BMRB entries of UniProt accessions <uniprot-entries>` |
| `GET /molprobity/{pdb_id}/oneline`, `/residue` | {ref}`MolProbity results for a PDB structure <molprobity>` |

## Server and dictionary

| Endpoint | Description |
|---|---|
| `GET /status` | {ref}`Server status and database sizes <status>` |
| `GET /meta/release_statistics` | {ref}`Entries released by year <release-statistics>` |
| `GET /enumerations/{tag}` | {ref}`Values allowed or suggested for a tag <enumerations>` |

## MCP

| Endpoint | Description |
|---|---|
| `POST /mcp` | {ref}`The MCP server <mcp-protocol>` |
| `GET /mcp/status` | {ref}`What the MCP server offers <mcp-status-page>` |
| `GET /tools/`, `GET`/`POST /tools/{tool}` | {doc}`The MCP tools over HTTP <../mcp/http>` |
