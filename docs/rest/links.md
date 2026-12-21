# Links to PDB and UniProt

Endpoints that connect BMRB entries to structures in the [PDB](https://www.wwpdb.org/) and to proteins
in [UniProt](https://www.uniprot.org/).

(match-types)=
## How entries are linked

A BMRB entry and a PDB structure can be linked in three ways:

| Match type | Meaning |
|---|---|
| Exact (`exact`) | The structure was deposited with the BMRB entry, as recorded by the BMRB entry tracking system. The entry and the structure correspond one to one. |
| Author provided (`author`) | The depositors named the structure as a related entry or assembly. |
| BLAST match (`blast`) | A routine BLAST search found the structure's sequence to be similar to the entry's. No other relationship is implied: it may be a mutant, a fragment or another state of the protein. |

Links to UniProt come from the depositors (`author`), from BLAST searches (`blast`), or through the
entry's PDB structure (`pdb`), which is the most reliable.

The MCP tool {ref}`get_pdb_links <mcp-tool-get_pdb_links>` gives the same links with more detail,
including the chains and sequence identity.

(pdb-of-entry)=
## PDB structures of a BMRB entry

```
GET /search/get_pdb_ids_from_bmrb_id/{entry_id}
```

A list of the PDB structures linked to the entry, each with `pdb_id`, `match_type` (`Exact`,
`Author Provided` or `BLAST Match`) and `comment`, notes on how the two are related, if any (otherwise
`null`).

Example: [PDB structures of entry 15000](https://api.bmrb.io/v2/search/get_pdb_ids_from_bmrb_id/15000).

(entries-of-pdb)=
## BMRB entries of a PDB structure

```
GET /search/get_bmrb_ids_from_pdb_id/{pdb_id}
```

A list of the BMRB entries linked to the structure, each with `bmrb_id` and `match_types`, the list of
ways (`Exact`, `Author Provided`, `BLAST Match`) in which it is linked.

Example: [BMRB entries of PDB 2JM0](https://api.bmrb.io/v2/search/get_bmrb_ids_from_pdb_id/2JM0).

```
GET /search/get_bmrb_data_from_pdb_id/{pdb_id}
```

The same entries, with the data each holds. Each item has `bmrb_id`, `match_types`, `url` (the entry's
page) and `data`, a list of its kinds of data: `data_type` (such as "Assigned chemical shifts"),
`data_sets` (how many), and `urls` to view them. Time-domain data has a `size` too.

Example: [BMRB data for PDB 2JM0](https://api.bmrb.io/v2/search/get_bmrb_data_from_pdb_id/2JM0).

(bulk-mappings)=
## Bulk mappings

```
GET /mappings/bmrb/pdb
GET /mappings/pdb/bmrb
GET /mappings/bmrb/uniprot
GET /mappings/uniprot/bmrb
```

Every link between BMRB entries and PDB structures or UniProt accessions, in either direction.

| Parameter | Description |
|---|---|
| `format` | `json` (the default), a list of objects such as `{"bmrb_id": "1000", "uniprot_ids": ["P01308", ...]}`; or `text`, a line for each ID with its matches separated by commas, such as `1000 P01308,P01311`. |
| `match_type` | Which {ref}`links <match-types>` to include. For PDB: `exact` (the default), `author`, `blast` or `all`. For UniProt: `all` (the default), `author`, `blast` or `pdb`. |

Examples:

- [Exact BMRB → PDB links, as text](https://api.bmrb.io/v2/mappings/bmrb/pdb?format=text&match_type=exact)
- [BLAST PDB → BMRB links, as JSON](https://api.bmrb.io/v2/mappings/pdb/bmrb?match_type=blast)
- [Every BMRB → UniProt link, as text](https://api.bmrb.io/v2/mappings/bmrb/uniprot?format=text)
- [BLAST UniProt → BMRB links, as JSON](https://api.bmrb.io/v2/mappings/uniprot/bmrb?format=json&match_type=blast)

(uniprot-entries)=
## BMRB entries of a UniProt accession

```
GET /protein/uniprot
GET /protein/uniprot/{accession}
```

The BMRB entities linked to a UniProt accession, or to every accession if none is given.

| Parameter | Description |
|---|---|
| `format` | `json` (the default): a list with `Entry_ID`, `Entity_ID`, `Accession_code` and `Link_Type` (`Sequence mapping`, `Author supplied` or `PDB cross-referencing`). Or `hupo-psi-id`: the [HUPO-PSI-ID](https://github.com/normandavey/HUPO-PSI-ID) format, with the regions of the protein studied. |

Examples: [UniProt P02769, as JSON](https://api.bmrb.io/v2/protein/uniprot/P02769?format=json),
[every accession, in HUPO-PSI-ID format](https://api.bmrb.io/v2/protein/uniprot?format=hupo-psi-id).

(molprobity)=
## MolProbity results

```
GET /molprobity/{pdb_id}/oneline
GET /molprobity/{pdb_id}/residue
```

[MolProbity](https://github.com/rlabduke/MolProbity) validation results for a PDB structure, as
`{"columns": [...], "data": [[...], ...]}`: one line for the whole structure (`oneline`), or a row for
each residue of each model (`residue`).

| Parameter | Description |
|---|---|
| `r` | For `residue`: only this residue number. Repeat for several residues. |

Examples: [PDB 2DOG](https://api.bmrb.io/v2/molprobity/2dog/oneline),
[PDB 2DOG residues 10 to 13](https://api.bmrb.io/v2/molprobity/2dog/residue?r=10&r=11&r=12&r=13).
