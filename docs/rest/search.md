# Searching

Endpoints that search across the archive.

(instant-search)=
## Instant search

```
GET /search/instant?term=...
```

The search behind the search box on the BMRB website: a general search across macromolecule and
metabolomics entries. It searches many fields, exactly or by similarity as suits each field, and
returns the best matches first. It is fast enough to use as you type.

| Parameter | Description |
|---|---|
| `term` | Required. What to search for. A word preceded by `-` or `not` excludes the entries that match it. |
| `database` | `combined` (the default), `macromolecules` or `metabolomics`. |

Among the fields searched: title, citation title, authors, entry ID, related database codes, organism
(common and scientific name), sequence, citation DOI, the kinds of data in the entry (such as residual
dipolar couplings), and, for metabolomics entries, the InChI and SMILES strings and the formula.

The result is a list with one object per matching entry, in a form that jQuery's autocomplete can use
directly. Each has:

| Key | Contents |
|---|---|
| `value` | The entry ID, such as `15000` or `bmse000001`. |
| `label` | The entry title. |
| `link` | The entry's page, relative to `https://bmrb.io`. Use this rather than building the URL yourself: some results, such as entries on hold, link to other pages. |
| `sub_date` | The date the entry was submitted, as `YYYY-MM-DD`. |
| `authors` | The authors. |
| `citations` | The titles of the entry's citations. |
| `data_types` | The kinds of data in the entry, with `type` and `count`. |
| `extra` | Only when the match was in a field other than the ID, title, authors and citations: `termname`, the field that matched (such as the organism's scientific name), and `term`, its value in the entry. |

Searching the `metabolomics` database also returns `formula`, `smiles`, `inchi`, `average_mass` (in
daltons, at natural isotopic abundance), `monoisotopic_mass` (using the most abundant isotope of each
element) and `molecular_weight`.

Example: [search for "john markley mouse"](https://api.bmrb.io/v2/search/instant?term=john%20markley%20mouse).

(chemical-shift-search)=
## Chemical shifts

```
GET /search/chemical_shifts
```

The assigned chemical shifts that match all of the filters given. At least one of `atom_type`,
`atom_id`, `comp_id`, `shift`, `ph` and `temperature` is required. To get every chemical shift,
download [Atom_chem_shift.csv](https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/Atom_chem_shift.csv)
instead.

| Parameter | Description |
|---|---|
| `atom_type` | The element, as its symbol: `H`, `C`, `N`, `P`, ... |
| `atom_id` | The atom name, such as `CA` or `HB2`. `*` matches any characters, so `HB*` finds every HB atom. Repeat to match any of several. (For every carbon or proton, use `atom_type=C` or `atom_type=H` rather than `C*` or `H*`: it is much faster.) |
| `comp_id` | The residue or compound, such as `ALA`. Repeat to match any of several. |
| `shift` | A chemical shift value, matched within `threshold`. Repeat to match any of several. |
| `threshold` | For `shift`: how close a shift must be, in ppm, inclusive. Default 0.03. |
| `ph` | The pH of the sample. Repeat to match any of several. |
| `ph_threshold` | For `ph`: how close the pH must be. Default 0, an exact match. |
| `temperature` | The temperature of the sample, in K. Repeat to match any of several. |
| `temperature_threshold` | For `temperature`: how close it must be, in K. Default 0, an exact match. |
| `database` | `macromolecules` (the default) or `metabolomics`. |
| `dictionary_result` | `true` to return a list with an object for each shift, rather than a list of columns and rows. Easier to read, but larger and slower to fetch. |

By default the result is `{"columns": [...], "data": [[...], ...]}`, with these columns:
`Atom_chem_shift.Entry_ID`, `.Entity_ID`, `.Entity_assembly_ID`, `.Comp_index_ID`, `.Comp_ID`,
`.Atom_ID`, `.Atom_type`, `.Val`, `.Val_err`, `.Ambiguity_code`, `.Assigned_chem_shift_list_ID`, and
the sample's `Sample_conditions.pH` and `Sample_conditions.Temperature_K`.

Examples:

- [Every CA shift](https://api.bmrb.io/v2/search/chemical_shifts?atom_id=CA)
- [Every HB shift](https://api.bmrb.io/v2/search/chemical_shifts?atom_id=HB*)
- [Every C1 shift in the metabolomics database](https://api.bmrb.io/v2/search/chemical_shifts?atom_id=C1&database=metabolomics)
- [Asparagine C shifts within 0.01 ppm of 175.1](https://api.bmrb.io/v2/search/chemical_shifts?atom_id=C&comp_id=ASN&shift=175.1&threshold=.01)
- [Shifts within 0.03 ppm of 103 or 130 in PHE or TRP](https://api.bmrb.io/v2/search/chemical_shifts?comp_id=TRP&comp_id=PHE&shift=103&shift=130)

For statistics over chemical shifts, such as averages by residue and atom or comparisons under
different conditions, the MCP tool {ref}`aggregate_shifts <mcp-tool-aggregate_shifts>` does the work
on the server and is far faster than downloading the shifts.

(multiple-shift-search)=
## Entries matching a list of peaks

```
GET /search/multiple_shift_search?shift=...
```

The entries that have shifts matching at least one of the given peaks, best matches first: those that
match the most peaks, then those with the smallest total difference. Designed for identifying
compounds in the metabolomics database.

| Parameter | Description |
|---|---|
| `shift` or `s` | A peak to match, in ppm. Repeat for each peak. (`s` is shorter, which helps when there are many peaks.) |
| `database` | `metabolomics` (the default) or `macromolecules`. |
| `hthresh` | How close a ¹H shift must be, in ppm. Default 0.01. |
| `cthresh` | How close a ¹³C shift must be, in ppm. Default 0.2. |
| `nthresh` | How close a ¹⁵N shift must be, in ppm. Default 0.2. |
| `solvent` | Only entries whose shifts were measured in this solvent, such as `D2O`. |

The result is `{"data": [...]}`, with one object per matching shift list: `Entry_ID`,
`Assigned_chem_shift_list_ID`, `Title`, `Link` (relative to `https://bmrb.io`), `Val` (the shifts that
matched, each with `Shift` and `Atom_type`), `Solvent`, `Shifts_matched` (how many of the peaks were
matched) and `Combined_offset` (the total difference between the matched shifts and the peaks).

Example: [search for the peaks 2.075, 3.11 and 39.31](https://api.bmrb.io/v2/search/multiple_shift_search?shift=2.075&shift=3.11&shift=39.31).

(fasta-search)=
## Sequence search (FASTA)

```
GET /search/fasta/{sequence}
```

Searches the sequences of the macromolecule entries for `sequence`, with
[FASTA](https://fasta.bioch.virginia.edu/).

| Parameter | Description |
|---|---|
| `type` | `polymer` (the default) for protein sequences, `rna` or `dna`. |
| `e_val` | The expectation value (E-value) cut-off. |

The result is a list of matches, each with `entry_id`, `entity_id`, `entry_title`, and FASTA's
alignment statistics: `percent_id`, `alignment_length`, `mismatches`, `gap_openings`, `q.start`,
`q.end`, `s.start`, `s.end`, `e-value` and `bit_score`.

Example: [search for the villin headpiece sequence](https://api.bmrb.io/v2/search/fasta/LSDEDFKAVFGMTRSAFANLPLWKQQNLKKEKGLF).

(tag-value-search)=
## Entries with a given tag value

```
GET /search/get_id_by_tag_value/{tag_name}/{tag_value}
```

The IDs of the entries in which at least one instance of the tag `tag_name` has the value
`tag_value`, compared without regard to case.

| Parameter | Description |
|---|---|
| `database` | `macromolecules` (the default), `metabolomics` or `chemcomps`. |

`tag_name` must include its category, and the capitalization of the
[NMR-STAR dictionary](https://bmrb.io/dictionary/tag.php), as in `Entry.Experimental_method_subtype`.

Example: [entries that used solid-state NMR](https://api.bmrb.io/v2/search/get_id_by_tag_value/Entry.Experimental_method_subtype/solid-state).

(tag-values)=
## Every value of a tag

```
GET /search/get_all_values_for_tag/{tag_name}
```

Every value of the tag `tag_name` across a database, as an object whose keys are entry IDs and whose
values are lists of that entry's values for the tag. Empty values are left out.

| Parameter | Description |
|---|---|
| `database` | `macromolecules` (the default), `metabolomics` or `chemcomps`. |

As above, `tag_name` must include its category, with the dictionary's capitalization.

Examples: [the citation titles of every macromolecule entry](https://api.bmrb.io/v2/search/get_all_values_for_tag/Citation.Title),
[the compound names in the metabolomics database](https://api.bmrb.io/v2/search/get_all_values_for_tag/Chem_comp.Name?database=metabolomics).

To filter, count or group the values of any NMR-STAR category, see the MCP tool
{ref}`query_nmrstar <mcp-tool-query_nmrstar>`.

(select-query)=
## Advanced query

```
POST /select
```

Selects columns from one NMR-STAR category (a table of the relational database), optionally filtered.
Send a JSON object with `Content-Type: application/json`:

| Key | Description |
|---|---|
| `database` | `macromolecules` (the default), `metabolomics`, `chemcomps` or `dict` (the NMR-STAR dictionary). |
| `query` | The query: an object, or a list of them (see below). |

Each query object has:

| Key | Description |
|---|---|
| `from` | Required. The category (table) to read, such as `Entry`. |
| `select` | The tags (columns) to return: a list, or `["*"]` for all of them. Default `["Entry_ID"]`. |
| `where` | An object of `{tag: value}`. A row matches if every tag has its value; `*` in a value matches any characters. |
| `modifiers` | A list of: `lower`, to compare the `where` values without regard to case; `count`, to return the number of matching rows rather than the rows. |
| `dict` | `true` (the default) to return `{"<category>.<tag>": [values, ...]}`; `false` to return `{"columns": [...], "data": [[...], ...]}`. |

When `query` is a list, each query is run and the result is a list of their results, in the
`columns`/`data` form, each with `Entry_ID` added to its columns so that the results can be joined.

```console
$ curl -X POST https://api.bmrb.io/v2/select -H 'Content-Type: application/json' \
       -d '{"query": {"from": "Entry", "select": ["ID", "Title"], "where": {"Title": "*ubiquitin*"}, "modifiers": ["lower"]}}'
{"Entry.ID": ["10050", "10087", ...], "Entry.Title": ["...", ...]}
```

For filters other than "equals", ordering, counts by group and paging, the MCP tool
{ref}`query_nmrstar <mcp-tool-query_nmrstar>` is more capable.
