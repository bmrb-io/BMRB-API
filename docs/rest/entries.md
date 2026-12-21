# Entries

Endpoints that work on one entry. An `entry_id` can be a macromolecule entry (`15000`), a metabolomics
entry (`bmse000001`), a chemical component (`chemcomp_ALA`), or the key of an entry you
{ref}`uploaded <store-entry>`.

(list-entries)=
## List entries

```
GET /list_entries
```

The IDs of every released entry.

| Parameter | Description |
|---|---|
| `database` | `macromolecules`, `metabolomics`, `chemcomps` or `combined` (the default: all of them). |

Examples: [all entries](https://api.bmrb.io/v2/list_entries),
[macromolecule entries](https://api.bmrb.io/v2/list_entries?database=macromolecules),
[metabolomics entries](https://api.bmrb.io/v2/list_entries?database=metabolomics),
[chemical components](https://api.bmrb.io/v2/list_entries?database=chemcomps).

(get-entry)=
## Get an entry

```
GET /entry/{entry_id}
```

The whole entry, as `{"<entry_id>": <entry>}`, with the entry in the {doc}`JSON form of NMR-STAR
<entry-json>`.

| Parameter | Description |
|---|---|
| `format` | `json` (the default); `rawnmrstar`, the entry as NMR-STAR text with no JSON around it; or `zlib`, the JSON compressed with zlib. |

`zlib` is how entries are stored, so it is the fastest way to fetch one. It exists mainly so that
[PyNMR-STAR](https://pynmrstar.readthedocs.io/) can load entries quickly; the gain is seldom worth the
extra code elsewhere.

To fetch NMR-STAR files in bulk, the [entry directories on the FTP
site](https://bmrb.io/ftp/pub/bmrb/entry_directories/) may serve you better.

Examples: [JSON](https://api.bmrb.io/v2/entry/15000),
[NMR-STAR](https://api.bmrb.io/v2/entry/15000?format=rawnmrstar),
[zlib](https://api.bmrb.io/v2/entry/15000?format=zlib).

(entry-parts)=
## Get parts of an entry

```
GET /entry/{entry_id}?saveframe_category=...
GET /entry/{entry_id}?saveframe_name=...
GET /entry/{entry_id}?loop=...
GET /entry/{entry_id}?tag=...
```

Rather than the whole entry, fetch only some of its saveframes, loops or tags. Each of these
parameters can be given more than once, to fetch several at a time, but only one kind can be used in a
request.

| Parameter | Returns |
|---|---|
| `saveframe_category` | Every saveframe of this category, as `{"<entry_id>": {"<category>": [<saveframe>, ...]}}`. |
| `saveframe_name` | The saveframe with this name, as `{"<entry_id>": {"<name>": <saveframe>}}`. Names the entry doesn't have are left out. |
| `loop` | Every loop of this category, as `{"<entry_id>": {"<category>": [<loop>, ...]}}`. |
| `tag` | The values of this tag, as `{"<entry_id>": {"<tag>": [<value>, ...]}}`. Give the tag with its category, as in `Entry.Title`. |
| `format` | `json` (the default) or `rawnmrstar`, the saveframes or loops as NMR-STAR text. Not for `tag`. With `rawnmrstar`, only the first saveframe or loop asked for is returned. |

Saveframes and loops are in the {doc}`JSON form of NMR-STAR <entry-json>`. Tag and category names
are those of the [NMR-STAR dictionary](https://bmrb.io/dictionary/).

Examples:

- [The entry information saveframe](https://api.bmrb.io/v2/entry/15000?saveframe_category=entry_information)
- [The entry information and citation saveframes](https://api.bmrb.io/v2/entry/15000?saveframe_category=entry_information&saveframe_category=citations)
- [The saveframes named entry_information and citation_2](https://api.bmrb.io/v2/entry/15000?saveframe_name=entry_information&saveframe_name=citation_2)
- [The author loop](https://api.bmrb.io/v2/entry/15000?loop=Entry_author)
- [The author and sample component loops](https://api.bmrb.io/v2/entry/15000?loop=Entry_author&loop=Sample_component)
- [The entry title](https://api.bmrb.io/v2/entry/15000?tag=Entry.Title)
- [The entry and citation titles](https://api.bmrb.io/v2/entry/15000?tag=Entry.Title&tag=Citation.Title)

(store-entry)=
## Upload an entry

```
POST /entry
```

Stores an NMR-STAR entry of your own, so that you can use the entry endpoints on it (for example, to
{ref}`validate <validate-entry>` it). Send the entry as the request body: as NMR-STAR text, or in the
{doc}`JSON form <entry-json>` with `Content-Type: application/json`.

The response has two keys:

- `entry_id`: the key assigned to your entry. Use it as the `entry_id` of the other entry endpoints.
- `expiration`: when the entry will be deleted, in Unix time: a week after it was uploaded. Using the
  entry with any endpoint, or uploading the same file again, resets this to a week from then.

```console
$ curl -X POST https://api.bmrb.io/v2/entry --data-binary @my_entry.str
{"entry_id": "2c1b7b...", "expiration": 1798416000.0}
```

:::{warning}
Anyone who has the `entry_id` can read the entry you uploaded. Share it only with people you want to
share the data with.
:::

(entry-citation)=
## Citation

```
GET /entry/{entry_id}/citation
```

How to cite the entry. `entry_id` may also be several IDs separated by commas.

| Parameter | Description |
|---|---|
| `format` | `bibtex` (the default), downloaded as a `.bib` file; `text`, a plain text citation; or `json-ld`, [schema.org](https://schema.org/Dataset) JSON-LD keyed by entry ID. |
| `file_name` | For `bibtex`: the name of the file to download. |

Examples: [BibTeX](https://api.bmrb.io/v2/entry/15000/citation?format=bibtex),
[text](https://api.bmrb.io/v2/entry/15000/citation?format=text),
[JSON-LD](https://api.bmrb.io/v2/entry/15000/citation?format=json-ld).

(entry-experiments)=
## Experiments

```
GET /entry/{entry_id}/experiments
```

A list of the entry's NMR experiments. For each: its `Name` and `Experiment_ID`; the pH and
temperature of its sample (`Sample_condition_variable`); the spectrometer's manufacturer, model and
field strength (`NMR_spectrometer`); the sample's components (`Sample_component`); and the data files
deposited for it, with their URLs (`Experiment_file`, for metabolomics entries).

Example: [experiments of bmse000001](https://api.bmrb.io/v2/entry/bmse000001/experiments).

(entry-software)=
## Software

```
GET /entry/{entry_id}/software
```

The software used for the entry, as `{"columns": [...], "data": [[...], ...]}`, with a row for each
package and task: `Name`, `Version`, `Task` and `Vendor Name`.

Example: [software used for entry 15000](https://api.bmrb.io/v2/entry/15000/software).

(validate-entry)=
## Validate the chemical shift assignments

```
GET /entry/{entry_id}/validate
```

Runs two assignment validation programs on the entry and returns their results:
[AVS](https://doi.org/10.1023/B:JNMR.0000015420.44364.06) (Moseley et al., 2004) and
[PANAV](https://doi.org/10.1007/s10858-010-9407-y) (Wang et al., 2010). Both are meant for proteins.
Both run as Rust ports ([AVS](https://github.com/bmrb-io/AVS), [PANAV](https://github.com/bmrb-io/panav)). The AVS
port gives the results of the original program. The PANAV port fixes six bugs of the original, so its results
differ from it for some lists: its
[CHANGES.md](https://github.com/bmrb-io/panav/blob/main/CHANGES.md) says how and why.
`entry_id` may be the key of an {ref}`uploaded entry <store-entry>`, to validate a file of your own.

The result is keyed by the entry ID, and has these parts:

`avs`
: The residues AVS finds suspicious or anomalous in the entry as a whole, as a loop (`tags` and
  `data`) with a row per residue: its overall, typing and SRO scores, and the status of its ¹H, ¹³C
  and ¹⁵N shifts. A residue that breaks more than one shift order rule has a further row for each, with
  `.` for those values. Residues that are not listed are consistent, so `data` is empty when AVS flags
  nothing. If AVS could not run, `avs` holds an `error` message instead.

`avs_lists`
: The same loop for each protein chain of each assigned chemical shift list on its own:
  `avs_lists[position]["chains"][Entity_assembly_ID]`, with the lists keyed by position as in `panav`.
  These loops also have the residues whose overall status is `Mistyped` (their carbon shifts don't fit
  the residue type), which AVS leaves out of `avs`. Entries without chemical shifts have no `avs_lists`.

`panav`
: One result for each assigned chemical shift list, keyed by the list's position in the entry,
  counted from 0 (`"0"` is the first `_Atom_chem_shift` loop). Entries without chemical shifts have no
  `panav`. Each result holds:

  - `offsets`: the referencing offsets PANAV detects for `CO`, `CA`, `CB` and `N`, in ppm, to be added
    to the shifts to correct them. An offset is `null` where the list has too few shifts of the nucleus
    to estimate one from (20 or fewer);
  - `deviants` and `suspicious`: the assignments PANAV flags, each with `residue_number`,
    `residue_name`, `atom` and `chemical_shift_value`;
  - `text`: PANAV's own output, unparsed;
  - `chains`: the same four values for each protein chain of the list on its own, keyed by
    `Entity_assembly_ID`.

  If PANAV failed on a list or a chain, that result holds an `error` message instead.

Which part to read:

- AVS files every shift under its entity, residue and atom, whichever shift list and chain it is from,
  and checks the first value it has for each atom. For an entry with one shift list and one chain per
  entity, `avs` covers the whole entry. For any other, `avs` describes the first list, with atoms from
  the others where the first has none, and every row has an `Entity_assembly_ID` of 1: use
  `avs_lists` instead, whose rows have the chain's `Entity_assembly_ID`.
- PANAV reads only the residue numbers of a shift list, not its chains. For a list with the shifts of
  more than one chain, the values for the list as a whole mix the chains and are not reliable: use
  those in `chains`. For a list with one chain the two are the same. Chains that are not polypeptides
  are left out of `chains`.

Example: [validation of entry 15000](https://api.bmrb.io/v2/entry/15000/validate).

(simulate-hsqc)=
## Simulated ¹H-¹⁵N HSQC

```
GET /entry/{entry_id}/simulate_hsqc
```

A ¹H-¹⁵N HSQC spectrum simulated from the entry's assigned chemical shifts, made with
[PyBMRB](https://github.com/bmrb-io/PyBMRB).

| Parameter | Description |
|---|---|
| `format` | `html` (the default), an interactive plot; `csv`, a peak list; or `sparky`, a Sparky peak list. |
| `filter` | For `csv` and `sparky`: `all` (the default) for every N-H peak, or `backbone` for the backbone amides only. |

Example: [simulated HSQC of entry 15000](https://api.bmrb.io/v2/entry/15000/simulate_hsqc).
