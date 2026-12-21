# Server and dictionary

(status)=
## Status

```
GET /status
```

The state of the server: for each database (`macromolecules`, `metabolomics`, `chemcomps` and
`combined`), the number of entries (`num_entries`) and when it was last updated (`update_time`, in Unix
time), and for `macromolecules` and `metabolomics` the approximate number of chemical shifts
(`num_chemical_shifts`). `version` is the API's version.

Example: [status](https://api.bmrb.io/v2/status).

(release-statistics)=
## Release statistics

```
GET /meta/release_statistics
```

The number of entries released each year since 1995, under `release_information`, keyed by year: the
running totals (`total_released_by_year`, `original_released_by_year`, `structure_released_by_year`,
`nonstructure_released_by_year`), and for the year itself the entries released, first released, and
withdrawn or made obsolete, with the entries with and without a structure split by deposition system
(`adit-nmr`, `onedep`, `bmrbdep`).

Example: [release statistics](https://api.bmrb.io/v2/meta/release_statistics).

(enumerations)=
## Tag enumerations

```
GET /enumerations/{tag_name}
```

The values suggested for an NMR-STAR tag, such as `Entry.NMR_STAR_version`. The result has:

- `values`: the values;
- `type`: `enumerations` if these are the only values allowed; `common` if they are common values,
  but others are allowed; or `null` if the tag has no list of values.

| Parameter | Description |
|---|---|
| `term` | Return only the values that start with this text, as a list of `{"value": ..., "label": ...}` objects, the form jQuery's autocomplete uses. |

Examples: [NMR-STAR versions](https://api.bmrb.io/v2/enumerations/Entry.NMR_STAR_version),
[NMR-STAR versions starting with 2](https://api.bmrb.io/v2/enumerations/Entry.NMR_STAR_version?term=2).
