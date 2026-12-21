# NMR-STAR as JSON

Entries, saveframes and loops are returned in a JSON form of
[NMR-STAR](https://bmrb.io/standards/) that keeps only what is needed to rebuild them, arranged as in
NMR-STAR itself. [PyNMR-STAR](https://pynmrstar.readthedocs.io/) reads and writes this form: see
`Entry.from_json()` and `get_json()`, and the same methods of saveframes and loops.

To see the NMR-STAR this JSON comes from, open the same entry in the
[NMR-STAR viewer](https://bmrb.io/dictionary/starviewer/?entry=15000) (which loads its data from this
API).

## Entry

```json
{
    "entry_id": "15000",
    "saveframes": ["..."]
}
```

`saveframes` holds every saveframe of the entry, in order.

## Saveframe

```json
{
    "name": "entry_information",
    "category": "entry_information",
    "tag_prefix": "_Entry",
    "tags": [["Sf_category", "entry_information"], ["Sf_framecode", "entry_information"], ["...", "..."]],
    "loops": ["..."]
}
```

`tags` is a list of `[tag name, value]` pairs, with the tag names written without the `tag_prefix`.
`loops` holds the saveframe's loops, in order.

## Loop

```json
{
    "category": "_Entry_author",
    "tags": ["Ordinal", "Given_name", "Family_name", "..."],
    "data": [
        ["1", "Claudia", "Cornilescu", "..."],
        ["2", "Gabriel", "Cornilescu", "..."]
    ]
}
```

`tags` are the loop's column names, and `data` its rows, in the same order. Values are strings, as in
NMR-STAR; `.` means that a value is not applicable and `?` that it is unknown.

## Example

Entry 15000, with all but its first saveframe left out, and only some of that saveframe's tags and loops:

```json
{
    "entry_id": "15000",
    "saveframes": [
        {
            "name": "entry_information",
            "category": "entry_information",
            "tag_prefix": "_Entry",
            "tags": [
                ["Sf_category", "entry_information"],
                ["Sf_framecode", "entry_information"],
                ["ID", "15000"],
                ["Title", "Solution structure of chicken villin headpiece subdomain containing a fluorinated side chain in the core\n"],
                ["Type", "macromolecule"],
                ["Version_type", "original"],
                ["Submission_date", "2006-09-07"],
                ["Accession_date", "2006-09-07"],
                ["Experimental_method", "NMR"],
                ["Experimental_method_subtype", "solution"],
                ["Details", "."]
            ],
            "loops": [
                {
                    "category": "_Entry_author",
                    "tags": ["Ordinal", "Given_name", "Family_name", "First_initial", "Middle_initials", "Family_title", "ORCID", "Entry_ID"],
                    "data": [
                        ["1", "Claudia", "Cornilescu", ".", "C.", ".", ".", "15000"],
                        ["2", "Gabriel", "Cornilescu", ".", ".", ".", ".", "15000"],
                        ["3", "Erik", "Hadley", ".", "B.", ".", ".", "15000"],
                        ["4", "Samuel", "Gellman", ".", "H.", ".", ".", "15000"],
                        ["5", "John", "Markley", ".", "L.", ".", ".", "15000"]
                    ]
                },
                {
                    "category": "_Datum",
                    "tags": ["Type", "Count", "Entry_ID"],
                    "data": [
                        ["13C chemical shifts", "77", "15000"],
                        ["15N chemical shifts", "40", "15000"],
                        ["1H chemical shifts", "223", "15000"]
                    ]
                },
                {
                    "category": "_Related_entries",
                    "tags": ["Database_name", "Database_accession_code", "Relationship", "Entry_ID"],
                    "data": [
                        ["PDB", "2JM0", "BMRB Entry Tracking System", "15000"]
                    ]
                }
            ]
        }
    ]
}
```

To browse a whole entry interactively, open
[this page](https://jsoneditoronline.org/?url=https://api.bmrb.io/v2/entry/15000).
