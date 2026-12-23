# Original restraint files: how they are converted, and what to do when the parser is updated

About 980 NMR entries of the PDB have no restraint file converted by wwPDB (`nmr_data`,
`nmr_restraints_v2`), only the file their authors deposited, `nmr_restraints/<mid>/<id>.mr.gz`, in the
format of whatever programs they used. For at least 250 more, wwPDB has a file, but with no restraints in
it (below). `reboxitory convert-mr` converts the original files of both to NMR-STAR, so that the
restraint tables can have them (`source` = `mr_converted`). These notes are for whoever works on it
next: how it works, how it was tested, what comes out wrong, and what to do when the parser is
updated. Written 2026-12-23, for `wwpdb.utils.nmr` 0.54.2.

## The parser

- **`wwpdb.utils.nmr`**, by Masashi Yokochi (PDBj-BMRB): Apache 2.0, on PyPI, source at
  <https://github.com/yokochi47/py-wwpdb_utils_nmr>. It is what wwPDB's OneDep uses, and what
  <https://github.com/yokochi47/bmrb-extract> (the user's pointer) is a web service around; we use the
  package directly, and nothing of bmrb-extract itself.
- Two version numbers: the PyPI package (0.54.2, 2026-12-02) and, inside it, `NmrDpUtility.__version__`
  (5.4.10). GitHub is ahead of PyPI (5.5.1 on 2026-12-18), and its `CHANGELOG.md` uses the inner number.
- The wheels for Python 3.9 to 3.14 have the compiled parsers. The pure-Python wheel would do, slowly.
- We call one workflow of it, `nmr-cs-mr-merge`, with the whole `.mr` file as file type `nm-res-mr`
  (`reboxitory/mr_worker.py`). The package splits the file by program, maps the atoms to the
  mmCIF and writes NMR-STAR. Of its settings, `permit_missing_cs_file` (added 2026-10-16) is what
  makes it work without a chemical shift file, and `remediation` has it use the mapping rules for old files.
- It needs the CCD for residues it doesn't come with. It looks for one file per component in a
  directory named by `ChemCompUtil.CC_CVS_PATH`, a module variable that `mr_worker.py` sets.
- For entries whose mmCIF has been revised, and with non-standard residues, it may fetch earlier versions of
  the mmCIF from `data.pdbj.org`. It goes on without them if it can't.

## The step

`reboxitory/mr_convert.py`, whose docstrings have the details. In short, for each entry:

1. `mr_worker.py` runs the parser in a process of its own, in the Python that has it
   (`REBOXITORY_MR_PYTHON`), with a time limit.
2. If nothing comes out of an AMBER file, it runs once more with the stray text commented out
   (`comment_stray_text`).
   The hash seed is fixed, and if more of the file is lost (left out, or not placed) than kept, two
   more are tried and the best result is used (`SEEDS`; below, "The result can vary").
3. One wrong atom name is corrected (`correct_atom_names`), and AMBER's chirality restraints
   are dropped from the torsion angles (`drop_chirality`).
4. The restraints are compared with the deposited models, per list and set of chains, and groups
   that are not where they should be are left out (`check`, `PARAMETERS`).
5. The rest goes to `<data>/mr-converted/<mid>/<id>_mr-converted.str.gz`, with a record, `<id>.json`, for every
   file tried. The release has the records as `mr_conversions` and `mr_conversion_groups`.

An entry is converted again when its `.mr` or mmCIF file, the parser's version, `CONVERTER_VERSION` or
`PARAMETERS` change. An entry that gets an `nmr_data` or `nmr_restraints_v2` file with restraints has its
converted file removed, and the ingest uses wwPDB's at once, even before that. The next ingest processes the entries whose converted file changed, and no others. A file that
failed (a crash, out of time) is not tried again until something changes: delete its record to have it
tried, or use `--force` for all of them.

**wwPDB files without restraints.** Of the entries in release 20261223T193218Z, 233 `nmr_restraints_v2`
files and 13 `nmr_data` files have none: in most of the former the conversion failed and left only a list of errors ("Not
handling restraint 1, ... not linked": 2B6G), and ten are empty. `restraints.has_restraints` tells them by
the absence of any restraint tag, without parsing them. The record of the converted file has the name, size and time of the
file it `replaces`, and `restraints.sources` uses ours only as long as wwPDB's is still that one.
244 of the 246 have an original file. In a sample of 49 (every fifth), 28 gave restraints, 26 of them
distances (1TBA was stopped after 7 minutes); most of the others have no restraints in the original either, only a table of atom names, or are
in formats of the 1990s (1TUS: DSPACE).

**The result can vary.** The parser's guesses about chains can depend on the order of Python's sets, which
is random in each process unless `PYTHONHASHSEED` is set. 2B6G gives 2,134 restraints with eight of ten seeds, and
35 with the other two: the protein's restraints are then looked for in the RNA. The first two
runs on the server had random seeds, and 2B6G came out wrong. It seems rare: of about 100 entries converted twice or
more, no other one varied. Records from before there were seeds have no `seeds`; those that lost more
than they kept are converted again (83 in release 20261223T214538Z), the others are left as they are. We haven't found the place in the parser. `guessCompIdFromAtomId`
(`mr/ParserListenerUtil.py`), which returns a set as a list, is one candidate.

The parser's own verdict is not used. It reports success for wrong conversions (2MGZ, 7T1N) and
failure for good ones (2B6G, 5X3Z, 6MCE).

### How misplaced restraints are told

- **Distances**: by the share of restraints and models within 2 Å of the upper bound, counting only
  restraints that reach past the neighbouring residue. A right restraint is missed by little, a
  misplaced one by far. In the test files it was at least 0.81 for right groups of 5 or more
  and at most 0.44 for wrong ones; the limit is 0.7. With the usual 0.5 Å there is no such gap: 7T1P's
  right ones have 0.66.
- **Torsion angles**: by the share within 10° of the range, and by the distances within the same
  chain. By themselves they say little, since a helix fits the next residue's angles nearly as well:
  lists shifted on purpose by a residue or two mostly still had 0.75 to 1.0. So the limit is 0.9, or 0.7 if most
  distances within the chain were kept, and if most were not, no torsion angle is. The chirality restraints have to
  go first: any structure satisfies them, so they hide the rest.
- **RDCs** can't be checked without fitting a tensor. They go by the distances of their chain.
- Wrong atom names in the right residue are not noticed (they are off by less than 2 Å). `fit`, at
  0.5 Å, is lower then: look at groups with a high `placement` and a low `fit`.

## Results with 0.54.2 (2026-12-23)

The test files are the 44 original files among the 48 NMR protein-RNA structures (with an exact BMRB link)
that had no distance restraints, and ten entries that have a wwPDB conversion to compare with. The
counts per entry are in `reboxitory/data/mr_baseline.json`. Average 51 s per file, longest 284 s (nine
at a time, on a 12-CPU machine), 0.5 to 1 GB of memory each. The results on Python 3.12 (the image's) and 3.14 were
identical for the four entries compared.

| | Entries |
|---|---|
| Converted, everything kept (33) | 2B6G 2ERR 2MB0\* 2MFC 2MFE 2MFF 2MFG 2MFH 2MKI\* 2MKK 2MS1 2MXY 2MZ1 5J0M 5J1O 5J2W 5N8L 5N8M 5X3Z 6G99 6GBM 6HPJ 6MCE 6MCF 6SDY 6WLH 7Q33 7Q4L 7QDD 7T1N 7T1O 7T1P 7VRL, of which 5J0M, 5J1O and 5J2W have RDCs only |
| Nearly everything kept (2) | 2MF0\* (but only 1,882 of the file's 8,090 distances were converted), 2MS0 (10 distances left out) |
| Partly (4) | 7ZEW and 7ZEX: good within the protein; of the lists between protein and RNA, parts left out. 7QDE: 59 of 175 distances. 2MGZ: 49 of 832 |
| Rejected (1) | 7ZAP\*: everything on the wrong residues |
| Nothing converted (4) | 2IHX, 2MKN: setup files pasted in. 2L5D, 4B8T: no restraints in the file |

\* on the second attempt, with stray text commented out.

Compared with wwPDB's conversions (all protein-RNA, but for 1L1M, protein-DNA):

- 1A1T, 2KG0, 2LEC, 5MPG, 1L1M and 2KH9, against `nmr_restraints_v2`, made by other software: 98 to 100 % of its
  atom pairs are found. The upper bounds of 2KG0 and 2LEC are 0.5 Å lower: ours are AMBER's r3, those
  are r4. 2KH9 has ambiguous docking restraints that the other leaves out.
- 2M8D, 6SNJ, 2MQP and 4BS2, against `nmr_data`: nearly identical, but probably made by this same package.
- `check` applied to wwPDB's own files keeps all their distances. Of their torsion angles it keeps all but 2M8D's 8 RNA angles.

### The first full run (2026-12-23, release 20261223T193218Z)

About 1 hour 45 minutes with 8 workers. The release has 855 of the files tried (it doesn't have every entry of the archive);
the 246 entries above were not among them yet. The 38 test entries it has came out exactly as in the baseline.

| Status | Files | Restraints kept | Left out |
|---|---|---|---|
| converted | 566 | 699,846 | |
| partly | 70 | 99,897 | 39,036 |
| rejected | 13 | | 3,739 |
| none | 203 | | |
| failed | 3 (4A52, 5OEO, 7F7N) | | |

636 entries gained restraints: 626 distances (729,735), 423 torsion angles (66,189), 34 RDCs (3,819).

**The check.** Of 2,035 groups of 5 or more distances, 1,839 have a placement of at least 0.95, and 81 are below 0.45. Between them
there is no clear gap, as there was in the test files: 61 at 0.8 to 0.95, 24 at 0.7 to 0.8 (kept), 30 at 0.45
to 0.7 (4,542 restraints, left out). Those near the limit can be wrong either way. In 6KH8, chain A is
kept (0.70) and chain B left out (0.63), with a `fit` of about 0.25 in both. 8BDV (1,881 restraints, 0.69)
is the largest one just below it.
More than half of the distances left out are two lists, of 7SUR and 7SUQ (18,026 of 33,939, placement 0.33).

**"none".** About 160 of the 203 files have no restraints that a reader could find by their
format: peak lists, shifts, order parameters, pseudocontact shifts, tables made by hand. (By patterns for each format, not read one
by one.) The other 45 or so do have some, and the parser gets nothing from them:

- AMBER files with only atom numbers: 2LO6, 2LVM, 2LY2, 2MWO, 2MWP, 5TBN, 5VX7, 5VZM. The numbers mean
  nothing without the topology file, so these can't be converted (5TBN, 5VX7 and 5VZM have
  coordinates pasted in that might serve). 7K1Q: the same with GROMACS.
- One syntax error, and the whole file is refused: 2M3T, 2MA2, 5LMY, 7BFS, 7Q48, 7Q6L, 7QA2, 7SHX, 8ONG.
- AMBER files that went through a spreadsheet, with tabs and quotes (`iat= "968," "-1,"`): 5HOU, 5HP0, 5HPD.
- Typographic quotes (`segid “A”`): 6ZDB, 7R68.
- Others: 2MP0, 2N18, 2MVZ, 6BUT, 6O7G, 5A4H, 5AHT, 7RPM (Rosetta), ...

The spreadsheet and quote ones could be cleaned before the parser, as `comment_stray_text` does: five
entries. Not done.

**"failed".** 5OEO was our mistake (some items of the parser's report are plain texts; fixed 2026-12-23,
and it gives 1,976 distances). 4A52 crashes the parser. 7F7N takes more than the 30 minutes allowed.

### The second run (2026-12-23, release 20261223T214538Z)

The 244 entries whose wwPDB file has no restraints, and 5OEO. 118 of the 244 gained restraints, so 755
entries have converted ones now: 739 with distances (867,366 restraints), 488 torsion angles, 46 RDCs. Of the others 121 are "none",
3 rejected, 2 failed: 1TBA (more than 30 minutes) and 2P80 (a crash). Only 607 of the 138,238
distances were left out. The 49 of the sample came out as they had here, but for 2B6G (above, "The result can vary").

## Known problems of the parser, and what we do about them

Check each when the parser is updated; one that is fixed lets us remove something.

| Problem | Entries | Here | If it is fixed |
|---|---|---|---|
| RNA `H2''` is read as the hydroxyl `HO2'`. In X-PLOR's older names it is `H2'`. The rule was made for residue 5MC (DAOTHER-9317; `mr/ParserListenerUtil.py`) and should apply only where the file also has an `H2'` | 7T1N, 7T1O, 7T1P | corrected | remove `correct_atom_names` |
| An AMBER file is refused as a whole for text between its `&rst` blocks: a comment wrapped onto a second line, a paragraph of explanation | 2MB0, 2MKI, 2MF0, 7ZAP | second attempt | remove `comment_stray_text` |
| AMBER's automatic chirality restraints are listed as torsion angles, in 4BS2's `nmr_data` file (wwPDB's) also with wrong ranges (170..190 for 60..80) | most AMBER files | dropped | remove `drop_chirality` |
| Residues put on the wrong chain or number | 2MGZ, 7QDE, 7ZAP, parts of 7ZEW and 7ZEX | left out | nothing: `check` stays |
| Setup files pasted in with the restraints: CYANA's (2IHX), HADDOCK's (2MKN) | 2IHX, 2MKN | not converted | nothing |
| Ambiguous docking restraints get every combination of atoms, up to 15,000 rows for one | 2KH9 | kept as they are | nothing |
| Crashes: "The list must have the same number of elements as the number of tags" | 4A52 | recorded | nothing |
| Crashes: `FileExistsError` for a `...-ignored` link, when it splits a file with X-PLOR scripts in it | 2P80 | recorded | delete its record |
| Doesn't finish in 30 minutes | 7F7N, 1TBA | stopped, recorded | nothing |
| The result depends on the hash seed | 2B6G | `SEEDS` | one seed is enough |
| Some restraints can't be placed | most; 14 % of 2MFC's distances | counted (`n_not_placed`) | nothing |

As far as we know, none of these had been reported to the author when this was written. The first is the clearest to report.

The newer version on GitHub (5.5.1, 2026-12-18) was tried on eight of the problem files: 2IHX, 2MB0, 2MGZ,
2MKN, 7QDE, 7T1N, 7ZAP and 7ZEX. It did no better on any.

## When the parser is updated

1. Look at its changelog for the problems above, and for the input parameters `mr_worker.py` sets.
2. In a new environment, install the new version without the old pins, and make the new pins:

   ```sh
   python -m venv /tmp/mr && /tmp/mr/bin/pip install wwpdb.utils.nmr==<new version>
   /tmp/mr/bin/pip freeze    # for requirements-mr.txt
   ```

3. Convert the 54 test files with it and compare with the baseline (they are in any mirror of the
   archive; about 10 minutes with 8 workers). `--ids` with `--output` leaves the ingest's files alone:

   ```sh
   REBOXITORY_MR_PYTHON=/tmp/mr/bin/python reboxitory convert-mr --output /tmp/mr-check \
     --ids reboxitory/data/mr_baseline.json --compare reboxitory/data/mr_baseline.json --summary /tmp/mr_new.json
   ```

   It prints a line for each entry with other counts, the largest losses first. The record of an
   entry (`/tmp/mr-check/<mid>/<id>.json`) says what the parser reported, and `--keep-work DIRECTORY`
   keeps its working files and full report.
4. Run the tests with the real parser: `REBOXITORY_MR_PYTHON=/tmp/mr/bin/python python -m pytest tests/test_mr_convert.py`.
5. Try removing the workarounds in the table, one at a time.
6. Commit `requirements-mr.txt`, the new `mr_baseline.json` and these notes together, and rebuild the image. The next
   `convert-mr` converts every file again, because the version changed; files that come out the
   same are not written again, so the ingest processes only the entries that changed.

To see what a new version did to all of them: run it with `--summary` before and after, and `--compare`.

## Open questions

- **Is wwPDB about to release these itself?** The changelog's entry of 2026-10-16 is for "NMR data
  remediation Phase 3", which looks like these very entries. If so, they will appear in `nmr_data` and
  this step runs out of work by itself: each one that does is dropped here. To ask: Masashi Yokochi.
- The groups near the limit (above): has anyone a better way to tell them than one number? Changing `PARAMETERS`
  converts every file again.
- Entries deposited without hydrogens have their restraints left out ("cannot be checked"), although the
  ingest could measure them with Reduce's hydrogens.
