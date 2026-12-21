# How the MCP server is powered

A short map of the approach. Details: [documentation/beta.md](documentation/beta.md) (the tools),
[geometry/README.md](geometry/README.md) (the structure database and its scientific caveats),
[geometry/TODO.md](geometry/TODO.md) (plan and decisions),
[geometry/QUESTIONS.md](geometry/QUESTIONS.md) (the questions it was built for),
[geometry/SCIENCE.md](geometry/SCIENCE.md) (caveats in short, and recommended changes).

## The idea

An agent asking a scientific question of BMRB should aggregate on our servers, not download
entries. So the server offers a few **parameterised tools** for common questions, and two
**general query tools** (`query_nmrstar`, `query_structure_geometry`) for everything else. Tools
return measurements and counts with the criteria as parameters; the definitions ("what is a
hydrogen bond", "what is a slow ring flip") stay with the caller and are echoed back.

```
MCP client ──POST /v2/mcp──┐                      ┌─ PostgreSQL (NMR-STAR archive, web.chem_shifts)
                           ├─ mcp.server.run_tool ┼─ Redis (whole entries; call slots)
REST ──────/v2/beta/<tool>─┘   (one code path)    └─ HTTP → geometry service → DuckDB release file
```

## Two data stores

**PostgreSQL**, which the API already had: every NMR-STAR tag of every entry as tables, plus the
`web.chem_shifts` view. It is current to the last load and good at lookups by entry. The shift,
condition, sequence, link and ring-flip tools query it.

**DuckDB**, new, for structure geometry and anything joined to it. Why:

- **The workload is analytical.** Questions are scans, joins and `GROUP BY`s over tables of 10⁷–10⁹
  rows (every proton of every model of every structure). A columnar engine answers those in
  seconds on one machine; the tables are sorted by entry so per-entry lookups stay fast too.
- **A release is one read-only file.** The weekly ingest builds `reboxitory.duckdb` (plus Parquet
  copies) in a new directory and switches a `current` symlink. There is no server to run, no
  migration, a release can be copied or rolled back as a file, and every answer names the release
  it came from.
- **Arbitrary SQL can be offered safely.** The file is opened read-only with file access,
  extensions and configuration locked; one `SELECT` per call, with a timeout, row cap, and thread
  and memory limits. That lets an agent write its own query rather than wait for us to add a tool.
- **It builds from Parquet.** Each PDB entry is processed once into small Parquet files (a cache
  keyed by file date, pipeline version and stage parameters), so a weekly run recomputes only
  what changed and the release is assembled by DuckDB reading those files.

## Precompute geometry, decide at query time

Structure processing (gemmi, Reduce hydrogens, DSSP, FreeSASA) is slow, so it is done once, and
what is stored is **geometry on generous cutoffs with every distance and angle**, not verdicts.
A stricter criterion, a different calibration or a different set of structures is then a `WHERE`
clause, not a rerun. Literature constants (ring-current intensities, field coefficients,
random-coil shifts) are tables with citations, applied by views, so alternatives sit side by side.

## What is joined together

All in one DuckDB file, keyed so that one query can cross them:

| Family | Tables (examples) |
|---|---|
| Structures | `entries`, `chains`, `entities`, `residues` (DSSP, φ/ψ, accessibility), `rings` |
| Interactions | `contacts` (N–H···ring), `interactions` (H-bonds, salt bridges, metals, X–H···π, cation–π), `metal_coordination`, `covalent_links` |
| Side chains | `groups`, `sidechains` (χ, rotamers), `protonation` |
| Per-proton shift terms | `proton_terms`, `ring_protons`, calibration tables, views `proton_shift_terms`, `proton_field_shifts` |
| NMR ensembles | `ensemble_residues`, `bond_order`, `backbone`, `structure_pairs` (NMR vs. crystal, NMR vs. NMR) |
| NMR restraints | `distance_restraints`, `torsion_restraints`, `rdc_restraints`, measured in every model |
| BMRB shifts | `bmrb_shifts`, `bmrb_shift_lists` (conditions), `bmrb_sequences`, random-coil and statistical references, `shift_pairs`, RCI |
| The bridge | `bmrb_links` → `bmrb_entity_map` → `bmrb_residue_map`; view `bmrb_shifts_mapped` |
| Which structures | `chain_sets` (`pisces`, `cluster30`, `cluster95`, `bmrb`), `entity_clusters` |

The bridge is the point: BMRB's shifts are **copied from PostgreSQL into the DuckDB file at
release time** and mapped residue by residue to PDB chains by sequence alignment, so "the amide
shift of every residue whose N–H points at a Trp ring, against its random-coil value, by pH" is
one SQL statement instead of a join across two services. The cost is that these shifts are as old
as the release (weekly), while the PostgreSQL tools are current.

## The tool layer

- One function, `mcp.server.run_tool`, validates arguments against the tool's JSON schema and
  runs it; MCP (`POST /v2/mcp`, stateless) and REST (`/v2/beta/<tool>`) are thin wrappers, so they
  cannot drift apart.
- Everything is read-only: a read-only PostgreSQL role in a `REPEATABLE READ, READ ONLY`
  transaction with a statement timeout; a read-only DuckDB file behind an HTTP service that the
  API calls (the two code bases share nothing else).
- A shared cap on concurrent calls (503 + `Retry-After`), row and group caps with `truncated`
  flags.
- Every result carries **provenance**: data snapshot or release, tables, arguments with defaults
  filled in, counting unit, method notes. Numbers can be reproduced and their definitions seen.

## What to keep in mind

The database stores building blocks, and several of them are rough (vacuum electrostatics, ring
currents from protein rings only, Reduce's hydrogens, deposited shifts with no referencing
check). The list is in [geometry/README.md](geometry/README.md#scientific-caveats-and-known-problems)
and [documentation/beta.md](documentation/beta.md#interpreting-the-numbers).
