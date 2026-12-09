# Structure geometry × NMR: the plan

**Keep this file current.** It is the working plan for everyone (people and agents) working on
the structure geometry service and its BMRB API endpoints. When you finish, start, or change
anything here:

- tick its checkbox (`[x]`), or mark it `[~]` with a note while it is in progress;
- update the workstream's **Status** line (what works now, what doesn't, the branch or commit);
- add what you learned that the next person needs (a surprise in the data, a decision, a reason
  something was not done) under the workstream, and dated decisions under [Decisions](#decisions);
- add new work you discover as new checkboxes rather than doing it silently;
- update the [question coverage](#the-questions) table when a question becomes answerable.

Edit only your own workstream's section when several people work in parallel (sections are far
enough apart to merge cleanly), and the shared sections at merge time.

## Goal

Agents (through the BMRB MCP server, or the `/beta` REST endpoints) and people should be able
to answer questions that combine NMR data from BMRB with structure geometry from the PDB, such as
those [below](#the-questions). The aim is **building blocks, not one endpoint per question**:
well-described tables and a few general tools that an agent combines in SQL, with every choice
(cutoffs, which structures, which calibration, what counts as "slow exchange" or "unusual")
left to the user and reported in the result's provenance.

Principles:

- Precompute only what doesn't depend on a choice (geometry, factors, mappings); apply choices at
  query time.
- Every table says what one row is, which models it covers, and where its numbers come from.
- Constants from the literature live in tables with their citations, checked against the
  publication: never typed in from memory.
- Three scopes of structures everywhere: **all** of the PDB, the structures **linked to BMRB**
  entries (exact links by default, author links on request), and **non-redundant** subsets
  (PISCES, X-ray only; and sequence-cluster representatives, which include NMR).

## Where things are

- `geometry/` (this directory): the pipeline and its HTTP service (Python package `reboxitory`,
  formerly the separate Reboxitory repository, history kept). Its own image (Debian: DSSP,
  Reduce, freesasa), its own containers.
- `server/docker-compose.yml`: one `docker compose up --build -d` runs the API and the geometry
  service; `docker compose run --rm geometry-ingest` builds a release. webapi reaches the
  geometry service at `http://geometry:8100` on the compose network (`GEOMETRY_URL`). Settings:
  `server/.env` (see `server/.env.example`).
- `server/wsgi/bmrbapi/mcp/`: the MCP tools (`tools/structures.py` calls the geometry service).
- The pipeline's extension points: `reboxitory/stages/` (see its `__init__.py`). New per-entry
  tables are **EntryStages**; tables built once per release are **ReleaseSteps**. Each stage is
  one module with its own tables and an `ENABLED` flag; the core (`structure.py`, `ingest.py`,
  `schema.py`) doesn't change when a stage is added. `structure.EntryData` holds what a stage gets.
- Tests: `geometry/tests/` (`python -m pytest`; `test_stages.py` checks every stage's tables),
  `server/wsgi/bmrbapi/mcp/tests/` (`python -m unittest discover -s bmrbapi/mcp/tests -t .` from
  `server/wsgi`).

## Status board

| | Workstream | Branch | Status |
|---|---|---|---|
| A | Whole-PDB scale, sequence clusters, sets | `geometry-a-scale` | stubbed |
| B | Non-polymer atoms and recorded links | `geometry-bc-interactions` | stubbed (data kept in `EntryData`) |
| C | Interactions | `geometry-bc-interactions` | stubbed |
| D | Side-chain groups, chi angles, rotamers | `geometry-di-sidechains` | stubbed |
| E | Shift terms per proton, calibrations | `geometry-e-shift-terms` | stubbed |
| F | BMRB shifts in the geometry database, reference shifts | `geometry-f-shifts` | stubbed |
| G | Ensembles, cross-entry comparisons | `geometry-g-ensembles` | stubbed |
| H | NMR restraints | `geometry-h-restraints` | stubbed |
| I | Deposited protonation states | `geometry-di-sidechains` | stubbed |
| J | MCP and `/beta` REST endpoints, documentation | `geometry-j-beta-api` | stubbed |
| K | Integration, deployment, first full ingest | `geometry` | in progress |

---

## A. Whole-PDB scale, sequence clusters, sets

**Status:** stubbed: `Archive.all_entry_ids()`, `ingest --all`, `stages/clusters.py`.
**Serves:** every question about "the PDB"; 4 and 7 (counting proteins, not entries).

The PDB is ~230,000 entries (12× the current release), with much larger X-ray and EM
structures: ~10⁸ residues, ~10⁹ atoms. The server has 400 GB of memory and fast SSD storage.
On it, the current 19,829-entry run processed 934 entries in 205 s and built the release
(7 tables) in ~90 s (2026-12-09).

- [ ] `Archive.all_entry_ids()` and `reboxitory ingest --all`: every entry in the archive.
      Entries with no protein are "skipped", as now.
- [ ] Measure a full run (time per entry by size, memory per worker, release build time per
      table). If the release build's per-file reads are slow at 230,000 entries × N tables, write
      per-batch Parquet files instead of per-entry ones.
- [ ] Very large entries: Reduce reads PDB format (99,999 atoms; chain IDs), so check what
      happens on the largest entries (ribosomes, capsids); assembly expansion is already capped
      (`MAX_ASSEMBLY_ATOMS`). Decide the fallback (skip Reduce and build hydrogens? split?) and
      record it in `entries.error`/`hydrogens`.
- [ ] Obsolete entries: an entry that leaves the archive must leave the release.
- [ ] Sequence clusters (`stages/clusters.py`): load the RCSB's weekly MMseqs2 clusters of
      protein entities at each identity level into `entity_clusters`; download into the PISCES
      directory, reuse the newest on failure.
- [ ] Non-redundant sets from clusters: one representative chain per cluster at 95 % (and
      perhaps 30 %), chosen by a documented rule (such as best resolution, NMR when no X-ray),
      as `chain_sets` rows (`cluster95`, ...). PISCES is X-ray only, so this is the
      non-redundant set that includes NMR.
- [ ] The MCP/statistics `set_name` parameter: document "all" (null), "bmrb", "pisces" and the
      cluster sets everywhere it appears.
- [ ] Query cost at full scale: sort orders that make `pdb_id` lookups cheap, query timeouts
      that fail cleanly within uwsgi's 300 s `harakiri`, DuckDB memory/threads for the server.

## B. Non-polymer atoms and recorded links

**Status:** `EntryData.file.hetero` (ligands, metals, water; all models) and
`EntryData.file.block` (the mmCIF block) are kept; `stages/covalent_links.py` is stubbed.
**Serves:** 6 (disulfides, metals), 10 (water, metals), 18 (metal sites).

- [ ] `covalent_links`: every `_struct_conn` record (disulfides, metal coordination, covalent
      ligands, glycosylation, crosslinks), both partners resolved, with the model-1 distance.
- [ ] Assembly copies of non-polymer atoms (the generators list non-polymer subchains too; the
      core's `Context.copies` has only polymer chains).
- [ ] Optionally a table of the non-polymer residues themselves (metal ions and their
      coordination; ligand codes), if interactions doesn't cover what queries need.

Known: the 31 Asn/Gln/His residues without a Reduce flip decision (2026-12-09) are covalently
linked (lasso and lactam peptides: 2MAI, 6OBW, 6OC2/4, 6OLD, 6V1N; covalent ligands: 2ID4, 8PAY;
the His-Tyr crosslink of cytochrome c oxidase: 2Y69, 7COH, 1EHK, 3S8G), have incomplete rings
(1L6U, 1L6V, 8A6M), or overlap another atom (2PE9, 1NYJ, 2BFD, 2VQP, 3KIN, 2WOL). The file's
struct_conn records only some of these; interactions (C) should find the rest by geometry.

## C. Interactions

**Status:** stubbed: `stages/interactions.py`.
**Serves:** 1, 6, 10, 11, 12, 13, 18.

- [ ] One neighbour search per entry (model 1, in the assembly), classifying: hydrogen bonds for
      every donor/acceptor (backbone, side chain, water, ligand), salt bridges, metal
      coordination, disulfides (and other bonds the file doesn't record), X-H…π for N-H, O-H,
      S-H and C-H (generalizing `contacts`), cation-π.
- [ ] Criteria as `PARAMETERS`, stored generously (looser than any usual definition) with the
      geometry measured, so queries tighten them in `WHERE`, as `contacts` does.
- [ ] Ambiguity: H-bonds through Reduce-placed rotatable hydrogens (Ser/Thr/Tyr OH, Lys NH3+,
      Cys SH, water) and flipped/uncertain Asn/Gln/His carry a flag.
- [ ] Tests with known cases (a salt bridge, a metal site, a disulfide, a water-mediated bond).

## D. Side-chain groups, chi angles, rotamers

**Status:** stubbed: `stages/groups.py`, `stages/sidechains.py`. Per-atom solvent
accessibility is now kept (`EntryData.atom_sasa_chain/assembly`, aligned with
`Chain.atom_names`).
**Serves:** 6 (SG exposure), 8 (methyls), 12 (NH2), 16 (rotamers).

- [ ] `groups`: each side-chain functional group (methyls, hydroxyls, thiol, amides, amine,
      guanidinium, carboxylates, imidazole, indole N-H) with its own solvent accessibility, and its
      surroundings: nearest proton of another residue, counts within cutoffs.
- [ ] `sidechains`: chi1-chi5, and a rotamer name from a published, citable scheme (chi bins named
      as the penultimate rotamer library does). Not MolProbity's contours unless their licence
      allows it.

## E. Shift terms per proton, calibrations

**Status:** stubbed: `stages/proton_terms.py`, `stages/calibrations.py`. `ring_protons`
(aromatic protons, every model, Haigh-Mallion factors by ring type, chain and assembly scopes) is
live.
**Serves:** 14, 17, and the ring-current question below.

- [ ] Ring-current factors for every proton (HN, HA, side chains, methyls), not only aromatic ones.
- [ ] Electric field along each X-H bond (Buckingham) from published partial charges (a force
      field whose terms allow redistribution; record which).
- [ ] Hydrogen-bond geometry terms for amide and other protons (from C's criteria, or computed
      here).
- [ ] Decide the volume: every hydrogen of the PDB is ~10⁹ rows. Options: model 1 everywhere and
      all models for NMR; or only protons with a non-negligible term. Document it in the table.
- [ ] `ring_current_calibrations` (and electric-field coefficients): published constants with
      citations, each checked against the publication or against code that cites it. Empty is
      better than wrong; the user chooses the default (see [Open questions](#open-questions)).

## F. BMRB shifts in the geometry database, reference shifts

**Status:** stubbed: `reboxitory/bmrb_db.py`, `stages/bmrb_shifts.py`,
`stages/reference_shifts.py`; `ingest --bmrb postgres` calls `bmrb_db.read_links`.
**Serves:** the shift side of nearly every question: 1, 2, 5, 6, 10-18.

Shifts are copied into the geometry database at release time (BMRB releases weekly anyway), so
any shift can be joined to any geometry in one SQL query through `bmrb_residue_map`, instead of
a tool per question joining across two databases (decided 2026-12-09).

- [ ] `bmrb_db.connect/read_links`: read the BMRB-PDB links and entity sequences straight from
      BMRB's PostgreSQL with the API's `configuration.json` (`BMRB_API_CONFIG`), read-only; the
      same rows the API's `/mappings/bmrb/pdb/sequences` gives.
- [ ] Then remove that endpoint and the service-key mechanism (`require_local_or_key`,
      `has_service_key`, `internal-api-keys`, `X-BMRB-API-Key`) from the API, and the key and
      header code from `reboxitory` (`bmrb_request_headers`, `bmrb_api_key`), with their tests
      and documentation.
- [ ] `bmrb_shifts` and `bmrb_shift_lists`: every assigned shift of protein entities, and each
      shift list's conditions (temperature, pH, pressure, ionic strength; spectrometer fields if
      cheap), keeping list identity and ambiguity codes.
- [ ] `random_coil_shifts`: a published random-coil table with neighbour corrections (licence
      and citation checked).
- [ ] `shift_statistics`: mean and SD by residue, atom and DSSP class of the mapped residue,
      from this release's data, so "unusual" can be a z-score.
- [ ] Views for comparing paired protons: geminal pairs (CH2, NH2, Val/Leu methyls) and the two
      sides of aromatic rings, with both ambiguity codes, so stereo-assignment is a visible
      choice.

## G. Ensembles, cross-entry comparisons

**Status:** stubbed: `stages/ensembles.py`, `stages/structure_pairs.py`.
**Serves:** 4 (NMR vs X-ray RMSD), 15 (order parameters, in part).

- [ ] `ensemble_residues`: per-residue spread across the models of an ensemble, after
      superposition.
- [ ] `bond_order`: S² of bond vectors (N-H, CA-HA, methyl axes) across the models, clearly
      labelled as the spread of the deposited models, not a measured order parameter (BMRB has
      those: `query_nmrstar` on the order parameter saveframes).
- [ ] `backbone`: CA (and perhaps N, C, O) coordinates per residue, model 1 (and all models for
      NMR, if structure_pairs compares ensembles).
- [ ] `structure_pairs`: NMR/X-ray (and other) pairs within a sequence cluster, superposed on
      aligned residues, with RMSD; a documented bound on partners per entry.

## H. NMR restraints

**Status:** paused at a checkpoint (2026-12-09): investigation done (below); no code yet.
`stages/restraints.py` is still the stub, `ENABLED = False`. Branch `geometry-h-restraints`.
**Serves:** 16 (intra-residue NOEs by rotamer), and NOE-based questions generally.

- [x] Find where the wwPDB archive keeps NMR restraint data and how many entries have it in a
      usable form (findings below, 2026-12-09).
- [ ] Core hook for extra source files (step 1 of the resume plan).
- [ ] `distance_restraints` from `nmr_data` files (step 2).
- [ ] The same from `nmr_restraints_v2` files, with pseudo-atom expansion (step 3).
- [ ] Tests, cost measurement, `ENABLED = True` (step 4).

### Findings (2026-12-09, from files.wwpdb.org listings; all files dated 2025-09 or later)

Three directories under `pub/pdb/data/structures/divided/`, each divided like mmCIF (`l2/` for
1l2y), with files directly in the two-letter directory (no per-entry subdirectory):

| Directory | Files | Entries | What |
|---|---|---|---|
| `nmr_data/` | `<id>_nmr-data.str.gz`, `<id>_nmr-data.nef.gz` | 4,706 | wwPDB's current "NMR data" files: NMR-STAR 3 with shifts and restraints (and NEF). Every new deposition (all 8xxx/9xxx NMR entries) plus a remediated subset of older ones (2,253 2xxx). 338 MB of `.str.gz`. |
| `nmr_restraints_v2/` | `<id>_mr.str.gz` | 9,856 | The older remediated restraints (NMR Restraints Grid pipeline: Wattos/FormatConverter/CCPN; Doreleijers et al. 2009, J Biomol NMR 45:389, cited in the file header). Entries up to about 2020 (only 3 entries 8xxx/9xxx). 494 MB. |
| `nmr_restraints/` | `<id>.mr.gz` (plus copies of the `nmr_data` files) | 11,505 | The original deposited restraint files, in each program's own format (XPLOR/CNS, CYANA, AMBER, ...). Not parsed here. |

Coverage: RCSB search gives 14,971 NMR entries (14,785 solution + 197 solid-state, 2026-12-09).
Of those, 4,704 (31 %) have `nmr_data`; 11,286 (75 %) have `nmr_data` or `nmr_restraints_v2`
(3,274 have both); 12,269 (82 %) have any restraint file. ~980 have only the original `.mr`.

**`nmr_data` (`_nmr-data.str.gz`): reliable mapping, pseudo-atoms already expanded.**
- Distance restraints: saveframes of category `general_distance_constraints`, loop
  `_Gen_dist_constraint`; list attributes `Constraint_type` (NOE, hydrogen bond, general
  distance, "NOE (lower bound)", ...) and `Potential_type` (square-well-parabolic,
  upper-bound-parabolic, lower-bound-parabolic, ...). Also torsion and RDC saveframes (not used).
- One row per atom pair: `Index_ID` (row), `ID` (restraint), `Combination_ID` (rare, ~1 %),
  `Member_ID`, `Member_logic_code` (`OR` for ambiguous/expanded members, else `.`).
  Bounds: `Target_val`, `Distance_lower_bound_val`, `Distance_upper_bound_val` (either bound can
  be `.`: upper-only lists ~2 %, lower-only lists exist).
- Atoms: `Entity_assembly_ID_n` + `Comp_index_ID_n` + `Comp_ID_n` + `Atom_ID_n` (IUPAC/PDB names
  as in the mmCIF), plus the depositor's `Auth_asym_ID/Auth_seq_ID/Auth_comp_ID/Auth_atom_name`
  (e.g. `HB*`, `HD1*`, `HN`, `HB1`). wwPDB has expanded every pseudo-atom into explicit `OR`
  members (HB* → HB2, HB3; HD1* → HD11-13) and renamed atoms (author HB1 → HB3).
- Mapping: the assembly saveframe's `_Entity_assembly` loop gives `Asym_ID` = mmCIF
  **label_asym_id** (and `PDB_chain_ID` = auth); `Comp_index_ID` = mmCIF **label_seq_id**.
  Checked on 19 entries (1l2y, 2l21, 2mes, 8ubh, 9ub0, and 14 random): every atom maps to the
  current mmCIF except atoms the model lacks (Met1 `H` where the model has H1-3; protonated Asp
  `HD2`), and one ligand (8vsw HTU: non-polymer, no label_seq_id). Non-polymer entity assemblies
  can list several asym IDs (`C,D,E,F`): map only when it is a single asym ID.
- Size: median ~1,500 atom pairs per entry; 2MES is the outlier (719,207 pairs, 7.8 MB gz,
  pynmrstar parses it in 1.1 s; 10 models).

**`nmr_restraints_v2` (`_mr.str.gz`): residue mapping good, pseudo-atoms NOT expanded.**
- Same categories; loop tags differ: `ID`, `Member_ID`, `Member_logic_code`, `Distance_val`,
  bounds, plus `PDB_strand_ID/PDB_residue_no/PDB_atom_name` (auth) and `Auth_atom_name`.
  Some lists have no `_Gen_dist_constraint` loop at all (only `_conv_err`/`_parse_err` loops):
  skip them. Bounds are converted correctly (XPLOR `d d- d+` 3.567 3.567 0.892 → 0.0/4.459).
- Mapping: `Entity_assembly.Asym_ID` + `Comp_index_ID` matched label ids on 17 entries (2l21:
  Comp_index 22 = auth 1906). 2l2x (thiostrepton): comp IDs in mixed case (`Qua` vs `QUA`):
  compare case-insensitively. Check comp_id per residue and leave a member unmapped on mismatch
  (the files were made against 2008-2020 coordinates).
- Pseudo-atoms seen (20 files): only methyls `MB, MG, MG1, MG2, MD, MD1, MD2, ME` and symmetric
  groups `QD, QE` (Phe/Tyr), `QH1, QH2` (Arg); methylene pairs are already OR members. 10-35 %
  of atom references are pseudo-atoms, so expansion is needed for distances.
- Expansion rule (structural, needs no literature table; the IUPAC 1998 recommendations PDF
  could not be downloaded to check names against): `M<S>` = the three hydrogens of the residue's
  one methyl whose hydrogen names start with `H<S>` (group by name minus the last character, keep
  the group of 3: Thr MG → HG21-23, not HG1; Ile MG → HG21-23; Ile MD → HD11-13); `Q<S>` = every
  hydrogen whose name starts with `H<S>` (QD → HD1, HD2; QH1 → HH11, HH12). Anything else
  unexpanded stays unmapped.

### Decisions so far

- Source preference per entry: `nmr_data` if present, else `nmr_restraints_v2`; one file per
  entry. Original `.mr` files are not parsed (many formats; the remediated files exist for 92 %
  of entries with any restraints).
- Distances from the **deposited** coordinates (re-read from `EntryData.file.block` with
  `gemmi.make_structure_from_block`, hydrogens kept, first altloc), not Reduce's or the built
  hydrogens: the restraints were refined against the deposited models, and this is the same
  with or without Reduce. An atom the deposited model lacks gets null distances.
- Distances in every model: a `distances` LIST<FLOAT> column (DuckDB lists are 1-based, so
  `distances[1]` is model 1) plus `d_min/d_mean/d_max`. Estimate: ~20 M rows × ~20 models over
  the archive (~2 GB of floats before compression); measure before committing to it.
- How ambiguous members combine (r⁻⁶ sum, r⁻⁶ average, minimum, centre) is the user's choice
  at query time; document the options in the table description.
- pynmrstar 3.6.1 (same pin as the API's `server/wsgi/requirements.txt`) is installed in the
  geometry venv; still to be added to `geometry/pyproject.toml`.

### Resume plan, in order

1. Core hook (minimal, list as a core change in the report):
   - `stages/__init__.py`: `EntryStage.sources: Callable = None`, `(archive, pdb_id) ->
     list[Path]`; `stage_sources(archive, pdb_id) -> {stage name: [Path]}` for enabled stages.
   - `ingest.process_entries`: call it per entry; `_cache_key` adds `extra_sources` (relative
     path, size, mtime of each) only when non-empty (keys of other entries stay the same); pass
     the paths in the job tuple to `process_entry(..., sources=...)`.
   - `structure.py`: `process_entry(..., sources=None)`; `EntryData.sources: dict` (default
     empty, after `_models`).
2. `stages/restraints.py`: `sources()` looks for `<divided>/nmr_data/<mid>/<id>_nmr-data.str.gz`
   then `<divided>/nmr_restraints_v2/<mid>/<id>_mr.str.gz`, `<divided>` being
   `archive.mmcif_dir.parent` (don't change archive.py). `run()` parses with pynmrstar, maps via
   `_Entity_assembly`, builds a (models, atoms, 3) array from the deposited structure with NaN for
   missing atoms, computes all pair distances with numpy.
   Columns (draft): pdb_id, source (`nmr_data`/`nmr_restraints_v2`), list_id, list_name
   (framecode), constraint_type, potential_type, restraint_id, member_id, combination_id,
   logic_code, p1_/p2_ label_asym_id, label_seq_id, auth_asym_id, auth_seq_id (from the model),
   comp_id, atom (in the structure, null if unmapped), atom_id (as in the file, may be a
   pseudo-atom), auth_atom (depositor's name); target, lower, upper (Å); mapped (B);
   distances (list), d_min, d_mean, d_max.
3. v2 support with the pseudo-atom rule above (one file row → several table rows sharing
   `member_id`; `atom_id` keeps the pseudo-atom).
4. Fixtures in `tests/data/restraints/`: `1l2y_nmr-data.str.gz` (9 KB) and `1l2y_mr.str.gz`
   (7 KB; has methyl pseudo-atoms). Tests in `tests/test_restraints.py`: mapping, expansion,
   distances against a hand computation, and an end-to-end ingest in a temporary archive showing
   that touching the restraint file changes the cache key. Measure per-entry cost (2l21, 2mes are
   in the scratchpad), then `ENABLED = True`.

Investigation files (scratchpad, may be gone): `/tmp/claude-1000/s/618322661849/scratchpad/h-restraints/`
(`files_*.txt` listings, `dl/` and `dl2/` downloads, `scripts/mapcheck*.py`).

Open questions for the user:
- Does the server's archive mirror include `divided/nmr_data` and `divided/nmr_restraints_v2`
  (~0.8 GB together)? The stage finds nothing without them.
- Is the per-model `distances` list worth its volume, or are min/mean/max enough?

## I. Deposited protonation states

**Status:** `EntryData.file.deposited_hydrogens` (the file's hydrogens per model and residue) is
kept; `stages/protonation.py` is stubbed.
**Serves:** 18 (His tautomers, consistency across models, metal sites).

- [ ] `protonation`: each titratable group, each model: the depositors' protonation (from their
      hydrogens) and Reduce's.

## J. MCP and `/beta` REST endpoints, documentation

**Status:** stubbed (nothing yet).

- [ ] Every MCP tool also as a REST endpoint under `/beta/` for people and agents without an MCP
      client: generated from the MCP tool registry (same name, same JSON input schema and
      validation, same result with provenance), so the two can't drift apart.
- [ ] Documentation for the `/beta` endpoints on a new page, linked only from a small note at the
      bottom of the main README (so they don't appear on the GitHub front page).
- [ ] Tool descriptions and server instructions: describe the new tables as they land (the
      `query_structure_geometry` description lists them), the sets (all, bmrb, pisces, clusters),
      and which choices belong to the user.
- [ ] Question 9 (residues arranged like an active site): point agents to the RCSB's structure
      motif search in the server instructions; nothing to build here.
- [ ] Retire `bmrbapi/views/reboxitory.py` (never registered) if `/beta` replaces it.

## K. Integration, deployment, first full ingest

**Status:** in progress on `geometry` (from `v2`).

- [x] Reboxitory brought in under `geometry/` with its history (git subtree).
- [x] Compose: `geometry` and `geometry-ingest` services in `server/docker-compose.yml`;
      `GEOMETRY_URL` for webapi; `server/.env.example`.
- [x] Stage framework (`reboxitory/stages/`), `EntryData`, stubs, `tests/test_stages.py`.
- [ ] Merge each workstream branch; resolve schema/description conflicts; bump
      `PIPELINE_VERSION` once per merge that changes per-entry output.
- [ ] Deploy on the server; first `--all` ingest; check counts and timings here.
- [ ] Retire the old `reboxitory` repository (point its README here).

---

## The questions

What each needs, by workstream. "Now" means answerable with what is deployed.

| # | Question (short) | Needs | Now? |
|---|---|---|---|
| 1 | Amide N-H positioned for N-H…π; how many with unusual HN shifts | `contacts` + F | geometry yes, shifts no |
| 2 | Tyr/Phe in slow exchange; by 10 °C temperature bins | `aromatic_ring_flip_stats` | yes (check binning) |
| 3 | Surface-exposed aromatic rings | `residues.rsa_*` | yes |
| 4 | NMR structures with X-ray counterparts; backbone RMSD | A (clusters) + G | no |
| 5 | BMRB entries with many residues near random coil (IDPs/IDRs) | F | no |
| 6 | Free Cys; exposed; metal-bound; Cβ/Hβ shifts | B + C + D + F | no |
| 7 | Proteins with ≤5 Tyr; surface vs buried | `entities`, `residues` + A (clusters, to count proteins) | entries yes, proteins no |
| 8 | Val/Leu/Ile methyls exposed; methyls with no other side-chain proton within 5 Å | D | no |
| 9 | Residue clusters like DHFR's active site | RCSB structure motif search (J points there) | redirect |
| 10 | Thr/Ser/Tyr OH: H-bonds, OH-π, water, metals; vs CB/HB shifts | B + C + F | no |
| 11 | Arg/Lys salt bridges; buried and unpaired; shifts | C + F | no |
| 12 | Asn/Gln NH2: exposure, H-bonds; vs CH2/NH2 shifts and NH2 proton differences | C + D + F | no |
| 13 | Glu/Asp buried H-bonds and salt bridges; shifts | C + F | no |
| 14 | Atoms with ring-current shift > X ppm vs their shifts | E + F | aromatic protons only |
| 15 | Side-chain order parameters | G (ensemble S²), F (shift-based), BMRB's measured S² | partly |
| 16 | Buried side chains by rotamer; shifts and intra-residue NOEs per rotamer | D + F + H | no |
| 17 | Shifts with random-coil, neighbour and secondary-structure effects removed; the rest from ring currents, H-bonds, electrostatics | E + F | no |
| 18 | His protonation vs shifts; consistent across models; metal sites | B + C + I + F | no |
| R | Ring flips in slow exchange explained by ring currents? | `ring_protons` + E (calibrations) + F | geometry yes |

## Decisions

- 2026-12-09: The geometry service moves into the BMRB API repository as `geometry/` (history
  kept), as its own container in the API's compose file; webapi calls it on the compose network.
  The ingest reads BMRB's database directly with the API's configuration; the internal
  `/mappings/bmrb/pdb/sequences` endpoint and the service-key mechanism go.
- 2026-12-09: Shifts are copied into the geometry database (F) rather than joined across services,
  so that any NMR × structure question is one SQL query.
- 2026-12-09: Every MCP tool also gets a REST endpoint under `/beta`, documented on a separate page
  linked from the bottom of the main README.
- 2026-12-09: Question 9 is redirected to the RCSB's structure motif search.
- Earlier (Reboxitory): Reduce adds hydrogens; exact BMRB links by default, author links on
  request; no BLAST links; slow exchange is defined by the caller's parameters.

## Open questions

- Ring-current calibration to offer as the default (Case 1995? Giessner-Prettre & Pullman?), and
  whether to fit our own (with cross-validation). For the PI.
- Partial charges for the electric-field term: which force field.
- Rotamer naming: simple chi bins, or a library with a licence that allows it.
- NMR restraints: coverage of the archive's restraint files (H, first task).
