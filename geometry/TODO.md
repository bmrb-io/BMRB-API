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
| D | Side-chain groups, chi angles, rotamers | `geometry-di-sidechains` | WIP: designed, paused |
| E | Shift terms per proton, calibrations | `geometry-e-shift-terms` | stubbed |
| F | BMRB shifts in the geometry database, reference shifts | `geometry-f-shifts` | stubbed |
| G | Ensembles, cross-entry comparisons | `geometry-g-ensembles` | stubbed |
| H | NMR restraints | `geometry-h-restraints` | stubbed |
| I | Deposited protonation states | `geometry-di-sidechains` | WIP: designed, paused |
| J | MCP and `/beta` REST endpoints, documentation | `geometry-j-beta-api` | stubbed |
| K | Integration, deployment, first full ingest | `geometry` | in progress |

---

## A. Whole-PDB scale, sequence clusters, sets

**Status:** done on `geometry-a-scale` except what needs the server (a full run, Reduce on the
largest entries) and query cost at full scale. `ingest --all`, `entity_clusters`, the
`cluster95`/`cluster30` sets, obsolete entries, the Reduce fallback and dying workers work and are
tested (built hydrogens; no Reduce or DSSP here).
**Serves:** every question about "the PDB"; 4 and 7 (counting proteins, not entries).

The PDB is ~230,000 entries (12× the current release), with much larger X-ray and EM
structures: ~10⁸ residues, ~10⁹ atoms. The server has 400 GB of memory and fast SSD storage.
On it, the current 19,829-entry run processed 934 entries in 205 s and built the release
(7 tables) in ~90 s (2026-12-09).

- [x] `Archive.all_entry_ids()` and `reboxitory ingest --all`: every `<id>.cif.gz` of the divided
      directory, sorted; other names are logged and left out. `--all` still makes the default
      PISCES set (the statistics default to it) and the BMRB set.
- [ ] Measure a full run on the server (time per entry by size, memory per worker, release build
      time per table). Estimate: here, `read_parquet` of N per-entry files grows linearly at ~0.1 ms
      per file (60,000 files of 250 rows: 6 s, warm cache); the server's 18,901 entries in 9-17 s per
      table is ~0.5-0.9 ms per file, so ~2-3.5 min per table at 230,000, perhaps 15-60 min for all
      tables. Acceptable weekly, so not restructured; if it isn't, write per-batch Parquet files.
- [~] Very large entries. What was checked (2026-12-09, from Reduce's source,
      github.com/rlabduke/reduce `libpdb/read_format.i`, `pdb++.h`, and gemmi 0.7.5's PDB writer):
      Reduce reads atom serials (`%5s`) and residue numbers (`%4s`) as hybrid-36 and chains as two
      characters (columns 21-22), which is what gemmi writes, so 99,999+ atoms and >62 chains are
      fine. gemmi's `shorten_chain_names` gives up beyond 3,906 chains (62 + 62²), and takes ~25 s
      at that many; the largest entry has 2,888 polymer chains (36ZA, 11.2 M atoms; RCSB search,
      2026-12-09). Coordinates beyond ±9999 Å lose decimals in PDB format; residue names longer
      than 3 characters are cut, so Reduce's hydrogens for them are not merged (no crash).
      Decision: `hydrogens.ReduceLimitError` (too many chains, or `REBOXITORY_REDUCE_TIMEOUT`
      exceeded) makes the ingest process the entry again without Reduce: status `ok`,
      `entries.hydrogens` = `built`, `entries.error` = "Hydrogens placed without Reduce: ...". Other
      Reduce failures stay errors. The fallback is cached like any `ok` entry.
  - [ ] On the server: time Reduce on the largest entries (47 have >1 M atoms, 1,165 >200 k);
        if many hit the 900 s timeout, skip Reduce above an atom count instead of waiting for it.
  - [ ] On the server: worker memory on 36ZA, 9AAV (8 M atoms), 9FQR; nothing bounds a worker's
        time outside Reduce (a hang in Python code holds the run at its end).
- [x] A worker process that dies (OOM killer) used to break the whole pool and abort the run:
      `ingest.run_jobs` now submits at most 2 × workers at a time, reruns the jobs of a broken pool
      one at a time, and records the one that kills its worker again as an error.
- [x] Obsolete entries: every run looks each entry up in the archive, so one that left it gets no
      rows (whatever the work cache holds); if it's still listed in a set its error says
      "Not found in the archive (obsolete: ...)" when the mirror has it in `obsolete/`. Its work
      cache directory stays on disk (harmless; a few hundred a year).
- [x] Sequence clusters (`stages/clusters.py`): the RCSB's files are now made with **DIAMOND**
      (not MMseqs2), at 100, 95, 90, 70, 50, **40** and 30 %, at
      `https://cdn.rcsb.org/resources/sequence/clusters/clusters-by-entity-<n>.txt` (that path works
      again, 2026-12-09; listed on rcsb.org/docs/programmatic-access/file-download-services). One
      cluster per line, largest first; members alphabetical (no representative marked, so no
      rank column), and they include computed models (AF_..., MA_...), which are dropped.
      `cluster_id` is the line number, so it changes weekly. Stored gzipped in
      `PISCES_DIR/rcsb-clusters/clusters-by-entity-<n>_<Last-Modified date>.txt.gz` (6.6 MB each),
      reused by date, newest local copy when offline, three kept per level. A level with no file at
      all is left out and recorded in release.json (`release_steps.clusters.errors`); the release
      doesn't fail. Rows limited to the release's protein entities, with `cluster_size` (PDB
      entities in the whole cluster). At full scale: 3.9 M rows, 7.4 s, 0.6 GB.
- [x] Non-redundant sets: `cluster95` (98,141 chains for the whole PDB) and `cluster30` (47,649):
      one chain per cluster among the release's chains, by method (X-ray, EM, NMR, other), then
      resolution, then modeled residues, then PDB ID and label_asym_id. Documented in
      `entity_clusters`, `chain_sets.set_name`, the README and release.json.
- [~] The `set_name` parameter documented in `api/stats.py`, `api/app.py` and `schema.py`; still to
      do in `server/wsgi/bmrbapi/mcp/tools/structures.py` (`SCOPE_PROPERTIES.set_name`), left for J
      to avoid a conflict there: add "cluster95"/"cluster30".
- [ ] Query cost at full scale: sort orders that make `pdb_id` lookups cheap, query timeouts
      that fail cleanly within uwsgi's 300 s `harakiri`, DuckDB memory/threads for the server.

Notes: `tests/conftest.py` serves the cluster files from `tests/data/a-scale/` for every test
(session-wide), so no test downloads them; tests that list a chain's sets now see `cluster30` and
`cluster95` too. Release steps should consume `fetchone()` results fully (`fetchall()`) before
`con.sql(...)`: DuckDB 2 refuses new work on a connection with an unfinished result.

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

**Status:** WIP, paused at a checkpoint (2026-12-09) on `geometry-di-sidechains`: research and
design done, **no code written yet**; `groups.py`/`sidechains.py` are still the stubs
(`ENABLED = False`). Fixture added: `tests/data/di-sidechains/1FB9.cif.gz` (see I).
**Serves:** 6 (SG exposure), 8 (methyls), 12 (NH2), 16 (rotamers).

- [ ] `groups`: each side-chain functional group (methyls, hydroxyls, thiol, amides, amine,
      guanidinium, carboxylates, imidazole, indole N-H) with its own solvent accessibility, and its
      surroundings: nearest proton of another residue, counts within cutoffs.
- [ ] `sidechains`: chi1-chi5, and a rotamer name from a published, citable scheme (chi bins named
      as the penultimate rotamer library does). Not MolProbity's contours unless their licence
      allows it.

**Resume here (D).** Next steps, in order:
1. `stages/groups.py`: write `attached_hydrogens(residue, heavy_names)` (each H to the nearest
   heavy atom of its own residue within ~1.35 Å; geometry, not names, so Reduce's naming doesn't
   matter; heavy names come from `Chain.atom_names`/`atom_residue`, not from "starts with H").
   `protonation.py` will import it. Then `run()` (design below); tests; `ENABLED = True`.
2. `stages/sidechains.py`: chi table + rotamer letters (design below); tests; `ENABLED = True`.
3. Then I (protonation). Then measure per-entry cost on the fixtures (baseline `process_entry`
   without stages: 1L2Y 0.14 s, 1UBQ 0.05 s, 4HHB 0.39 s, 1FB9 0.05 s), full suite, TODO update.

Design decided for `groups` (model 1 only; SASA exists only for model 1):
- Groups (standard residues; a group is reported only if all its heavy atoms are present):
  methyl Ala CB, Val CG1/CG2, Leu CD1/CD2, Ile CG2/CD1, Thr CG2, Met CE; hydroxyl Ser OG, Thr OG1,
  Tyr OH; thiol Cys SG; thioether Met SD (added: oxidation questions); amide NH2 Asn ND2, Gln NE2;
  amine Lys NZ; guanidinium Arg (NE, CZ, NH1, NH2; group_name CZ); carboxylate Asp (CG, OD1, OD2;
  name CG), Glu (CD, OE1, OE2; name CD); imidazole His ring (5 atoms; group_name CE1, the carbon
  between the two N); indole N-H Trp NE1. group_name = the central heavy atom.
- Columns: RESIDUE_KEY, group_name, group_kind, atoms (LS heavy atoms), hydrogens (LS, the
  group's H in the structure: Reduce's; null when built), sasa_chain/sasa_assembly (sum of
  `atom_sasa_*` over the heavy atoms; hydrogens are not in the SASA calculation, ProtOr united-atom
  radii, so a methyl's SASA is its carbon's), assembly_id, and surroundings in the assembly context
  (all protein chain copies of `data.context_of[subchain]`; ligands, water, nucleic acids left out):
  d_sc_h / n_sc_h_5 / nearest_sc_h (distance from any of the group's H to the nearest side-chain H
  of another residue, count of distinct such H within 5 Å, its id `asym:seq:atom:operator` as in
  ring_protons), the same for backbone H (d_bb_h, n_bb_h_5, nearest_bb_h), and heavy-atom
  versions d_sc_heavy / d_bb_heavy (always available; the fallback without Reduce).
  Backbone H = H on N, CA or OXT (so Gly HA2/HA3 and N-terminal H1-3 are backbone); backbone heavy
  = N, CA, C, O, OXT. "Another residue" includes i±1 and other chains/copies.
- Without Reduce (built) the structure has no hydrogens at all (N-H/aromatic C-H are built only
  inside the core's functions), so every H column is null; do not mix built and partial H sets.
- PARAMETERS: search radius 10 Å (null distance = nothing within 10 Å), count cutoff 5 Å.
- Vectorize: `cKDTree(group_points).sparse_distance_matrix(neighbour_tree, r,
  output_type='ndarray')`, mask same-residue pairs, `np.minimum.at` for nearest, `np.unique` on
  (group, neighbour) for distinct counts. Filter assembly copies to those within reach of the
  home chains first (as `structure.assembly_atom_sasa` does).

Design decided for `sidechains`:
- **Every model** (cheap: dihedrals only): column `model` (1-based, file order, as ring_protons).
- Chi from the **deposited heavy-atom coordinates**, not Reduce's: Reduce moves the atoms of the
  Asn/Gln/His it flips (`hydrogens.merge_reduce_output`), and its flips are only known for model 1.
  When `data.built`, `data.structure` is the deposited structure; otherwise rebuild it from
  `data.file.block` exactly as `structure.read_entry_file` does (make_structure_from_block,
  setup_entities, remove_alternative_conformations, remove_hydrogens, remove_ligands_and_waters,
  remove_empty_chains). Measured: 0.4-4 ms per entry (~1-3 % of process_entry). Iterate gemmi
  residues of protein subchains directly (no need for collect_chains). Add `reduce_flipped`
  (model 1, Asn/Gln/His, from `data.flips`) so users can see Reduce's view (flip = terminal chi
  +180°).
- Atom definitions, checked this session: IUPAC-IUB 1970 tentative rules ("Abbreviations and
  Symbols for the Description of the Conformation of Polypeptide Chains", Biochemistry 9:3471;
  web version https://iupac.qmul.ac.uk/misc/ppep1.html and ppep4.html): chi_n is about bond n from
  CA outwards, measured to the branch of highest priority by the sequence rule (atomic number;
  Rule 2.2.1/2.3.1); identical sp3 branches (Val CG1/CG2, Leu CD1/CD2) are numbered clockwise
  (Rule 2.2.2), so use the file's CG1/CD1; **identical planar branches (Rule 2.3.2): branch 1 is
  the one with the smaller |torsion|**, so Phe/Tyr chi2 (CD1/CD2), Asp chi2 (OD1/OD2), Glu chi3
  (OE1/OE2) and Arg chi5 (NH1/NH2) are folded into [-90°, 90°] whatever the file's naming. Cross
  checked with Biopython's `Bio/PDB/ic_data.py` (in the venv): chi1 N-CA-CB-X with X = CG (CG1 for
  Val/Ile, OG Ser, OG1 Thr, SG Cys); chi2 CA-CB-CG-Y with Y = CD1 (Leu, Phe, Tyr, Trp), CD1 via CG1
  (Ile), OD1 (Asp, Asn), ND1 (His), SD (Met), CD (Lys, Arg, Glu, Gln, Pro); chi3 CB-CG-SD-CE (Met),
  CB-CG-CD-OE1 (Glu, Gln), CB-CG-CD-CE (Lys), CB-CG-CD-NE (Arg); chi4 CG-CD-CE-NZ (Lys),
  CG-CD-NE-CZ (Arg); chi5 CD-NE-CZ-NH1 (Arg). Pro chi1/chi2 only. MSE like MET with SE.
- Rotamer label: one letter per chi between two sp3 atoms, Lovell et al.'s letters: p (near
  +60°), t (180°), m (-60°). Verified in Hintze et al. 2016 Proteins 84:1177 (PMC4983197: "p
  (plus, centered near +60°), t (trans, centered near 180°), and m (minus, centered near −60°), as
  named in [Lovell et al. 2000]"; "Values for χs between sp3 hybridized atoms are named m, p, or
  t"). Bin boundaries are **ours**: midpoints between the peaks (p [0, 120), t [120, 180] ∪
  [-180, -120), m [-120, 0)); the peaks at ~60/180/300° are confirmed in Shapovalov & Dunbrack
  2011 Structure 19:844 (PMC3118414, read via NCBI efetch). Lettered chis: chi1 of all except
  Gly/Ala/Pro; chi2 of Ile, Leu, Met, Lys, Arg, Gln, Glu; chi3 of Met, Lys, Arg; chi4 of Lys.
  Not lettered (sp3-sp2, left numeric): terminal chi of Asn, Asp, Gln, Glu, His, Phe, Tyr, Trp,
  and Arg chi4 (CD-NE, NE planar; Lovell names it with a number, e.g. "ppp-140"; Dunbrack 2011
  treats it as rotameric). Pro: rotamer null. Document: not MolProbity's rotalyze (no outliers,
  no named sp2 terminal values; those need its contour data, licence unclear). Lovell 2000 itself
  is paywalled and was not read.

Open questions for the user (D): a full named-rotamer library (Lovell/Top8000 names need
MolProbity's contours); per-model SASA/surroundings for NMR ensembles (would need freesasa per
model).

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

**Status:** stubbed: `stages/restraints.py`.
**Serves:** 16 (intra-residue NOEs by rotamer), and NOE-based questions generally.

- [ ] Find where the wwPDB archive keeps NMR restraint data (NMR-STAR combined files) and how
      many entries have it in a usable form; record that here before building on it.
- [ ] `distance_restraints`: atom pairs mapped to the structure's residues, bounds, and the
      distance in each model (violations then become a query).
- [ ] The restraint file joins the entry's work cache key.

## I. Deposited protonation states

**Status:** WIP, paused at a checkpoint (2026-12-09) on `geometry-di-sidechains`: design done,
no code yet; `stages/protonation.py` is still the stub (`ENABLED = False`). Resume after D's
`groups` (it imports `groups.attached_hydrogens`).
**Serves:** 18 (His tautomers, consistency across models, metal sites).

- [ ] `protonation`: each titratable group, each model: the depositors' protonation (from their
      hydrogens) and Reduce's.

**What the deposited files actually use** (surveyed 2026-12-09: 400 small NMR entries, ≤45
residues, ≤20 models, one protein entity, no ligands; 394 have hydrogens): only remediated
(IUPAC/PDB v3) names. His HD1/HE2 (plus HD2/HE1 on carbon), Asp HD2 (never HD1), Glu HE2 (never
HE1), Lys HZ1-3 (HZ3 sometimes missing: a neutral NH2 Lys in some models), Cys HG, Tyr HH, Arg
HE/HH11/HH12/HH21/HH22, N terminus H1/H2/H3 (some files: H + H2), C terminus HXT on OXT (rare;
1L2Y's Ser20 has OXT but no HXT, i.e. COO-). No old names (1HD2, HN) seen. His tautomer patterns
per residue across models: mostly constant (HID, HIP or HIE in all models); **1FB9 His17 is HID in 9
models and HIP in 1**, so 1FB9 (salmon calcitonin, 10 models, 107 KB) is the new fixture in
`tests/data/di-sidechains/` (also: N terminus on a modified residue CSU1 with H1-3, NH2 C-terminal
cap so no C_TERM, Glu15 without HE2, Lys, Tyr, Arg). Survey script and files (scratch, may be gone):
`/tmp/claude-1000/s/618322661849/scratchpad/di/`.

**Resume here (I).** Design decided:
- One row per group per model (model 1-based, file order, matching `deposited_hydrogens` and
  ring_protons). Residue identity from `data.model_chains(model)` (cached for every model by the
  core). Skip a row only when there is nothing to report: the residue has no deposited hydrogens in
  that model and there are no Reduce hydrogens (built). So built X-ray entries give no rows.
- Groups: HIS_RING (ND1: HD1, NE2: HE2), ASP_CARBOXYL (HD1/HD2), GLU_CARBOXYL (HE1/HE2),
  LYS_AMINE (HZ1-3), CYS_THIOL (HG), TYR_HYDROXYL (HH), ARG_GUANIDINIUM (HE, HH11, HH12, HH21,
  HH22; added), N_TERM (any amino acid at label_seq_id 1 with N; H, H1, H2, H3), C_TERM (last
  residue of the entity sequence with OXT; HXT). Standard residues only for the side-chain groups.
- Deposited: by name (only names are kept). Reduce: by geometry (H within ~1.35 Å of the group's
  heavy atom, `groups.attached_hydrogens`), names reported as Reduce gave them (not verified: no
  Reduce here).
- Columns: key + model + group_name, deposited_hydrogens (LS; null = no hydrogens on this residue
  in the file for this model; [] = hydrogens but none on the group), deposited_state,
  reduce_hydrogens (LS; null when built), reduce_state, and perhaps n_* counts.
- States: His HID / HIE / HIP / none. Others "protonated" (the extra proton: COOH, NH3+, SH, OH,
  Arg 5 H, N-terminal NH3+ (NH2+ for Pro), C-terminal COOH) / "unprotonated" (COO-, NH2, no HG:
  thiolate *or disulfide/metal-bound*, say so) / "other" for counts that fit neither (e.g. Lys with
  1 HZ). Neutral wording "unprotonated" on purpose (a disulfide Cys is not deprotonated).
- Tests: 1FB9 His17 HID×9 + HIP×1; 1L2Y Lys8 protonated in all 38 models, Asp9 unprotonated, N_TERM
  protonated, C_TERM Ser20 unprotonated; built X-ray (1UBQ) gives no rows; Reduce-only test skipped
  without Reduce (as `test_reduce`).

## J. MCP and `/beta` REST endpoints, documentation

**Status:** done on `geometry-j-beta-api` (2026-12-10): every MCP tool at `/beta/<name>` with a
listing at `GET /beta`, documented in `documentation/beta.md` (linked from a note at the bottom of
the README); the RCSB 3D Motif Search pointer; `views/reboxitory.py` removed; the cluster95 /
cluster30 sets and `release_info` described in the structure tools. Open: keeping the tool
descriptions current as other workstreams add tables (below).

- [x] Every MCP tool also as a REST endpoint under `/beta/` for people and agents without an MCP
      client: generated from the MCP tool registry (same name, same JSON input schema and
      validation, same result with provenance), so the two can't drift apart.
      (`server/wsgi/bmrbapi/views/beta.py`, `schemas/beta.py`; tests `mcp/tests/test_beta.py`.)
- [x] Documentation for the `/beta` endpoints on a new page, linked only from a small note at the
      bottom of the main README (so they don't appear on the GitHub front page).
      (`documentation/beta.md`: discovery, POST/GET rules, curl examples, provenance, the sets,
      error statuses, limits. Its tool table is a snapshot; the listing endpoint is authoritative.)
- [~] Tool descriptions and server instructions: describe the new tables as they land (the
      `query_structure_geometry` description lists them), the sets (all, bmrb, pisces, clusters),
      and which choices belong to the user. Done so far: `set_name` (SCOPE_PROPERTIES) and the
      `chain_sets` line of `query_structure_geometry` name pisces, cluster95, cluster30, bmrb and
      null (all chains), as workstream A described them, and `release_info` is described. Check the
      wording against A's `stages/clusters.py` at merge (and whether `chain_sets` holds a "bmrb"
      set). When tables from B-I land, add them to that description and to `documentation/beta.md`.
- [x] Question 9 (residues arranged like an active site): point agents to the RCSB's structure
      motif search in the server instructions; nothing to build here. (Checked on rcsb.org
      2026-12-09: the feature is "3D Motif Search", Advanced Search; docs at
      https://www.rcsb.org/docs/search-and-browse/advanced-search/3d-motif-search; Search API
      service `strucmotif`. The old `.../structure-motif-search` docs URL is a 404.)
- [x] Retire `bmrbapi/views/reboxitory.py` (never registered) if `/beta` replaces it. Removed with
      `schemas/reboxitory.py` and its tests: /beta covers entry, nh_pi, exposure, sql and tables;
      the full release details of `/v1/status` are in the `release_info` table, reachable with
      query_structure_geometry SQL.
- [x] Mention `release_info` (key/value: tool versions, parameters, counts, sets) in the
      `query_structure_geometry` description, so agents can find what a release holds.
- [ ] Pre-existing test noise, not from J: `test_structure_tools.TestStatistics.
      test_bmrb_set_follows_exact_links_by_default` reuses one mocked response dict for two calls
      (the tool pops keys from it), so the second call logs a CRITICAL KeyError; the test still
      passes. Fix by answering each request with a fresh copy (as `TestBetaEndpoints.answer` does).

**Design decisions (why):**

- One core, `mcp.server.run_tool(name, arguments)`: validates, applies defaults, takes a
  `call_slot`, runs the tool (retrying a replica recovery conflict once), and raises `UnknownTool`
  or `ToolError(message, status)`. MCP's `call_tool` wraps it (messages unchanged, so MCP clients
  see no difference); `/beta` maps the same errors to HTTP. A single route `/beta/<name>`
  dispatching over `TOOLS` (not one rule per tool), so tools registered later, and the structure
  tools only when configured, appear without extra code.
- Errors: `{"error": message}` (the API's usual shape) with MCP's exact message. 400 invalid
  arguments / malformed body / caller-fixable `RequestException` (or its own `status_code`, e.g. a
  4xx passed through from the geometry service); 404 unknown tool; 503 + `Retry-After: 5` when the
  shared cap is full or the geometry service is down (`structures._call` now raises
  `RequestException(..., status_code=503)`; MCP ignores the status); 504 statement timeout (the
  message says to narrow the query; retrying won't help); 500 unexpected (logged critical, e-mailed,
  details hidden).
- GET encoding (schema-driven, `views/beta.query_arguments`): an argument whose schema allows a
  string stays text (except `null` where null is allowed); other types are parsed as JSON; a value
  that isn't JSON stays text so validation reports it with MCP's message. Arrays: repeat the
  parameter (one item each) or give the whole array once as JSON (`[...]`); for arrays of arrays
  (aggregate_shifts `pairs`) each occurrence is one inner array, `[[...` is the whole array.
  A non-array parameter given twice is a 400. POST takes only the JSON body (any content type,
  empty body = no arguments); POST with query parameters is a 400.
- `GET /beta` and `/beta/` both serve the listing (`strict_slashes=False`: a redirect would lose
  the `/v2/` prefix behind the proxy). The listing includes the MCP server instructions.
- Same limits as MCP because it is the same code path; nothing in the app caches or excludes
  `/mcp` from logging, only robots.txt, so `/beta` was added to robots.txt likewise. The API's
  rate limit is enforced in front of the app (README), and applies to `/beta` too.

**Tests** (from `server/wsgi`; needs `bmrbapi/configuration.json`, git-ignored: copy it from the
main checkout): `python -m unittest discover -s bmrbapi/mcp/tests -t .`. Without Postgres: 111 run,
OK, 46 skipped. With Postgres: 111 run, 1 error that is not J's
(`test_molecule_entry_tools...test_bmrb_pdb_sequences`, the internal sequences endpoint workstream F
is removing). Use a UTF8 cluster: pg-tmp's default cluster is SQL_ASCII, under which two
`TestReadOnlyCursor` tests fail (SHOW returns bytes); `initdb -E UTF8 --locale=C.UTF-8` on a
private socket and port also avoids colliding with other agents' pg-tmp on /tmp:5432.

## K. Integration, deployment, first full ingest

**Status:** in progress on `geometry` (from `v2`).

- [x] Reboxitory brought in under `geometry/` with its history (git subtree).
- [x] Compose: `geometry` and `geometry-ingest` services in `server/docker-compose.yml`;
      `GEOMETRY_URL` for webapi; `server/.env.example`.
- [x] Stage framework (`reboxitory/stages/`), `EntryData`, stubs, `tests/test_stages.py`.
- [x] Reduce sees the entry's ligands, metal ions and waters (`hydrogens._add_context`), so metal-
      and heme-bound His/Cys aren't protonated on the bound atom; only polymer hydrogens are kept.
      Not yet run with Reduce itself: check on the server (a zinc finger, 4HHB's proximal His) and
      bump `PIPELINE_VERSION` at the merge.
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
- 2026-12-09 (user): Reduce gets the metals, waters (and, by extension, ligands: heme irons) as
  context. NMR restraint distances are stored for every model. The server's wwPDB mirror should
  include `divided/nmr_data` and `divided/nmr_restraints_v2`. Group exposure/surroundings (D) for
  model 1 only, for now. The ff14SB charges (OpenMM's MIT-licensed XML, from AmberTools) may be kept
  in this GPL-3 repository with attribution.
- Earlier (Reboxitory): Reduce adds hydrogens; exact BMRB links by default, author links on
  request; no BLAST links; slow exchange is defined by the caller's parameters.

## Open questions

- Ring-current calibration: **Case 1995 is now checked against the paper** (J. Biomol. NMR
  6:341-346, doi:10.1007/BF00197633; the user's copy, not committed). Table 3 (p. 344), Haigh-Mallion
  column, intensity ± jackknife SD: Phe 1.46 ± 0.04, Tyr 1.24 ± 0.02, His 1.35 ± 0.08, Trp-5 1.32 ±
  0.08, Trp-6 1.24 ± 0.06; B = 5.455 × 10^-6 Å (p. 343, "the benzene results can be reproduced by
  setting B = 5.455 x 10^-6 Å"). σ_rc = i·B·G (Eq. 1) is a shielding, positive over the ring face
  as this database's g is, so δ_rc = −5.455 · Σ i·g ppm. The same table has Johnson-Bovey
  intensities and Giessner-Prettre & Pullman's "previous" values (Phe 1.00, Tyr 0.94, His 0.53,
  Trp-5 0.56, Trp-6 1.04), which differ from SHIFTX's. Plan: store SHIFTX (code-checked), Case 1995
  (paper-checked) and Christensen 2010's DFT set (secondary), default Case 1995 unless the user
  says otherwise; the analysis can report under each.
- Electric field: Case 1995 Eq. 6, σ_el = A·E(C-H) (field projected on the C-H bond, Coulomb's law,
  Amber/Cornell 1995 charges): A = −2.69 ± 0.19 × 10^-12 esu for protein rings (Haigh-Mallion fit;
  −3.43 ± 0.29 with Johnson-Bovey), Table 3; it quotes Buckingham 1960 (−2 × 10^-12) and
  Augspurger & Dykstra 1991 (−2.6 × 10^-12 for methane) and says higher-order (E²) terms are very
  small for these protons. C-H only (methane probe): an N-H value still needs another source.
- Rotamer naming: plain p/t/m chi bins (D's plan), or a named library (licence unclear). Awaiting
  the user.
