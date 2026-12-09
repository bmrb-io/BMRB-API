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

**Status:** paused at a checkpoint (2026-12-09, branch `geometry-g-ensembles`): design decided and
citations verified (below); no code written yet, both stubs still `ENABLED = False`.
**Serves:** 4 (NMR vs X-ray RMSD), 15 (order parameters, in part).

Resume note (2026-12-09). Done: read the framework, core and fixtures; baseline 48 pass, 2 skip;
verified the two literature sources below. Nothing half-written. Next steps, in order:

1. `stages/ensembles.py`: a numpy Kabsch helper batched over models (`np.linalg.svd` on
   (models, 3, 3), reflection fixed by the determinant's sign), shared with structure_pairs.
2. `ensemble_residues` (entries with `n_models > 1`; every protein chain fitted separately, so
   motion between chains of a complex is removed; document it). Columns planned: `n_models`,
   `s_phi`, `s_psi` (dihedral angle order parameters), `in_core`, `rmsf_ca` (fit on the core),
   `rmsf_ca_all` (fit on every CA present in all models: no choice involved), `rmsf_backbone`
   (N, CA, C), `rmsf_sidechain` and `n_sidechain_atoms` (side-chain heavy atoms in all models).
   Fit: superpose every model on model 1, then iterate (3 cycles) onto the mean structure.
   Core = residues with S(φ) + S(ψ) ≥ 1.8, a `PARAMETERS` entry with its citation; this is
   independent of any superposition, so it avoids the circular "fit, then drop outliers" rule,
   which fails when disordered tails are most of the chain. Fewer than 3 core residues: fit on
   all CA, `in_core` false everywhere (say so in the description). Termini have no φ or ψ, so
   are never core.
3. `bond_order` (same entries, core fit): vectors derived from heavy atoms in every model, so
   the rows are the same with Reduce or built hydrogens (Reduce places these H geometrically
   anyway): N-H on the C(i-1)-N-CA bisector (`geometry.place_bisector`, as `residue_donors`
   does when built); CA-HA along -(u(N-CA)+u(C-CA)+u(CB-CA)) (not Gly); CA-CB; methyl symmetry
   axes (Ala CA-CB, Val CB-CG1/CG2, Leu CG-CD1/CD2, Ile CB-CG2 and CG1-CD1, Thr CB-CG2, Met
   SD-CE); perhaps aromatic C-H (`structure.ring_hydrogens(residue, built=True)`). Columns:
   vector, atoms, `n_models`, `s2`. S² = (3/2) Σ_ij ⟨u_i u_j⟩² − 1/2, which is the same as the
   verified spherical-harmonic form (below) by the addition theorem; a test checks the two agree
   numerically.
4. `backbone`: per protein residue, N, CA and C coordinates (nullable), with a `model` column:
   every model of multi-model entries, model 1 otherwise (all-model NMR rows are ~3·10⁷; model 1
   of the whole PDB ~10⁸ rows; O left out to save ~1 GB). structure_pairs needs every NMR model
   to give a mean over models.
5. `stages/structure_pairs.py` (ReleaseStep): skip with an empty table when `entity_clusters` is
   missing or empty (record that in `context.info`). Identity level a parameter (95). NMR side:
   entries whose `entries.method` contains "NMR"; partners: entries without "NMR" (X-ray, EM,
   neutron, ...). Per NMR entity, partner entries ranked within each method by resolution (null
   last), then pdb_id: keep the best `MAX_PARTNERS` (10) per method, plus every partner sharing a
   BMRB entry (`bmrb_links` join on entry_id). Chains: up to 4 per entity on each side (lowest
   label_asym_id). Align `entities.sequence` with `bmrb.align` (cached); pairs need CA in both.
   Superpose on aligned CA; columns planned: methods, `resolution_b`, `identity_level`,
   `cluster_id`, `shared_bmrb_entries` (list), `partner_rank`, `n_partners_total` (before the cap,
   so "how many NMR structures have an X-ray counterpart" stays countable), `n_aligned`,
   `n_identical`, `n_models_a`, `n_core`; `rmsd_ca` (model 1), `rmsd_ca_mean` (over models),
   `rmsd_ca_core`, `rmsd_ca_core_mean`, and the same four for backbone N, CA, C (`rmsd_bb*`).
   Core = the NMR chain's `ensemble_residues.in_core` (null RMSDs for single-model NMR entries).
6. Tests (`tests/test_ensembles.py`, `tests/test_structure_pairs.py`): 1L2Y (38 models), 4HHB
   (single model: no ensemble rows, backbone rows), an NMR ubiquitin (1D3Z, trimmed to a few
   models, gzipped, under `tests/data/g-ensembles/`) against 1UBQ, with a hand-made
   `entity_clusters`; a Reduce test that skips without Reduce. Measure per-entry cost. Then
   `ENABLED = True`, full suite, update this section and the question table rows 4 and 15.

Sources verified this session:
- S² of an ensemble of unit vectors: Lange OF et al. (2008) Science 320:1471, Supporting Online
  Material: "S² = 4π/5 Σ_{M=-2..2} ⟨Y2M(θ,ϕ)⟩⟨Y*2M(θ,ϕ)⟩", NH vectors "after superimposing the
  backbone atoms of residues 1-70" (ubiquitin; a core fit, as planned here).
- Dihedral angle order parameter and the core threshold: Tejero R, Snyder D, Mao B, Aramini JM,
  Montelione GT (2013) PDBStat. J Biomol NMR 56:337-351 (PMC3932191), Eqn 1:
  S = (1/N) sqrt((Σ sin ϕ)² + (Σ cos ϕ)²), after Hyberts et al. (1992) Protein Sci 1:736-751;
  "PDBStat uses the default convention that if the sum of backbone DAOPs S(ϕ) + S(ψ) ≥ 1.8, then
  the entire residue is taken to be 'well defined'". Its Table 4 reports "Backbone (N, Cα, C)
  RMSD", the backbone definition planned here.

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
