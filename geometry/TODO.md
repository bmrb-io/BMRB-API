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

**Status:** paused at a checkpoint (2026-12-09, branch `geometry-bc-interactions`): design settled,
sources checked, fixtures added; **no code written yet**, `ENABLED = False`. Resume from
"Resume here" under C (B and C are one piece of work).
**Serves:** 6 (disulfides, metals), 10 (water, metals), 18 (metal sites).

- [ ] `covalent_links` (`stages/covalent_links.py`): every `_struct_conn` record (disulfides, metal
      coordination, covalent ligands, glycosylation, crosslinks), both partners resolved, with the
      model-1 distance.
- [ ] Assembly copies of non-polymer atoms (the generators list non-polymer subchains too; the
      core's `Context.copies` has only polymer chains). Planned in `stages/_hetero.py`.
- [ ] `metal_coordination` (decided instead of a general non-polymer residue table): one row per
      metal atom and each atom near it, any residue (protein, other polymer, ligand incl. its own
      residue, water), so coordination number = `GROUP BY metal WHERE distance <= x`. Ligand codes
      are visible through `interactions.b_comp_id` and `covalent_links`, so no separate ligand table.

Decisions for `covalent_links`:
- Keep **every** record (not only those touching protein): cheap, keeps options open. Partner
  `kind`: protein, polymer (other polymer: nucleic acid), branched (glycans), ligand, metal
  (single-atom non-polymer residue whose element is a metal, `gemmi.Element.is_metal`), water.
  Add per-partner `element` and `alt_id`; record-level `role` (`pdbx_role`), `value_order`.
- Resolve polymer partners by `label_asym_id` + `label_seq_id` in `data.polymer`; non-polymer by
  `label_asym_id` + auth_seq_id + ins code in `data.file.hetero` model 1 (label_seq_id is "." for
  them; waters share a label_asym_id).
- Two distances: `file_distance` (`pdbx_dist_value`) and `distance` (model 1 as processed).
  They differ where **Reduce flipped a His/Asn/Gln that the file links** (Reduce runs on the
  polymer only, without metals or ligands; `merge_reduce_output` moves the flipped heavy atoms in
  `data.structure`). `data.file.hetero` is cloned before Reduce, so hetero coordinates are original.
- `distance` is null when a partner's symmetry isn't 1_555: the files (checked 4HHB, 8PAY, 1IRO,
  5PTI) carry no `_space_group_symop` list, and gemmi's operator order is not verified to match the
  PDB's n in `n_klm`. Also null when an atom isn't in model 1 (e.g. an alt-B atom: only the first
  altloc is kept).

Known: the 31 Asn/Gln/His residues without a Reduce flip decision (2026-12-09) are covalently
linked (lasso and lactam peptides: 2MAI, 6OBW, 6OC2/4, 6OLD, 6V1N; covalent ligands: 2ID4, 8PAY;
the His-Tyr crosslink of cytochrome c oxidase: 2Y69, 7COH, 1EHK, 3S8G), have incomplete rings
(1L6U, 1L6V, 8A6M), or overlap another atom (2PE9, 1NYJ, 2BFD, 2VQP, 3KIN, 2WOL). The file's
struct_conn records only some of these; interactions (C) should find the rest by geometry.
Checked: 6OBW (Lys6-Asp10 lactam) has **no** struct_conn at all; 2MAI records Gly1 CA - Asn8 ND2
(1.55 Å) and the Asn15-ILM16 link; 8PAY records His179 NE2 - LV8 CE (a covalently bound peptide,
chain B, with non-standard ALC/LV8 residues) plus that peptide's own polymer links.

## C. Interactions

**Status:** paused at a checkpoint (see B). Nothing implemented yet; `ENABLED = False`.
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

### Resume here (checkpoint 2026-12-09)

Done: read the framework, `structure.py`, the stubs; checked sources (below); chose fixtures and
added them to `tests/data/bc-interactions/` (5PTI: BPTI 1.0 Å, 3 recorded disulfides, waters, the
Arg1/Ala58 termini; 1IRO: rubredoxin 1.1 Å, Fe(Cys)4 recorded as metalc, waters; 6OBW: NMR
lactam K6-D10 **not recorded**; 8PAY: His NE2 covalently bound to a peptide, recorded). 4HHB
(already in tests/data) has metalc His-FE(HEM), and 1UBQ has salt bridges and waters. Baseline:
48 passed, 2 skipped.

Next steps, in order:
1. `stages/_hetero.py`: `HetResidue` (subchain, auth_chain, auth_seq, ins_code, name, kind,
   atom names/elements/coords; `key(prefix)` like `structure.Residue.key`, label_seq None) read
   from `data.file.hetero[0]` (`residue.entity_type`: NonPolymer/Branched/Water); subchain→kind
   map from `data.structure.entities`; `hetero_copies(data, context)`: for a real assembly, look
   it up by name in `data.structure.assemblies` and make `structure.Copy`s for every generator
   subchain that is non-polymer, per operator; for the `'asym'` context, identity copies of all;
   `struct_conn_rows(block)` parser (`block.find_mmcif_category('_struct_conn.')`).
2. `covalent_links.run` (decisions under B). Test on 4HHB, 1IRO, 5PTI, 8PAY.
3. `interactions.run`. Plan:
   - Per polymer chain and per hetero subchain, an atom "block" in the asymmetric unit frame:
     heavy atoms from `Chain.coords/atom_names/atom_residue` (elements: re-walk gemmi model 0 in
     `collect_chains`' order), flags donor/acceptor/fixed_h/rotor, side ambiguity, attached H
     (Reduce: H atoms of the residue within 1.3 Å; built: `residue_donors(built=True)` N-H and
     `ring_hydrogens` C-H), antecedent = midpoint of bonded heavy neighbours in the residue (for
     donor/acceptor angles), and KD-trees per subset (heavy non-metal, polar, metals, rings, X-H).
   - For each home copy h and every copy o of the context (polymer + hetero), move h's points
     into o's frame (R = R_o^T R_h, t = R_o^T (t_h - t_o)) and query o's trees; skip pairs whose
     bounding spheres are too far apart. No assembly-wide tree (capsids).
   - Side a = an atom of a protein chain in its home copy; b = anything in the assembly. A
     protein-protein interaction therefore appears from both sides; column `mirror` marks the
     second (a is not the donor/cation/X-H; for undirected kinds, a's key > b's) so
     `WHERE NOT mirror` counts each once. Water-mediated bonds: self-join on b's water key
     (b_label_asym_id, b_auth_seq_id, b_ins_code, b_operator).
   - Columns per side: residue key, atom, element, kind, operator, role (donor/acceptor/cation/
     anion/ring/metal/bonded), h_atom, ambiguity. Plus kind, assembly_id, distance, h_distance,
     angle, donor_angle, acceptor_angle, group_distance (salt bridge charge centres), height/
     offset/theta (π kinds, of the heavy atom X or cation), interchain (null for non-polymer b),
     seq_sep, mirror, recorded (covalent/disulfide/metal: struct_conn has this pair).
   - Kinds and stored (generous) criteria, as PARAMETERS:
     hbond: D…A ≤ 4.1 Å; donors with fixed H (backbone N, Trp NE1, Arg, Asn ND2, Gln NE2, His)
     also H…A ≤ 3.0 Å and D-H…A ≥ 90°; rotors (Ser/Thr/Tyr O, Cys SG, Lys NZ, N-terminal N),
     waters, ligands, non-standard residues: heavy atoms only, with the best H's measures if any.
     One row per directed (donor heavy atom, acceptor) pair, with the H nearest the acceptor
     (so Asn/Gln HD21/HD22 is identified). Exclude same residue, N(i)/O(i-1), covalent pairs.
     His: with a settled Reduce decision (K/F), protonated N donor only, other N acceptor only;
     otherwise both. Cys SG in a disulfide: acceptor only. Water and ligand N/O: both roles.
     salt_bridge (protein groups only: Lys NZ; Arg NE/NH1/NH2; His ND1/NE2; N-terminal N of
     label_seq_id 1; Asp, Glu, C-terminal O/OXT): min N…O ≤ 6.0 Å or centres ≤ 6.0 Å. His flagged
     his_tautomer, or his_neutral when Reduce made it neutral.
     metal: protein non-carbon heavy atom ≤ 3.5 Å from a metal atom (gemmi is_metal; includes FE
     of HEM); h_atom = an H on the coordinating atom, if the structure has one (Reduce doesn't
     see metals). metal_coordination partners: non-carbon ≤ 3.5 Å, carbon ≤ 2.4 Å (CO/CN).
     covalent/disulfide: heavy non-metal pair ≤ r_cov(a) + r_cov(b) + 0.4 Å (gemmi covalent
     radii), not same residue, not the C(i)-N(i+1) peptide bond; disulfide when both are Cys SG.
     xh_pi: X…centroid ≤ 5.0 Å for N/O/S (fixed N-H also X-H…M ≥ 90°); C-H: C…M ≤ 4.5 Å and
     C-H…M ≥ 120° (own choice, no literature check). Rings: protein aromatic rings only
     (`residue_rings`); ligand rings need ring perception, left out. The ring side's atom is the
     ring name (rings.ring_name).
     cation_pi: Lys NZ or Arg CZ to ring centroid ≤ 7.0 Å.
   - Without Reduce (built): no O-H/S-H/NH3+/C(aliphatic)-H; rows for those groups are
     heavy-atom rows with h_atom null, so the same rows exist with and without Reduce for rotors.
4. `metal_coordination` (in interactions.py): each metal subchain at home in the first context
   whose assembly lists it (identity operator if present), else an identity "asym" context.
5. Tests `tests/test_covalent_links.py`, `tests/test_interactions.py` (known cases: 1UBQ salt
   bridge Lys27-Asp52, 5PTI disulfides and Arg1-Ala58 termini, 1IRO Fe-Cys4, 4HHB His-FE recorded,
   6OBW lactam found but not recorded, 8PAY covalent His recorded, a water bridge); Reduce-only
   tests skip without Reduce. Measure per-entry cost; set ENABLED = True.

Sources checked this session (cite these, not memory):
- Baker & Hubbard (1984) Prog Biophys Mol Biol 44:97: H…A < 2.5 Å and D-H…A > 120°, as MDTraj's
  `baker_hubbard` (mdtraj/geometry/hbond.py) states and implements.
- PLIP `plip/basic/config.py` (Schake et al. 2025 NAR; its comments cite the sources):
  HBOND_DIST_MAX 4.1 Å = Hubbard & Haider (2001) + 0.6 Å (D…A); PICATION_DIST_MAX 6.0 Å
  (Gallivan & Dougherty 1999, charged atom to ring centre); SALTBRIDGE_DIST_MAX 5.5 Å = Barlow &
  Thornton (1983) + 1.5 Å, between charge centres; METAL_DIST_MAX 3.0 Å (Harding 2001);
  WATER_BRIDGE 2.5-4.1 Å (Jiang et al. 2005, widened by -0.1/+0.5).
- gemmi `include/gemmi/elem.hpp`: covalent radii "from Cordero et al (2008) Covalent radii
  revisited, Dalton Trans. 2832" (C is 0.73, the sp2 value).

Open questions to report: should Reduce see metals and ligands (it may protonate a metal-bound
His N or Cys SG, or flip a metal-bound His)? This is a core (hydrogens.py) choice for the user.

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
