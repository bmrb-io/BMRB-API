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
| A | Whole-PDB scale, sequence clusters, sets | `geometry-a-scale` | done, merged (needs a full run on the server) |
| B | Non-polymer atoms and recorded links | `geometry-bc-interactions` | done, merged (untested with Reduce) |
| C | Interactions | `geometry-bc-interactions` | done, merged (untested with Reduce) |
| D | Side-chain groups, chi angles, rotamers | `geometry-di-sidechains` | done, merged (untested with Reduce) |
| E | Shift terms per proton, calibrations | `geometry-e-shift-terms` | done, merged (untested with Reduce) |
| F | BMRB shifts in the geometry database, reference shifts | `geometry-f-shifts` | done, merged (not yet run against production Postgres) |
| G | Ensembles, cross-entry comparisons | `geometry-g-ensembles` | done, merged (full scale untested) |
| H | NMR restraints | `geometry-h-restraints` | done, merged (untested on the server mirror); torsion angles and RDCs added on `geometry` |
| I | Deposited protonation states | `geometry-di-sidechains` | done, merged (untested with Reduce) |
| J | MCP and `/beta` REST endpoints, documentation | `geometry-j-beta-api` | done, merged |
| L | Nucleic acids, protein-RNA complexes | `v2` | done (2026-12-23), in release 20261223T193218Z; run `convert-mr` and the ingest once more, for 83 files whose result may depend on the hash seed |
| K | Integration, deployment, first full ingest | `geometry` | all merged, PIPELINE_VERSION 5 (hydrogens on bonded N, 2026-12-21: every entry is reprocessed at the next ingest); first `--all` run superseded by later changes (restraints 185c55e, proton_terms' E^2 column and Markley pseudo-atoms after it); next: redeploy and run it again (every entry reprocessed) |

### Resume here (2026-12-10)

(2026-12-11: a review of docs, science caveats and bugs is recorded under "Review of
2026-12-11", just before J, with its open items.)

Work since the merge is on branch `geometry`, committed; tests: 155 passed, 6 skipped (Reduce,
DSSP), run with `eval "$(pg-tmp)"` for the Postgres fixtures. Done after the user's answers to the
open science questions (Decisions, 2026-12-10): structure_pairs partners and NMR-NMR pairs (G);
pH as the H2O equivalent, pD and pH* converted (F); RCI per residue (G, release step `rci`, the
port mounted from /projects/BMRB/software/rci/python3/rci3); Buckingham and Musher field sets
with E^2 terms (E); Markley 1998 pseudo-atoms (H). Every paper asked for is in hand and read
(Open questions). Still to do from those answers, roughly in order of size:

- [ ] (K) Redeploy and run the full ingest (K's checklist).
- [x] (G) Both S² columns in bond_order: with self-pairs (Lange; default) and without,
      S²' = (N·S² − 1)/(N − 1): `s2_distinct` (2026-12-21).
- [x] (F) Random-coil set Schwarzinger 2000/2001 beside Kjaergaard & Poulsen (2026-12-21): every
      constant checked against the papers; `shift_random_coil` has a row per source (`is_default`).
- [x] (F) POTENCI (nielsen2018.pdf) as a third source (2026-12-21). Licence checked: MIT since the
      repository's first commit (github.com/protein-nmr/POTENCI, LICENSE "Copyright (c) 2019
      protein-nmr"; the README asks for a citation of Nielsen & Mulder 2018); numpy/scipy only.
- [x] (F) Flag doubtful shift referencing (flag, don't exclude): `bmrb_shift_referencing`.
- [x] (F) Load BMRB's measured order parameters (Order_param loops): `bmrb_order_parameters`.
- [x] (F) The API's MCP tools report pH as the H2O equivalent too, by the same rule
      (semantics.shift_list_ph_sql; user, 2026-12-21), with ph_deposited and ph_scale beside it;
      test_ph.py checks the constants against PH_CONVERSIONS here.
- [x] (C) C-H…π by Brandl et al. 2001 (Decisions, (C)), 2026-12-21: `ch_pi` for the amide,
      carboxylate and guanidinium planes (conjugated atoms: this project's choice, the paper
      names none), `h_offset` for every X-H...pi row. Occupancy/B: neither filter nor column yet
      (no per-atom occupancy or B is kept; with the altloc/occupancy columns of SCIENCE §4).
- [-] (B+C) Every assembly that lists the chain, tagged with assembly_id: not done, by the user's
      decision of 2026-12-21 (keep the first assembly, documented).
- [ ] (E) Formal charges for metals, ligands and modified residues from the CCD; water only with
      its hydrogens.
- [x] (E) Ligand and nucleic-acid rings (MOLMOL's model = Case 1995; nucleic-acid intensities
      checked, Open questions), size-based intensities for rings with none, and the own residue's
      ring and field contributions stored apart (MOLMOL's total = default + own). The heme
      macrocycle since 2026-12-21 (below).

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

**Status:** done on `geometry-bc-interactions` (2026-12-10): `covalent_links` and (with C)
`metal_coordination` enabled and tested; the non-polymer atoms are placed in every assembly copy
(`stages/_hetero.py`). Untested with Reduce (not in the sandbox).
**Serves:** 6 (disulfides, metals), 10 (water, metals), 18 (metal sites).

- [x] `covalent_links` (`stages/covalent_links.py`): every `_struct_conn` record, both partners
      resolved, with the model-1 distance and the file's.
- [x] Assembly copies of non-polymer atoms: `_hetero.hetero_copies` makes `structure.Copy`s of the
      non-polymer subchains from the assembly's own generators (identity copies for the core's
      `'asym'` fallback). Tested: waters of other copies in 1IRO (3 operators) and 8PAY (2).
- [x] `metal_coordination` (in `stages/interactions.py`, instead of a general table of non-polymer
      residues): one row per metal atom and each atom near it, any residue, so a coordination
      number is a `GROUP BY` at the user's cutoff. Ligand codes are visible through
      `interactions.b_comp_id` and `covalent_links`, so no separate ligand table.
- [ ] A metal on a symmetry axis is only complete if the chain's context is the assembly that
      builds the axis. The core puts each chain in the **first** assembly listing it; for 4INS
      (zinc insulin) that is the monomer, so each Zn sees one of its three His (the hexamer is
      assembly 3). A core question (`build_contexts`): prefer the largest assembly, or the
      author-defined one?

Decisions for `covalent_links`:
- Every record is kept, not only those touching protein (cheap; keeps options open). Partner
  `kind`: protein, polymer (other polymer: nucleic acid), branched (glycans), ligand, metal (a
  non-polymer residue of one metal atom, `gemmi.Element.is_metal`; a heme iron is in a "ligand"),
  water. Per partner also `element`, `alt_id`; per record `role` (`pdbx_role`), `value_order`.
- Polymer partners are resolved by `label_asym_id` + `label_seq_id` (`data.polymer`), others by
  `label_asym_id` + auth_seq_id + ins code (`data.file.hetero` model 1): label_seq_id is "." for
  them and waters share a label_asym_id. Same key (`_hetero.link_key`) for `recorded` in C.
- `distance` (model 1 as processed, after any Reduce flip) next to `file_distance`
  (`pdbx_dist_value`). `distance` is null when the two partners' symmetry operators differ: PDB
  mmCIF files carry no `_space_group_symop` list (checked 4HHB, 8PAY, 1IRO, 5PTI), and gemmi's
  operator order is not known to match the n of `n_klm`. Also null for an atom not in model 1 (an
  alt-B atom: only the first conformation is kept).
- 6OBW's lactam **is** recorded (one record, written as key-value pairs rather than a loop, which
  a grep for loop rows misses); `test_crosslinks` deletes the records to test `recorded = false`.

Known: the 31 Asn/Gln/His residues without a Reduce flip decision (2026-12-09) are covalently
linked (lasso and lactam peptides: 2MAI, 6OBW, 6OC2/4, 6OLD, 6V1N; covalent ligands: 2ID4, 8PAY;
the His-Tyr crosslink of cytochrome c oxidase: 2Y69, 7COH, 1EHK, 3S8G), have incomplete rings
(1L6U, 1L6V, 8A6M), or overlap another atom (2PE9, 1NYJ, 2BFD, 2VQP, 3KIN, 2WOL). The file's
struct_conn records only some of these; `interactions` (kind covalent, `recorded`) finds the rest.
- [ ] Run the ingest on those 31 entries with Reduce and check what `interactions` finds
      (covalent rows with `recorded = false`).

## C. Interactions

**Status:** done on `geometry-bc-interactions` (2026-12-10): `interactions` enabled, tested on
known cases (built hydrogens); the Reduce test skips here. Cost: about 0.3-0.6 ms per residue
(4HHB 0.24 s, 8PAY 0.18 s, on top of the core's 0.2-0.4 s without Reduce or DSSP); about 4-5
rows per residue (1UBQ 4.1, 4HHB 5.2, 8PAY 5.4), so roughly 5×10^8 rows for the whole PDB
(~10^8 residues); Parquet ~46 bytes/row on the fixtures.
**Serves:** 1, 6, 10, 11, 12, 13, 18 (geometry side; the shifts come from F).

- [x] One neighbour search per entry (model 1, in the assembly): hbond (every donor/acceptor:
      backbone, side chain, water, ligand, nucleic acid), salt_bridge, metal, covalent and
      disulfide (recorded or not), xh_pi (N-H, O-H, S-H, C-H), cation_pi.
- [x] Criteria as `PARAMETERS`, stored generously, with the measured geometry; the usual
      definitions (sources checked, below) are in the table description.
- [x] Ambiguity per side: `rotor` (Ser/Thr/Tyr OH, Cys SH, Lys and N-terminal NH3+ as donors),
      `amide_flip`, `his_tautomer` (Reduce X/C/no decision, or built), `his_neutral` (salt bridges).
- [x] Tests (`tests/test_interactions.py`, `tests/test_covalent_links.py`): salt bridge (1UBQ
      K27-D52), sheet H-bond, water bridge (1UBQ water 107: T7 O / G10 N), disulfides (5PTI),
      Fe(Cys)4 (1IRO), heme iron (4HHB), lactam and covalent peptide (6OBW, 8PAY), mirror counts,
      assembly copies. Fixtures in `tests/data/bc-interactions/`.
- [ ] Check with Reduce on the server: `test_reduce` in test_interactions.py (hydroxyl H present,
      same heavy-atom rows as built), and row counts per residue with all C-H (C-H...π grows).
- [ ] Ligand aromatic rings for X-H...π and cation-π (needs ring perception from the CCD).
- [ ] Salt bridges with ligands (phosphates, carboxylates): needs ligand charges; today ligand
      polar atoms appear only as H-bond partners.
- [x] The MCP/`/beta` tool descriptions (J) should list the three tables and the both-sides
      listing (`mirror`). (Done: `query_structure_geometry`'s description.)

How it works (`stages/interactions.py`): each polymer chain and non-polymer subchain is a
`Block` (asymmetric unit frame, heavy atoms, typed donor/acceptor, attached H, antecedents for
angles, KD-trees per subset). For each home chain (core `Context.home`) and each copy of every
block in its assembly, the home atoms are moved into that copy's frame and the copy's trees are
queried; bounding spheres skip far copies. No assembly-wide tree, so capsids cost what their
neighbourhoods cost. A disulfide pre-pass marks Cys SG that may not donate.

Decisions:
- Side a is always a protein atom in its chain's reference copy; side b anything in the
  assembly. Protein-protein interactions are listed from both sides (so "all interactions of
  residue X" is `WHERE a_... = X`); `mirror` marks the second listing (a is the acceptor/anion/
  ring, or for undirected kinds a's key > b's): `WHERE NOT mirror` counts each once. In an
  assembly whose operators are not a closed group, a mirror row may be missing.
- hbond rows are directed hypotheses: one per (donor heavy atom, acceptor), with the donor's H
  nearest the acceptor (so Asn/Gln HD21 vs HD22 is identified). Pairs that could go either way
  (two hydroxyls, hydroxyl-water, water-anything polar) get a row each way. Donors with a fixed H
  (backbone N-H, Trp, Arg, Asn/Gln NH2, His) must pass the H criteria; rotors, waters, ligands and
  non-standard residues are judged by heavy atoms only, so the same rows exist with and without
  Reduce. Left out: pairs in one residue, N(i)/O(i-1), covalently bonded pairs.
- His with a settled Reduce decision (K/F): the protonated N donates only, the other accepts only;
  otherwise both roles. Built hydrogens put H on both His N (so a metal-bound NE2 shows an
  `a_h_atom` in the built case: an artefact, flagged his_tautomer).
- covalent: heavy non-metal pairs within the covalent radii (gemmi, Cordero et al. 2008) + 0.4 Å,
  not within one residue, and not involving a backbone atom of two peptide-bonded residues (4HHB
  has C(i)-CA(i+1) at 1.6-1.8 Å: poor geometry, not crosslinks).
- xh_pi/cation_pi geometry (`height`, `offset`, `theta`) is of the heavy atom (X or the cation),
  so it is the same with and without Reduce; the H's `h_distance` and `angle` are extra.
- C-H...π criteria (C...M <= 4.5 Å, C-H...M >= 120°) are my own generous choice; no literature
  definition was checked.

Sources checked (cite these, not memory):
- Baker & Hubbard (1984) Prog Biophys Mol Biol 44:97: H…A < 2.5 Å and D-H…A > 120°, as MDTraj's
  `baker_hubbard` (mdtraj/geometry/hbond.py) states and implements.
- PLIP `plip/basic/config.py` (Schake et al. 2025 NAR; its comments cite the sources):
  HBOND_DIST_MAX 4.1 Å = Hubbard & Haider (2001) + 0.6 Å (D…A); PICATION_DIST_MAX 6.0 Å
  (Gallivan & Dougherty 1999, charged atom to ring centre); SALTBRIDGE_DIST_MAX 5.5 Å = Barlow &
  Thornton (1983) + 1.5 Å, between charge centres; METAL_DIST_MAX 3.0 Å (Harding 2001);
  WATER_BRIDGE 2.5-4.1 Å (Jiang et al. 2005, widened by -0.1/+0.5).
- gemmi `include/gemmi/elem.hpp`: covalent radii "from Cordero et al (2008) Covalent radii
  revisited, Dalton Trans. 2832" (C is 0.73, the sp2 value).

Surprise: 5PTI's termini (Arg1 N, Ala58 OXT) are 12 Å apart, so there is no terminal salt bridge
in that structure. Its waters are DOD (a neutron structure); they are typed as water by entity.

## D. Side-chain groups, chi angles, rotamers

**Status:** done on `geometry-di-sidechains` (2026-12-10): `stages/groups.py` and
`stages/sidechains.py` are enabled and tested (`tests/test_groups.py`, `tests/test_sidechains.py`;
helper `tests/fake_reduce.py`). Untested with Reduce itself (not in the sandbox; the Reduce tests
skip) and at full scale.
**Serves:** 6 (SG exposure), 8 (methyls), 12 (NH2), 16 (rotamers).

- [x] `groups`: each side-chain functional group (methyls, hydroxyls, thiol, amides, amine,
      guanidinium, carboxylates, imidazole, indole N-H) with its own solvent accessibility, and its
      surroundings: nearest proton of another residue, counts within cutoffs.
- [x] `sidechains`: chi1-chi5, and a rotamer name from a published, citable scheme (chi bins named
      as the penultimate rotamer library does). Not MolProbity's contours unless their licence
      allows it.
- [ ] Run once with Reduce (the compose image) and check: methyls have 3 H, Lys NZ 3, the
      `test_reduce` tests in test_groups.py pass; look at a few `nearest_sc_h` by eye.
- [ ] At full scale, check the size of `groups` (about 1.3 rows per residue; the `nearest_*_h`
      strings are most of it) and drop the ids if they cost too much.
- [ ] Per-model solvent accessibility and surroundings for NMR ensembles: the user chose model 1
      for now (2026-12-10); it would need freesasa per model.

**`groups`** (model 1). One row per group whose heavy atoms are all modeled: methyls (Ala CB, Val
CG1/CG2, Leu CD1/CD2, Ile CG2/CD1, Thr CG2, Met CE), hydroxyls (Ser OG, Thr OG1, Tyr OH), Cys SG,
Met SD (thioether, added for oxidation questions), Asn ND2/Gln NE2 (amide NH2), Lys NZ, Arg (NE, CZ,
NH1, NH2; named CZ), Asp (CG, OD1, OD2; CG), Glu (CD, OE1, OE2; CD), His ring (named CE1), Trp NE1.
SASA = sum of `atom_sasa_*` over the heavy atoms (no hydrogens in it; ProtOr united atoms).
Surroundings in the chain's assembly context, all protein chain copies (no ligands, water,
nucleic acids): `d_sc_h`/`n_sc_h_5`/`nearest_sc_h` and `d_bb_h`/`n_bb_h_5`/`nearest_bb_h` (from any
of the group's hydrogens to other residues' hydrogens; backbone = H on N, CA or OXT, which includes
Gly HA2/HA3, N-terminal H1-3, and the H of an NH2 cap), `d_sc_heavy`/`d_bb_heavy` (heavy atoms;
always there). Without Reduce all hydrogen columns are null: the structure has no hydrogens then
(the core builds N-H and aromatic C-H only inside its own functions), and a partial set would
make the counts misleading. PARAMETERS: search 10 Å (null = nothing within), count 5 Å, bond 1.35 Å.
`chain_hydrogens(chain)` assigns each hydrogen to the nearest heavy atom of its own residue by
distance, so nothing depends on Reduce's names; protonation uses it too.

**`sidechains`** (every model). Chi from the **deposited** heavy atoms: Reduce moves the atoms of
the Asn/Gln/His it flips, and its flips are known only for model 1, so with Reduce the stage
rebuilds the polymer structure from `data.file.block` (as `read_entry_file` does; ~1-3 % of an
entry's time). `reduce_flipped` (model 1, Asn/Gln/His) says where Reduce flipped (terminal chi
+180°). Atoms: IUPAC-IUB 1970 (Biochemistry 9:3471; read at https://iupac.qmul.ac.uk/misc/ppep1.html
and ppep4.html): highest-priority branch by the sequence rule; identical tetrahedral branches
numbered clockwise (Val CG1, Leu CD1: as the file names them); identical planar branches: the
smaller |torsion| is branch 1 (Rule 2.3.2), so Phe/Tyr chi2, Asp chi2, Glu chi3, Arg chi5 are
folded into (-90°, 90°]. Checked against Biopython's internal coordinates (test, < 0.001°). Pro:
chi1, chi2; MSE like Met.
Rotamer: p/t/m letters (Lovell et al. 2000, as Hintze et al. 2016 Proteins 84:1177, PMC4983197,
describe them: p near +60°, t 180°, m -60°) for chi angles between two sp3 atoms only; our
boundaries p [0, 120), t [120, 180] ∪ [-180, -120), m [-120, 0) (midpoints between the peaks, which
Shapovalov & Dunbrack 2011 Structure 19:844 also give). Not lettered: the terminal chi to a planar
group (Asn/Asp/His/Phe/Tyr/Trp chi2, Glu/Gln chi3, Arg chi4 and chi5): bin the numbers. No
outliers, no MolProbity names (user decision 2026-12-10: no contour data). Lovell 2000 itself is
paywalled and was not read.

Measured (stage run time / core process_entry time, no DSSP; "reduce" = the deposited hydrogens
standing in for Reduce's): 1L2Y (20 res, 38 models) groups 2 ms, sidechains 9 ms / 120 ms; 1D3Z
(76 res, 10 models) groups 13, sidechains 10 / 142 ms; 2KXD (20 models) 15, 19 / 260 ms; 4HHB
(574 res, built) 36, 4 / 340 ms; 6NB6 (~1900 res) 150, 32 / 1400-2000 ms. Rows: groups ~1.3 per
residue (model 1), sidechains ~0.85 per residue per model.

Checked in a built release (1L2Y, 1UBQ, 4HHB, 1FB9): buried Leu (rsa_chain < 0.2) are mt 41, tp
14, mm 3, mp 2, tm 1, as expected.

Question coverage when merged: 8 and 12 (exposure) answerable from `groups`; 8 (no other
side-chain proton within 5 Å) needs Reduce's hydrogens (`n_sc_h_5 = 0`); 16 geometry side from
`sidechains` joined to `residues.rsa_*` (shifts with F, NOEs with H); 6 exposure from `groups`
(SG), free vs bonded from protonation's CYS_THIOL with Reduce, or from B/C.

## E. Shift terms per proton, calibrations

**Status:** done on `geometry-e-shift-terms` (2026-12-10), both stages enabled, tested with built
hydrogens and with 1L2Y's deposited hydrogens (standing in for Reduce's); the Reduce end-to-end test
skips here (no Reduce in the sandbox). Tables: `proton_terms` (per entry, every model),
`ring_current_calibrations`, `electric_field_calibrations` and the view `proton_shift_terms`
(release step `calibrations`).
**Serves:** 14, 17, and the ring-current question below.

- [x] Ring-current factors for every proton (HN, HA, side chains, methyls): `proton_terms.g_*`,
      computed as `ring_protons` does (a test checks the aromatic protons match exactly).
- [x] Electric field along each X-H bond: `e_bond` (all residues but its own and i±1),
      `e_bond_neighbors` (i±1), `e_sq` (|E|² of the former), in statvolt/cm, from AMBER ff14SB charges
      (`reboxitory/data/ff14sb_charges.json`, from OpenMM's MIT-licensed `protein.ff14SB.xml`, with
      `ff14sb_charges.LICENSE`).
- [x] Hydrogen-bond geometry per proton: the nearest protein oxygen acceptor (H···O ≤ 3.5 Å,
      X-H···O ≥ 90°, own residue excluded) with distance, angles, sequence separation, interchain.
- [x] Volume: every hydrogen, every model (as ring_protons). Measured below.
- [x] `ring_current_calibrations`: case1995 (paper-checked, the default), shiftx2003 (source code),
      christensen2010 (secondary); `electric_field_calibrations`: case1995 C-H only.
- [x] SQL recipe in `stages/calibrations.py`'s docstring (tested), and the view.
- [x] Tests: `tests/test_proton_terms.py` (charges file, units, ring_protons equivalence, built and
      all-hydrogen paths, field by brute force, H-bond/field sign on 4HHB, calibration signs, release
      and view, Trp-cage against BMRB 5292, Reduce end-to-end when available).
- [ ] With Reduce (on the server): run `test_reduce_hydrogens`; check that Reduce's hydrogen names
      match the ff14SB templates (N-terminal H1-H3, Pro N-terminus H2/H3, Gly HA2/HA3, Ile HG12/HG13
      and HD11-13); a name the template lacks gets no charge (silently). Counting such atoms per entry
      would be a cheap check to add.
- [x] J: describe `proton_terms`, the calibration tables and `proton_shift_terms` in the MCP tool
      descriptions (df23c35 and since), and report the calibration used in results' provenance (default:
      `calibrations.DEFAULT_RING_CURRENT`, also in release.json under release_steps.calibrations).
- [ ] Question table: 14 and R become answerable for every proton (with Reduce), 17 for ring
      currents and C-H electric fields once F's references are joined (shared section; at merge).
- [ ] Release build: ingest counts `count(*)` of every table and view, so `proton_shift_terms` is
      counted at release time (a join of ~10^9 × 9 rows); exclude views from those counts if slow.
- [ ] Ligands, metal ions and water carry no charge, and aren't acceptors (B's hetero atoms could
      be added: a metal ion's field is large); non-standard residues (MSE, phosphorylated) carry
      none either. His N and water acceptors are left to C (interactions).

Decisions and notes for the next person:

- **Methyl and NH3+ groups** (three H on one heavy atom): one row per proton, each with the group's
  average, `group_averaged` = true; the H-bond columns are those of the group's proton nearest an
  acceptor. Chosen so rows join BMRB's HB1/HB2/HB3 one to one (BMRB lists them separately with one
  value; checked on entries 15000 and 5292).
- **proton_kind**: "amide" (backbone H), "alpha" (HA, HA2, HA3), "other" (the rest, including the
  N-terminal NH3+). Calibrations are expanded per kind, so the join is `c.proton_kind =
  p.proton_kind`; electric-field coefficients are per `bond` (C-H only so far).
- **Charges**: template by residue name; His by Reduce's hydrogens (HD1+HE2 HIP, HD1 HID, else
  HIE, AMBER's default and what built hydrogens get); CYX when SG is within 2.5 Å of another SG;
  N-terminal template for label_seq_id 1 with no previous residue, C-terminal for OXT or the last
  residue of the entity; Asp/Glu/Lys/Arg charged. A template hydrogen missing from the structure
  gives its charge to its heavy atom (built mode is united-atom). Field: vacuum, no dielectric,
  protein atoms within 15 Å.
- **Field sign**: `e_bond` > 0 when the field points X→H (pulls electrons towards X: deshielding).
  Case's sigma = A·E with A = −2.69e-12 esu gives δ = −10⁶·A·E = +2.69e-6 ppm per statvolt/cm. The
  X→H direction for E(C-H) is inferred from the physics (a negative A must deshield when the field
  points X→H) and agrees with SHIFTX's code (Es.c: shift = +1e6·1e-12·E·unit(H−X)). Hydrogen-bonded
  amide H in 4HHB have positive mean e_bond, as expected.
- **Check against real data**: in Trp-cage (1L2Y deposited H vs BMRB 5292), the most upfield
  protons (Gly11 HA2 1.05 ppm, Pro18 HB3 0.47, Pro18 HA 2.66) are among the most shielded
  predicted (Case 1995, ensemble mean −3.3, −2.6, −3.3 ppm; SHIFTX −2.5, −2.0, −2.3), and the
  stereo partners (Gly11 HA3, Pro18 HB2) less so, as observed. Case 1995 tends to overshoot here.
- **SHIFTX's electric-field coefficient is not stored**: it goes with SHIFTX's own crude charges
  (C, O, N only), a 3 Å cutoff and residues i±1 excluded (and for HN, oxygens skipped).
- **Cost** (sandbox, one core). Stage alone: built hydrogens, 1L2Y (38 models, 20 res) 0.14 s,
  1UBQ 0.02 s, 4HHB (574 res) 0.15 s, 1AON (8,015 res, 58,674 heavy atoms) 1.4 s, 2K39 (116 models
  × 76 res) 1.5 s; about 2 rows per residue per model. Every hydrogen (deposited, as Reduce's):
  2K39 0.056 s per model, 8.3 rows per residue per model (1L2Y 7.5): about 0.7 ms per residue per
  model, so ~20 CPU-hours for 10^8 residue-models. Parquet (zstd) ~45 bytes per row: 10^9 rows
  ≈ 45 GB. If that's too much, a PARAMETER capping models for large ensembles is the first lever.

### Sources checked

- **Case 1995** (J Biomol NMR 6:341-346, doi:10.1007/BF00197633): Table 3 and Eq. 1, 6, checked
  against the paper by the user (see Open questions); stored as verification "publication".
- **SHIFTX** (Neal et al. 2003, J Biomol NMR 26:215-240, per its README), in SHIFTX2 v1.13
  (http://www.shiftx2.ca/download/shiftx2-v113-linux-20180808.tgz), `modules/shiftx/`: `Rings.c`
  lines 89, 91, 120, 145, 172 (Phe 1.05, Tyr 0.92, Trp6 1.04, Trp5 0.90, His 0.43), `rings.h` lines
  27-29 (HNRC 7.058954, HARC 5.13048, HSRC 5.13048 ppm·Å). Its G is the negative of ours
  (`pairwise_gfactor`), shift = rc_factor·I·G. It also scales negative totals by 1.1 and includes
  the residue's own rings.
- **Christensen 2010** MSc thesis, arXiv:1508.00808, Table 11 (PDF p. 55), Haigh-Mallion "This
  Work": Phe 1.18, Tyr 0.93, His 1.22 (His+ 1.26), Trp5 0.97, Trp6 1.18, B 5.455 ppm·Å (p. 52);
  its SHIFTX column matches SHIFTX's code.
- **ff14SB charges**: OpenMM `wrappers/python/openmm/app/data/amber14/protein.ff14SB.xml` (sha256
  d9f9779c…, in the JSON), generated 2018-03-02 from AmberTools 17.6 `leaprc.protein.ff14SB`, citing
  Maier et al. 2015. Licence: OpenMM's Licenses.txt section 1 (MIT), copied into
  `ff14sb_charges.LICENSE`; the user agreed it may be kept here (Decisions, 2026-12-09).
- Not usable: PLUMED CS2Backbone (CamShift's fitted per-atom ring coefficients), ProCS/ProCS15
  (point-dipole), SPARTA+ (binaries only), Sahakyan & Vendruscolo 2013 (RNA).

### Open questions (E)

- Default calibration: Case 1995 for now (`calibrations.DEFAULT_RING_CURRENT`); the user may choose
  otherwise.
- [x] Electric-field coefficients beyond Case's C-H (2026-12-10, the user's choice of Buckingham
  and Musher, both read): `buckingham1960` (-2e-12 E - 1e-18 E^2, Eq. 13 p. 303, for any X-H bond;
  confirmed for C-H only) for C-H, N-H, O-H, S-H, the default for all but C-H; `musher1962`
  (-2.9e-12 E - 7.38e-19 E^2, Eq. 22 p. 37, C-H theory). Neither paper, nor Kotowycz & Schaefer
  1967, measures N-H or O-H: Buckingham's hydrogen-atom estimate is all there is (Musher's own 1961
  O-H model is withdrawn in his footnote 12). New proton_terms column `e_sq_with_neighbors` (the
  E^2 of the same field as e_bond + e_bond_neighbors; e_sq leaves out i±1), so an entry
  reprocesses. proton_shift_terms.delta_el is now the default set per bond (was: the field set of
  the ring calibration's name, so C-H under case1995 only); the new view proton_field_shifts has
  every set, linear and E^2 apart. Sitkoff & Case 1997/1998 and Ösapay & Case 1991 not read.

## F. BMRB shifts in the geometry database, reference shifts

**Status:** done on `geometry-f-shifts`, tested (fixture Postgres, and the real archive of
2026-12-04 loaded from BMRB's relational CSVs). `--bmrb postgres` reads links from BMRB's database;
the API's `/mappings/bmrb/pdb/sequences` and service key are gone. Release steps `bmrb_shifts` and
`reference_shifts` are ENABLED. Not yet run with DSSP or Reduce, nor on the production database.
**Serves:** the shift side of nearly every question: 1, 2, 5, 6, 10-18.

Shifts are copied into the geometry database at release time (BMRB releases weekly anyway), so
any shift can be joined to any geometry in one SQL query through `bmrb_residue_map`, instead of
a tool per question joining across two databases (decided 2026-12-09).

- [x] `bmrb_db.connect/read_links`: read the BMRB-PDB links and entity sequences straight from
      BMRB's PostgreSQL with the API's `configuration.json` (`BMRB_API_CONFIG`), read-only
      (read-only session, one REPEATABLE READ snapshot). Checked identical to the endpoint's
      output on the real archive (14,094 links, 10,274 entities). The links document is saved
      with each release as `sets/bmrb-links.json`; `--bmrb FILE` reads it back (offline runs).
- [x] Removed the endpoint and the service-key mechanism from the API (`bmrb_pdb_sequences_internal`,
      its SQL, `require_local_or_key`, `has_service_key`, `API_KEY_HEADER`, `test_access.py`, the
      endpoint test) and the key/header code from `reboxitory` (`bmrb_request_headers`,
      `bmrb_api_key`, `API_KEY_HEADER`, `LOOPBACK`, `read_source` headers). `PDB_LINKS` stays in
      the API (MCP tools use it); `bmrb_db.PDB_LINKS` is a copy: keep the two in step.
      `require_local` (2019) and `local-ips` stay. `internal-api-keys` was never in the example
      configuration or docs.
- [x] `bmrb_shifts` (every assigned shift of every BMRB protein entity, linked or not: 12.3 M
      rows; list ID, Atom_chem_shift.ID, entity_assembly_id, isotope, ambiguity code and set),
      `bmrb_shift_lists` (pH, temperature in K with the API's conversion and flag, pressure and
      ionic strength as number + unit, field strengths in MHz with their source, experiment
      count, n_shifts), `bmrb_sequences` (every protein residue, for neighbours and coverage),
      and the view `bmrb_shifts_mapped` (shift + PDB residue key + match_types).
- [x] `random_coil_shifts` + `random_coil_corrections`: Kjaergaard & Poulsen 2011 (citations in
      `stages/reference_shifts.py`), and `shift_random_coil`: every backbone shift with its
      sequence-, temperature- and pH-corrected random-coil value and delta (checked against a
      line-by-line port of the authors' calculator in tests). Alpha-synuclein (6968) comes out
      among the entries with the smallest median |delta|, as it should.
- [x] `shift_statistics`: n, entries, mean, SD, median, MAD by residue and atom over all shifts,
      and over mapped shifts in total and by DSSP code (exact links; one PDB entity per BMRB
      entity: best, most identical, identity, lowest IDs; first chain).
- [x] `shift_pair_atoms` + `shift_pairs`: geminal CH2 and NH2 protons, Val/Leu methyl groups
      (carbons and first protons), Arg NH1/NH2, Phe/Tyr ring sides, with both ambiguity codes and
      the signed difference (1.57 M rows).
- [ ] Open (for BMRB): may the Kjaergaard-Poulsen values be redistributed in this table? They are
      published scientific data, cited; the NIDDK copy's terms restrict redistributing its
      software. The publications themselves weren't available to check the numbers against: the
      University of Copenhagen calculator (the authors' own) and the NIDDK copy agree exactly.
- [x] More random-coil tables: `shift_random_coil` has one row per shift and source, with `is_default`
      (Kjaergaard & Poulsen). Schwarzinger and POTENCI added 2026-12-21.
- [ ] Chemical shift referencing (Chem_shift_reference: DSS/TSP, indirect ratios) per list: the
      user wants doubtful referencing flagged, not excluded (Resume here).
- [x] pD/pH* sample conditions (2026-12-10): read and converted to the H2O-equivalent pH
      (Decisions, (F)); the MCP tools still report pH as deposited.
- [x] J: describe the new tables in the MCP `query_structure_geometry` description (df23c35 and
      since; `/v1/tables` serves each table's own description).

Notes for the next person:
- Release cost, measured on the full archive (12.3 M shifts) with a 40-entry structure release:
  the `bmrb_shifts` step 15 s (COPY out of PostgreSQL as text, 550 MB of temporary CSV in the
  building release directory, deleted; then TRY_CAST in DuckDB), `reference_shifts` 9 s. About
  220 MB more Parquet per release (`shift_random_coil` 135 MB, `bmrb_shifts` 65 MB). No per-entry
  cost (both are release steps). Text is converted in DuckDB because `web.convert_to_numeric` is
  plpgsql with an exception block, slow over 10^7 rows.
- Without a readable `BMRB_API_CONFIG` the shift tables are created empty and release.json's
  `release_steps.bmrb_shifts.note` says why (tests, offline runs). With a configuration that
  can't connect, the release fails: deliberately.
- Core change: `ingest.py` accepts a table definition marked `'view': True` (checked in
  `duckdb_views()`, not exported to Parquet). `bmrb_shifts_mapped` is the only one.
- Duplicate policy, as the MCP tools: in `shift_random_coil`, `shift_statistics` and
  `shift_pairs` each atom counts once per list and assembly copy; conflicting duplicates are left
  out (pairs: value null, `conflicting` true). `bmrb_shifts` keeps every row.
- Temperature and field-strength SQL is repeated from the API's `mcp/semantics.py` (keep in step).
- In the real archive 2,408 shifts have no residue in `bmrb_sequences` (Comp_index_ID outside
  Entity_poly_seq); 1,366 have no Entity_assembly_ID; 1.85 M have no ambiguity code.
- Tests: `tests/test_reference_shifts.py` (no Postgres) and `tests/test_bmrb_shifts.py` (skipped
  without PGHOST). In claude-box another agent's pg-tmp may already hold /tmp:5432; start your own
  cluster on another port/socket directory.

## G. Ensembles, cross-entry comparisons

**Status:** done on `geometry-g-ensembles` (2026-12-10): `stages/ensembles.py` (ensemble_residues,
bond_order, backbone) and `stages/structure_pairs.py` enabled, tested on 1L2Y, 1D3Z (new fixture,
`tests/data/g-ensembles/`), 1UBQ and 4HHB, built hydrogens and Reduce's stand-in
(`tests/fake_reduce.py`). Not run at full scale.
**Serves:** 4 (NMR vs X-ray RMSD), 15 (order parameters, in part).

- [x] `ensemble_residues`: per protein residue of multi-model entries: s_phi, s_psi (dihedral angle
      order parameters), in_core, RMSF of CA (fit on the core, and on every CA), of N/CA/C and of
      the side-chain heavy atoms.
- [x] `bond_order`: S² across the models of N-H, Trp NE1-HE1, CA-HA, CA-CB and methyl symmetry
      axes, labelled as the spread of the deposited models (floor ~1/N), not a measured S².
- [x] `backbone`: N, CA, C per residue, every model of multi-model entries, model 1 otherwise.
- [x] `structure_pairs`: NMR chains against non-NMR chains of their 95 % cluster, aligned by
      sequence, CA and N-CA-C RMSD (all aligned and core; model 1 and mean over models).
- [x] `structure_pairs` with the user's rules (2026-12-10, deb52c5): best-resolution
      partner per non-NMR method plus shared-BMRB partners; chains: both of exactly two deposited
      copies, else the first; NMR-NMR pairs (every other NMR entry, each pair once, every model on
      every model, core = in both cores); new columns nmr_b, n_models_b, rmsd_*_min/_max.
- [ ] Full scale: time structure_pairs on the server (estimate below) and the size of `backbone`.
      NMR-NMR pairs cost ~26 ms per chain pair (20 × 20 models, 100 residues; 1.7 ms against one
      crystal model), and their number grows with the square of the NMR entries per cluster: count
      them on the server's clusters before the first full release.
- [ ] Decide whether `backbone` should keep every residue of the PDB (see the size note).
- [ ] Perhaps: aromatic C-H vectors in bond_order (left out: Reduce flips and ring relabelling).
- [x] Both S² versions (user, 2026-12-10): add the one without self-pairs, (N·S² − 1)/(N − 1),
      as a column; Lange's stays the default. Done 2026-12-21: `s2_distinct`.
- [x] RCI (Berjanskii & Wishart 2005) per residue from BMRB shifts, as another flexibility
      estimate (2026-12-10, 6ac0f45): `stages/rci.py`, tables rci_residues and
      rci_lists, a release step after bmrb_shifts. The Wishart lab's program, ported to Python 3
      (the user's ~/git/rci-python3, local git; the user copied that repository to
      /projects/BMRB/software/rci/python3, so the program is in its rci3/, checked identical and
      passing tests/test_rci.py with REBOXITORY_TEST_RCI_DIR=that path, 2026-12-10). Compose mounts
      GEOMETRY_RCI_DIR at /rci (REBOXITORY_RCI_DIR); without it the tables are empty. Input from
      bmrb_shifts/bmrb_sequences per list and entity_assembly_id, in RCI's -sh format (no
      NMR-STAR 2.1, the user's decision); non-standard residues left out. Port validated: 167
      inputs from 140 random entries give the original's results to its printed precision, 8 fail
      in both; tests/test_rci.py checks the stage against the original on ubiquitin (BMRB 6457)
      and skips without the port. TALOS-N also reports an RCI-based S² (NMRPipe licence, a
      binary), if the port is ever not wanted.
- [ ] Time RCI over all of BMRB on the server (0.2-0.5 s a list, ~15k-20k lists, in parallel).

Decisions (2026-12-10):
- Coordinates are the deposited heavy atoms (`sidechains.deposited_structure`), so Reduce's
  per-model Asn/Gln/His flips don't show up as motion; H-containing vectors (N-H on the
  C(i-1)-N-CA bisector, CA-HA opposite N, C, CB) are derived from heavy atoms in every model, so
  rows are identical with Reduce or built hydrogens (tested).
- Fit per chain (motion between chains of a complex is removed): every model on model 1, then
  3 times on the mean. Core = residues with S(φ) + S(ψ) ≥ 1.8 (PDBStat's convention), which
  needs no prior superposition; fewer than 3 such residues: fit on every CA, in_core all false.
  On 1D3Z the core is 2-72, matching the 1-70 Lange et al. fitted.
- S² = (3/2) Σ_ij ⟨u_i u_j⟩² − 1/2, the self pairs included (as in Lange et al.'s formula), so
  random orientations give ~1/N: said in the description, compare entries with similar N.
- structure_pairs bound (user, 2026-12-10; was 10 partners and 4 chains): per NMR entity, the best
  partner entity per non-NMR method (exact `entries.method` string) by resolution, then pdb_id,
  plus every partner sharing a BMRB entry (bmrb_links, exact or author), plus every other NMR
  entry. Chains: copies made by crystallographic symmetry aren't in the deposited coordinates, so
  an entity with exactly two deposited chains (a dimer without crystallographic symmetry) has
  both compared, any other number its first (by label_asym_id). `n_partners_method` is the count
  before the cap. Entries with NMR among their methods count as
  NMR. Identity level 95. Core RMSD uses the NMR chain's in_core (null for single-model NMR).
- Changed outside my modules: one sentence for these tables in `query_structure_geometry`'s
  description (`server/wsgi/bmrbapi/mcp/tools/structures.py`).

Cost (here, built hydrogens): the ensembles stage takes 2 ms (1UBQ), 18 ms (4HHB), 20-26 ms
(1L2Y, 1D3Z) and 0.22 s (2K39, 116 models), 5-25 % of the entry. structure_pairs: ~1.7 ms per
chain pair of 20 models × 100 residues; a guess of ~400,000 pairs for the PDB is ~11 min, plus
loading the backbone of the chains involved (memory: a few GB at most).
Size: `backbone` is ~35 bytes per row in zstd Parquet; ~10⁸ model-1 residues plus ~3·10⁷ NMR
model rows is ~4.5 GB (and as much again in DuckDB). If that is too much, options: CA only
(about half), or only the entities of clusters that contain an NMR entry (decided at release
time). bond_order is ~3.5 rows per residue of multi-model entries; ensemble_residues one.

Sources verified 2026-12-09:
- S² of an ensemble of unit vectors: Lange OF et al. (2008) Science 320:1471, Supporting Online
  Material: "S² = 4π/5 Σ_{M=-2..2} ⟨Y2M(θ,ϕ)⟩⟨Y*2M(θ,ϕ)⟩", NH vectors "after superimposing the
  backbone atoms of residues 1-70". `test_s2_matches_the_spherical_harmonic_form` checks the
  Cartesian form against it with their Y2M.
- Dihedral angle order parameter and the core threshold: Tejero R, Snyder D, Mao B, Aramini JM,
  Montelione GT (2013) PDBStat. J Biomol NMR 56:337-351 (PMC3932191), Eqn 1:
  S = (1/N) sqrt((Σ sin ϕ)² + (Σ cos ϕ)²), after Hyberts et al. (1992) Protein Sci 1:736-751;
  "PDBStat uses the default convention that if the sum of backbone DAOPs S(ϕ) + S(ψ) ≥ 1.8, then
  the entire residue is taken to be 'well defined'". Its Table 4 reports "Backbone (N, Cα, C)
  RMSD", the backbone definition used here.

## H. NMR restraints

**Status:** done (2026-12-10), `ENABLED = True`, branch `geometry-h-restraints`:
`stages/restraints.py` builds `distance_restraints` (one row per atom pair of every distance
restraint, mapped to label_asym_id/label_seq_id and atom names, bounds, the distance in every
model as a list, min/mean/max) and `restraint_lists` (one row per list: type, potential, file,
counts; or the reason a file gave nothing). Since 2026-12-10 also `torsion_restraints` (one row per
dihedral restraint or alternative range: four atoms, bounds, the angle and its violation in every
model) and `rdc_restraints` (one row per atom pair of every RDC: the coupling as deposited, the
distance and unit vector in every model); `restraint_lists` has a `kind` column (distance, torsion,
rdc) and `details`. Tests: `tests/test_restraints.py` (fixtures in `tests/data/h-restraints/`). Not tested here: Reduce (the fallback for entries deposited without
hydrogens is tested with a stand-in), a full-archive run.
**Serves:** 16 (intra-residue NOEs by rotamer: join `sidechains` on label_asym_id,
label_seq_id and model, with `p1_label_seq_id = p2_label_seq_id`), and NOE-based questions
generally (violations, NOEs consistent with a proton's surroundings).

- [x] Find where the wwPDB archive keeps NMR restraint data and how many entries have it in a
      usable form (findings below, 2026-12-09).
- [x] Core hook for extra source files: `EntryStage.sources`, `stages.stage_sources`, the work
      cache key's `extra_sources`, `EntryData.sources` (details under Decisions).
- [x] `distance_restraints` and `restraint_lists` from `nmr_data` files, else `nmr_restraints_v2`
      files with their pseudo-atoms expanded; distances in every deposited model.
- [x] Archive paths configurable (`REBOXITORY_NMR_DATA`, `REBOXITORY_NMR_RESTRAINTS_V2`; compose
      `GEOMETRY_NMR_*`), the mirror's rsync directories in README.md.
- [x] Tests, cost measurement, `ENABLED = True`; the tables in the `query_structure_geometry`
      description.
- [ ] Question table (shared section, at merge): 16 is now answerable for NOEs, with D's
      rotamers.
- [ ] First full run on the server: check `restraint_lists` coverage (expect ~11,300 entries),
      the share of unmapped rows (`n_unmapped`), files pynmrstar can't read (`error`), and the
      time and memory of the largest entries (2MES).
- [x] Torsion-angle restraints and RDCs from the same files (2026-12-10, user: include what the
      files carry unless it costs much). Details under Decisions below.
- The ~980 NMR entries with only an original `.mr` file (each program's own format) were left out at first
  (user, 2026-12-10); since 2026-12-23 `reboxitory convert-mr` converts them (L, MR_CONVERSION.md). Other kinds of list in the
  NMR-STAR files (J couplings, CSA, ...) are not read either; none were seen in the 39 files whose
  saveframe categories were surveyed.
- [ ] First run on the server: counts of `torsion_restraints` and `rdc_restraints`, and lists whose
      rows are mostly unmapped (`n_unmapped`).

### Findings (2026-12-09, from files.wwpdb.org listings; all files dated 2025-09 or later)

Three directories under `pub/pdb/data/structures/divided/`, each divided like mmCIF (`l2/` for
1l2y), with files directly in the two-letter directory (no per-entry subdirectory):

| Directory | Files | Entries | What |
|---|---|---|---|
| `nmr_data/` | `<id>_nmr-data.str.gz`, `<id>_nmr-data.nef.gz` | 4,706 | wwPDB's current "NMR data" files: NMR-STAR 3 with shifts and restraints (and NEF). Every new deposition (all 8xxx/9xxx NMR entries) plus a remediated subset of older ones (2,253 2xxx). 338 MB of `.str.gz`. |
| `nmr_restraints_v2/` | `<id>_mr.str.gz` | 9,856 | The older remediated restraints (NMR Restraints Grid pipeline: Wattos/FormatConverter/CCPN; Doreleijers et al. 2009, J Biomol NMR 45:389, cited in the file header). Entries up to about 2020 (only 3 entries 8xxx/9xxx). 494 MB. |
| `nmr_restraints/` | `<id>.mr.gz` (plus copies of the `nmr_data` files) | 11,505 | The original deposited restraint files, in each program's own format (XPLOR/CNS, CYANA, AMBER, ...). Read by `convert-mr` only (L). |

Coverage: RCSB search gives 14,971 NMR entries (14,785 solution + 197 solid-state, 2026-12-09).
Of those, 4,704 (31 %) have `nmr_data`; 11,286 (75 %) have `nmr_data` or `nmr_restraints_v2`
(3,274 have both); 12,269 (82 %) have any restraint file. ~980 have only the original `.mr`.

**`nmr_data` (`_nmr-data.str.gz`): reliable mapping, pseudo-atoms already expanded.**
- Distance restraints: saveframes of category `general_distance_constraints`, loop
  `_Gen_dist_constraint`; list attributes `Constraint_type` (NOE, hydrogen bond, general
  distance, "NOE (lower bound)", ...) and `Potential_type` (square-well-parabolic,
  upper-bound-parabolic, lower-bound-parabolic, ...). Also torsion and RDC saveframes (read since
  2026-12-10: see Decisions below).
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
- Expansion rule: `M<S>` = the three hydrogens of the residue's one methyl whose hydrogen names
  start with `H<S>` (group by name minus the last character, keep the group of 3: Thr MG →
  HG21-23, not HG1; Ile MG → HG21-23; Ile MD → HD11-13); `Q<S>` = every hydrogen named `H<S>` and
  then digits (QD → HD1, HD2; QH1 → HH11, HH12), or for a primed `<S>`, `H<S>` and `H<S>'` (Q5' →
  H5', H5''). Anything else unexpanded stays unmapped.
- Checked against Markley et al. 1998 Table 1 (2026-12-10, the user's PDFs of both printings; the
  Pure Appl Chem text extraction loses the names, the J Mol Biol one doesn't). Three fixes to the
  first rule ("every hydrogen starting with H<S>"), now `restraints.PSEUDO_ATOMS` and the digits
  rule: Ile QG is the γ1-methylene only (HG12, HG13), not all five γ hydrogens; QR is all ring
  hydrogens of Phe (HD1, HD2, HE1, HE2, HZ) and Tyr (HD1, HD2, HE1, HE2), was unmapped; G Q2 and C
  Q4 took the sugar's H2'/H2'' and H4' too. Every other Table 1 entry matched the rule.

### Decisions

- Source preference per entry: `nmr_data` if present, else `nmr_restraints_v2`; one file per
  entry, which is the entry's `EntryStage.sources`. Since 2026-12-23 a third, `mr_converted`: our
  conversions of the original `.mr` files, made only for entries with neither, or whose file has no
  restraints in it (L).
  The user decided (2026-12-10) that the server's mirror includes both directories.
- Mapping: `_Entity_assembly.Asym_ID` = label_asym_id, `Comp_index_ID` = label_seq_id (verified on
  36 entries, both formats; 2l21's Comp_index 22 is auth 1906). A residue is mapped only if the
  structure has it with the same residue name (case-insensitive: v2 files have `Qua`). A
  non-polymer is mapped when its entity assembly names one asym ID with one residue.
  label_asym_id/label_seq_id/comp_id/atom_id are as the file gives them; auth ids and `atom` come
  from the structure, so `atom IS NULL` marks what wasn't found.
- Pseudo-atoms (v2 files; nmr_data files are already expanded) are expanded by the residue's
  hydrogen names, not a table (`expand_atom`): M<x> = the one methyl group of hydrogens starting
  H<x>; Q<x>/QQ<x> = all hydrogens starting H<x>; QR and anything ambiguous stay unmapped. Rows
  from one expanded file row share `member_id`. Checked: 1L2Y's v2 file expands to exactly the
  atom pairs and bounds of its nmr_data file (test).
- The depositor's atom name: `Auth_atom_name` (nmr_data), else `Auth_atom_ID` (v2, where
  Auth_atom_name is empty and Auth_atom_ID holds e.g. `HD1*`).
- Distances from the deposited coordinates (re-read from `EntryData.file.block`, hydrogens and
  non-polymers kept, first altloc) in every model (user decision 2026-12-10). An entry deposited
  without hydrogens (1PIS, older entries) uses `EntryData.structure` instead, i.e. Reduce's
  hydrogens (`coordinates = 'reduce'`); without Reduce, its hydrogens stay unmeasured.
  Distances rounded to 0.001 Å; `distances` is LIST<FLOAT>, 1-based in DuckDB.
- Combining a restraint's rows (r⁻⁶ sum, minimum, centre averaging) is left to the query; the
  table description gives the r⁻⁶ sum. Check: with the r⁻⁶ sum, 0-12 restraints per entry are
  violated by > 0.5 Å in most models (1L2Y 0/169, 2L21 2/3276, 9UB0 12/1286).
- A file pynmrstar can't parse, or one without distance lists, gives a `restraint_lists` row with
  a null list_id and `error`, not a failed entry.
- Core changes (minimal): `stages/__init__.py` (`EntryStage.sources`, `stage_sources`),
  `ingest.py` (`_cache_key` adds `extra_sources` {stage: [{file, size, mtime}]} only when there
  are any, so other entries' keys are unchanged; the job tuple gets a 9th element, passed to
  `process_entry` only when non-empty), `structure.py` (`process_entry(..., sources=None)`,
  `EntryData.sources`), `config.py` (`nmr_data`, `nmr_restraints_v2` settings);
  `server/docker-compose.yml` and `server/.env.example` (`GEOMETRY_NMR_*`).
- pynmrstar (>=3.6.1,<4; the API pins 3.6.1) added to `pyproject.toml`.

Torsion angles and RDCs (2026-12-10):
- Read from `torsion_angle_constraints` / `_Torsion_angle_constraint` and `RDC_constraints` /
  `_RDC_constraint` saveframes, in both file formats, with the distance lists' mapping. A file with
  only torsion or RDC lists (2M76: none of distances) used to give a "No distance restraints" error
  row; it now gives its lists.
- Torsions need four definite atoms: a pseudo-atom leaves the row unmapped (none seen). Angle: IUPAC
  sign, checked against gemmi's `calculate_dihedral`. Bounds are kept as the file gives them
  (CYANA writes ranges such as -315..-45 and up to three alternative ranges per restraint, rows with
  Combination_ID 1-3); `violations` per model = the shorter way to the nearer bound of the range
  from lower up to upper around the circle, 0 inside; combining alternatives (min) is the query's.
- Zero-width ranges are genuine: 1D3Z's and one of 1AFO's v2 lists have lower = upper, as in the
  original XPLOR files ("-137.80 0.00": harmonic restraints to one angle); 1AFO's other list (180
  ± 15) converted to 165..195. So the violation is the deviation from that angle.
- RDCs: `value` is RDC_val (v2) or Target_value (nmr_data); error, bounds, RDC_val_scale_factor,
  RDC_bond_length (v2), Weight kept as given. Per model: distance and unit vector atom 1 -> atom 2
  in the model's deposited frame. No alignment-tensor fit is stored (a choice: per model or one
  per superposed ensemble, which couplings, scaling). Checked by fitting a tensor (5-parameter
  least squares) to model 1: 1D3Z N-H Q = 0.046, other backbone lists 0.08-0.19; 2M76 N-H Q = 0.16.
  Lists that mix coupling types (1D3Z's side-chain lists) fit badly in one tensor, as expected.
- restraint_lists rows for RDC lists carry Tensor_magnitude/Tensor_rhombicity when given (nmr_data)
  and Details (nmr_data RDC lists name the coupling type: RDC_NH, RDC_CAC, ...).
- Sampled coverage (2026-12-10, the first files of a few nmr_data directories, not random): torsion
  lists in 22 of 38 files (mostly "backbone chemical shifts"); RDC lists in 9 of 127.
- `PARAMETERS` gained `kinds`, so the next ingest processes every entry again (the cached ones lack
  the new tables' files, which the release build reads for every entry).

### Cost (measured 2026-12-10, this sandbox, 35 entries)

- Stage time: median 0.06 s per entry with restraints (read, map, distances); 0.26 s for 2L21
  (10,894 rows, 20 models); 2.7 s for 7D2O (158,021 rows); 16 s and 2.5 GB peak memory for 2MES
  (719,247 rows, the largest nmr_data file, 7.8 MB). 22 nmr_data files are over 1 MB. Nothing for
  entries without a restraint file (two stat calls in the main process).
- Volume: median ~2,000 rows per entry, 30-90 bytes per row in Parquet (with the per-model list).
  Estimate for the archive: ~11,300 entries, ~30-40 M rows, ~2-3 GB of Parquet.

Investigation files (scratchpad, may be gone): `/tmp/claude-1000/s/618322661849/scratchpad/h-restraints/`
(`files_*.txt` listings, `dl/` and `dl2/` downloads, `scripts/`).

## I. Deposited protonation states

**Status:** done on `geometry-di-sidechains` (2026-12-10): `stages/protonation.py` is enabled and
tested (`tests/test_protonation.py`, fixture `tests/data/di-sidechains/1FB9.cif.gz`). Reduce's side
is tested with the deposited hydrogens standing in for Reduce's; with Reduce itself it is untested
(`test_reduce` skips).
**Serves:** 18 (His tautomers, consistency across models, metal sites).

- [x] `protonation`: each titratable group, each model: the depositors' protonation (from their
      hydrogens) and Reduce's.
- [ ] With Reduce: check what it puts on the termini (H1-H3? HXT never?), and that metal-bound
      His/Cys come out unprotonated on the bound atom now that Reduce gets the ligands and metals
      (`hydrogens._add_context`).
- [ ] Metal sites for question 18 need B/C (which His N binds the metal); join on the residue.

One row per group per model (model = file order, as `deposited_hydrogens` and ring_protons):
HIS_RING, ASP_CARBOXYL, GLU_CARBOXYL, LYS_AMINE, CYS_THIOL, TYR_HYDROXYL, ARG_GUANIDINIUM (added),
N_TERM (any amino acid at label_seq_id 1, so a modified first residue counts and an ACE cap
doesn't), C_TERM (any residue with OXT; an NH2 cap or a missing OXT gives no row). A row is left
out only when there is nothing to report (no deposited hydrogens on the residue in that model and
no Reduce): built X-ray entries have no rows; with Reduce every group has one (~0.3 rows per residue
per model). Deposited state by name, Reduce's by geometry (`groups.chain_hydrogens`). States:
His HID/HIE/HIP/none; others protonated / unprotonated / other (count fits neither). "Unprotonated"
on purpose rather than "deprotonated": a Cys without HG is often a disulfide or metal-bound.

What the files use (surveyed 2026-12-09: 400 small NMR entries, 394 with hydrogens): remediated
names only (His HD1/HE2, Asp HD2, Glu HE2, Lys HZ1-3, Cys HG, Tyr HH, Arg HE/HH11-HH22, N-terminal
H1-3 or H+H2, HXT). No old names (1HD2, HN). Some Lys lack HZ3 in some models (neutral NH2). His
tautomers are mostly the same in every model; 1FB9 His17 is HID in 9 models and HIP in 1 (the
fixture). 1L2Y: Asp9 unprotonated, C-terminal Ser20 COO- (OXT, no HXT).

Measured (stage run time): 1L2Y (38 models) 1 ms built, 16 ms with hydrogens; 1D3Z (10 models) 17
ms; 2KXD (20 models) 32 ms; against 120-260 ms for the core. Most of it is `chain_hydrogens` per
model.

Question 18 is then: `SELECT pdb_id, label_asym_id, label_seq_id, list(DISTINCT deposited_state)
FROM protonation WHERE group_name = 'HIS_RING' GROUP BY ALL HAVING count(DISTINCT
deposited_state) > 1` (and shifts with F).

### Review of 2026-12-11 (docs, science caveats, bugs)

A read-through of the branch. Uncommitted at the time of writing. Tests after it: geometry 150
passed, 14 skipped without Postgres, Reduce and DSSP; MCP 110 run, 10 skipped, on a UTF-8 Postgres
(on pg-tmp's default SQL_ASCII cluster two `TestReadOnlyCursor` tests fail on bytes vs. str:
`createdb -E UTF8 -T template0` first).

Documentation: README gained sections on interactions, side chains/groups/protonation, ensembles
and structure pairs, the two names of each setting (`REBOXITORY_*` in the package, `GEOMETRY_*`
in `server/.env`), and **"Scientific caveats and known problems"**; `documentation/beta.md` gained
the full range of tables, "Interpreting the numbers", and corrected errors and limits;
`../HIGH_LEVEL.md` is new (why DuckDB, what is joined, the tool layer).

Bugs fixed (each with a test unless noted):

- [x] (F) `shift_random_coil`: the neighbour corrections were grouped without `entity_id`, so two
      entities with a null `entity_assembly_id` and the same residue number shared (summed) them.
- [x] (A) `--ids NAME=URL` failed at the very end of the release build (the URL was used as a file
      name under `sets/`): the name is now the URL's last part; set names with `/` are refused.
- [x] (A) `chain_sets` could hold one chain twice in a set (an ID listed twice; two protein
      label_asym_ids sharing an auth_asym_id), doubling the statistics: one row per chain and set.
      (No test.)
- [x] (K) `/v1/sql` rounded every float to six significant digits, doubles included (a sum of
      1234567.89 came back as 1234570): only single-precision values are rounded now.
- [x] (A) A worker dying between two waits made `pool.submit` raise and aborted the ingest, past
      the one-at-a-time recovery. (No test; a race.)
- [x] (K) dssp: a dangling dictionary symlink in the cache stopped every ingest. (No test.)
- [x] (G) rci: a shift with a null `comp_id` could fail the release build; status "no standard
      residues" documented. (No test.)
- [x] (A) A failed PISCES download left its temporary file. (No test.)
- [x] (J) `aggregate_shifts`: pair mode failed with the default `group_by`; `group_by:
      ["ambiguity_code"]` returned no groups (distribution mode) or a 500 (pair mode, now a 400).
- [x] (J) `get_entry`: saveframe categories with capitals (`NMR_spectrometer`) were never found;
      `truncated` looked at loops that were not returned. (No test.)
- [x] (J) `get_pdb_links.not_linked` was computed from the rows after `LIMIT`.
- [x] (J) `get_experimental_conditions.entries_without_shift_lists` listed entries whose other
      lists exist. (No test.) The server instructions now name Entity_assembly_ID in the residue key.

Found then, fixed the same day on request (tests: geometry 151 passed, 14 skipped; MCP 112 run,
10 skipped):

- [x] (J) `query_nmrstar`: `distinct` with an `order_by` tag that is not returned is a 400;
      numbers in `in`/`between` are sent as one type and text values as text; a non-number
      compared with a numeric tag is a 400; null list values are refused; `entry_ids` accepts
      metabolomics IDs (`bmse000001`). NaN and infinity fail validation for every tool.
- [x] (J) `semantics.temperature_k`: a unit written in the value now wins over `Val_units`
      ("298 K" with units "C" is 298 K), as its docstring said; the copy in
      `mcp/tests/build_test_database.py` changed with it.
- [x] (J) dbloader's `web.temperature_k` (webapi.sql) changed the same way on 2026-12-21
      (dbloader 3569910, bumped in dictionary 99fd48e): the value's own unit first (C, then K),
      then the units tag. It takes effect in `web.chem_shifts` and `web.aromatic_ring_pairs` at
      the next database reload; until then they differ from the conditions tools for the rare
      rows where the two units disagree.
- [x] (J) `field_strength_mhz`: a decimal comma before MHz ("600,13 MHz").
- [x] (J) A Redis Sentinel outage (`ServerException` from `RedisConnection`) no longer fails the
      call: the call limit and the snapshot time are skipped, as for any Redis error. (No test.)
- [x] (J) Provenance `tables`: `web.uniprot_mappings`, `web.pdb_link`, `web.chem_shifts` named
      where read; `/v1/sql` returns the tables and views the query names (`tables`), which
      `query_structure_geometry` puts in its provenance.
- [x] (J) `require_linked_experiments`: the description says lists whose experiments name no
      readable field are left out too.
- [x] (K) `docker-compose.yml`: the geometry volumes no longer use `${VAR:?}`; an unset
      `GEOMETRY_DATA_DIR` or `PDB_ARCHIVE` stops only the geometry containers (bind mounts with
      `create_host_path: false`).
- [ ] (K) That compose change was **not tried with Docker** (none in the sandbox): run
      `docker compose config` and `docker compose up webapi` on the server.
- [x] (K) `GET /v1/entries/{pdb_id}` names the tables it cut in `truncated`.
- [x] (K) The structure-tool tests no longer log a `KeyError` (the mock gives a new body per call).

2026-12-21, on request, with a second review of the uncommitted work before committing it:

- [x] (J) Temperature bins in `aggregate_shifts` and `aromatic_ring_flip_stats` (question 2): new
      `temperature_bin_origin_k` (default 273.15 K), edges at origin + n·width, lower edge
      included, temperatures snapped to 0.5 K from the origin first (so 303 K and 30 °C, recorded
      either way, share a bin); groups give `temperature_k_from/to` and `temperature_c_from/to`
      instead of the centre `temperature_k` (a change to the beta output). `temperature_bin_k`
      minimum raised from 0.1 to 0.5 K, the snap. One helper in `mcp/tools/common.py`.
- [x] (K) `/v1/sql` still rounded doubles that happen to be exact float32 values (1234567.0 gave
      1234570): float32 values now get the shortest decimal with the same float32 value.
- [x] (J) Corrections to the 2026-12-11 changes: the structure tools' notes said `groups` includes
      ligands (it doesn't); `find_related_entries` named `web.chem_shifts` and
      `web.uniprot_mappings` in its provenance when it hadn't read them.
- [x] (F) The geometry copies of the two rules (`stages/bmrb_shifts.py` `_temperature_k`,
      `_field_strength_mhz`, which build `bmrb_shift_lists`) had the same two bugs: fixed, with a
      Postgres test. Four copies of the temperature rule now exist (API, dbloader, geometry, the
      API's test database); any change goes to all four.
- Tests: geometry 159 passed, 6 skipped (Reduce, DSSP) with Postgres; MCP 113 run, 1 skipped, on
  a UTF-8 cluster with fakeredis installed.

Found by running the questions against the live release (20261211T131128Z), 2026-12-21:

- [x] (G) `structure_pairs` trusted RCSB's clusters, which can hold different domains of one
      protein even at 100 % (2MRK_1, a Fyn SH2 construct, and 1SHF_1, the Fyn SH3 domain, share
      a line of `clusters-by-entity-100.txt`). Live, 18 % of the pairs (1,369 of 7,632) had under
      50 % identical aligned residues and a median core backbone RMSD of 10.6 Å. Partners must now
      also match by sequence (≥ 90 % of aligned residues identical, ≥ 80 % of the shorter
      sequence aligned), checked before ranking so a mismatch can't take the one slot per method;
      `release.json` records candidate and matched entity pairs. **Needs a release build** (the
      step runs per release; no re-ingest).
- [x] (K) `/v1/sql` reported `"tables": []` for any query with `JOIN ... USING`: DuckDB's
      `get_table_names` binds the query and fails on it. The tables now come from the parsed
      query (`json_serialize_sql`).

The user's decisions on SCIENCE.md's improvements (2026-12-21), none started yet:

- [x] (E) Assemblies: keep the first assembly; documented (README Methods, SCIENCE §4).
- [x] (E) Ring currents from DNA/RNA bases (Case 1995 Table 3, Haigh-Mallion column, checked
      against the page 2026-12-21) and from ligand rings perceived from coordinates (flat, every
      substituent in plane, conjugated bond lengths; heme pyrroles included), intensity by size
      (`ring_size`, the 2026-12-10 decision); flag `n_ligand_rings`, `d_nearest_ligand_ring`; view
      columns `delta_rc_nucleic`, `delta_rc_ligand`. Needs a re-ingest (PIPELINE_VERSION at merge).
      Correction: Case 1995 has no heme intensity (this item said it had). The heme macrocycle
      current still needs a published model (Cross & Wright 1985 J Magn Reson 64:220, or the
      point-dipole heme model of Shulman et al.; neither is here to check).
- [x] (E) Heme macrocycle ring current (2026-12-21), Cross & Wright 1985 (10.1016/0022-2364(85)
      90346-4), checked against the page images: Table 4 Haigh-Mallion intensities, macrocycle
      1.993 +/- 0.054 and pyrrole 0.55 +/- 0.14 (calibration `crosswright1985`); Table 1's
      macrocycle is 16 atoms, radius 2.874 Å, which is the N-Calpha-Cmeso inner loop (4HHB's: 2.87-
      2.94 Å). Their scale, Eq. 6 with the protein factor 4.06 ppm over K of a benzene proton
      (Table 1 geometry), is B = 5.455 ppm·Å, Case's. Porphyrins are perceived from the ligand
      rings (four pyrroles, four meso bridges): `g_porphyrin_assembly`, `g_pyrrole_assembly` (the
      pyrroles leave `g_ligand5_assembly`), view column `delta_rc_porphyrin`. Check: His16 HD2 of
      c551 (351C, their structure, now in tests/data) -6.97 ppm against their -7.03; His18 of tuna
      c (5CYT) -7.14 / -7.36 against -7.17 / -7.65. Needs a re-ingest (PIPELINE_VERSION at
      merge).
- [ ] (E) Rings of non-standard protein residues (PTR, ...) through ligand_rings.
- [x] (C) C-H...pi contacts, Brandl et al. 2001 criteria, checked against the paper
      (10.1006/jmbi.2000.4473, Methods p. 374) on 2026-12-21: d(C-X) <= 4.5 Å and C-H...X >= 120°
      are the stored cutoffs already (the README called them this project's own: corrected);
      d(Hp-X) < 1.2 Å (Arg, Phe, Tyr, Trp-6) or < 1.0 Å (Asn, Gln, Asp, Glu, His, Trp-5) is a
      WHERE on `h_offset`; new kind `ch_pi` for the amide, carboxylate and guanidinium planes.
      Needs a re-ingest (PIPELINE_VERSION at merge).
- [x] (G) `bond_order.s2_distinct`: S² over pairs of different models, next to `s2` (needs a
      re-ingest: the PIPELINE_VERSION bump at merge).
- [x] (F) Random coil: Schwarzinger et al. as a second source (2026-12-21). Base values from
      Schwarzinger et al. 2000 (10.1023/A:1008386816521) Table 1, text compared with the rendered
      page; neighbour corrections A-D for HA, CA, H, N, C from the 2001 paper's Tables 1-5
      (images, transcribed with the glycine shifts behind them: a test recomputes all 400
      corrections from the shifts; only Pro's B for CA differs, -2.0 as printed, footnote e).
      Eq. 5 with all four corrections; no temperature or pH dependence (8 M urea, pH 2.3, 20 °C);
      Cys reduced and Pro trans as references, Cys "oxidized" and Pro "cis" as extra states;
      Hβ not loaded (not stereo-specific). A release rebuild, no re-ingest.
- [x] (F) POTENCI (2026-12-21): its program, potenci.py3 at commit 6c90a07bb0 (MIT), in
      `reboxitory/vendor/` unchanged but for line endings and a main() guard (a test rebuilds the
      upstream bytes and checks their SHA-256); `stages/_potenci.py` runs it with its pKa cache in
      memory. `reference_shifts` runs it per shift list and protein entity (`potenci_lists`,
      `potenci_random_coil`; one run per distinct sequence, temperature and ionic strength, every pH
      sharing the pKa step; a process pool of `workers`) and adds it to `shift_random_coil` as
      "Nielsen & Mulder 2018 (POTENCI)". Checked: the release's values equal what its own command
      line prints for the same sequence and conditions (pH 4.5, 15 °C, 150 mM, and none). Found:
      the program's tables are the same in all three releases, but its central shifts differ from
      the paper's Table 2 by up to 0.18 ppm (Asp N; the program's are used); its temperature
      coefficients are Kjaergaard's rounded to 0.1 ppb/K except His C', HN, HA. Cost: 1.5 s
      (ubiquitin) to 3 s (150 residues) per distinct sequence and condition, so a few CPU-hours
      for the archive at worst: time it on the server's first release build. A release rebuild,
      no re-ingest.
- [x] (F) Referencing: PANAV's offsets per shift list and chain in a new release step,
      `bmrb_shift_referencing` (its own table rather than columns of `bmrb_shift_lists`, which
      another step owns). PANAV run by the geometry image itself (the jar copied into
      `reboxitory/data`, Java added to the image), not through the API: 0.1 s a run, cached by
      the loop's hash. A loop rebuilt from `bmrb_shifts` gave PANAV's output for the deposited
      loop on all 42 lists of 4020, 5387, 6457, 15000, 17769, 18857. PANAV prints offsets for
      nuclei the list lacks (kept null) and "No reference offsets required" for tiny lists. Flag
      thresholds 1 ppm ¹³C, 2 ppm ¹⁵N (its ¹⁵N offsets scatter: 6457 +1.09). No re-ingest needed,
      a release build. **Not tried in Docker** (`default-jre-headless`). Then (2026-12-21) PANAV
      became panav_rs, the Rust port the API's validation uses too (a pinned dependency): the same
      table as the jar's on all 1203 runs from 1000 random entries' shifts, a millisecond a run,
      so no Java in the image and no cache.
      Then panav_rs 0.2.0 (pinned at d6564b3), with six of the jar's bugs fixed (its CHANGES.md):
      the sequence is passed from `bmrb_sequences`, and an offset is null with 20 or fewer shifts
      (so `MIN_SHIFTS` = 10 for `flagged` is gone). The table changes at the next release build.
- [x] (F) Measured order parameters: `bmrb_order_parameters` (NMR-STAR `Order_param` with its
      list's units, protein entities, values as deposited; `vector` names the `bond_order` vector)
      and the view `bmrb_order_parameters_mapped`, in the BMRB step. About 20,000 values in 258
      lists, mostly backbone N and methyls. A release build, no re-ingest.
- [x] (E) The own residue's ring-current and field contributions as separate columns
      (`proton_terms.g_<ring>_own`, `e_bond_own`: charges beyond two bonds, bonds by distance;
      `proton_shift_terms.delta_rc_own`, `delta_el_own`); the totals unchanged. Needs a re-ingest.

Open after the first run (QUESTIONS.md):

- [ ] (I) Reduce's His tautomers don't track the solution state (27 % the same in every model;
      13C the same for HID/HIE/HIP). Say so in the tool notes, or drop the state from the
      advertised uses.
- [x] (E) Question R, investigated (2026-12-21): not a bug. The ring protons' own shifts track
      their predicted ring current (Phe/Tyr HD/HE, exact links, model 1: r = 0.30, 133,031
      protons; predicted <= -1 ppm, observed -0.46 ppm from the median), so the terms and the
      keying work for them. The difference between the two sides doesn't: r about 0 for NMR and
      X-ray structures, small and large (> 0.15 ppm) splits, model 1 or the mean over models, with
      or without the field term (909 NMR, 133 X-ray rings). The predicted side difference (median
      0.12 ppm) is a small residual below the precision of the structures and of the missing terms
      (peptide-group anisotropy, screening of the field). Answering R needs those terms, or rings
      in high-resolution crystal structures with known slow flips (BPTI, ...) as a benchmark.

[SCIENCE.md](SCIENCE.md) summarises the caveats and recommends changes, in priority order;
[QUESTIONS.md](QUESTIONS.md) has the users' questions as asked, with what limits each.
SCIENCE.md's recommendations are proposals, not yet agreed with the user.

Science caveats written up in the README that are not yet items elsewhere in this file:

- [ ] (E) Reduce's flips are recorded for model 1 only; other models of an ensemble can differ
      without a flag. Record per model, or apply model 1's flips to all.
- [ ] (E) The electric field is unscreened vacuum Coulomb with full charges on every Asp, Glu,
      Lys, Arg and terminus, and an atom-based 15 Å cutoff: `delta_el` is dominated by distant
      charges. Consider a distance-dependent dielectric or a short cutoff as a second column, and a
      residue-based cutoff.
- [ ] (E) No peptide-group magnetic anisotropy term, the largest missing term for HN and HA.
- [ ] (E) Check whether the Tien et al. 2013 maxima are comparable with FreeSASA/ProtOr areas.
- [ ] (F) `shift_statistics` over unfiltered shifts (solid-state, denatured, paramagnetic,
      outliers); a filtered subset like BMRB's own statistics. Oxidised Cys and cis-Pro in the
      random-coil values; deuterium isotope effects.
- [ ] (G) `structure_pairs`: the partner is chosen by resolution only (mutants ≤ 5 %, ligand
      state, oligomer); a per-domain fit for multi-domain proteins.
- [ ] (H) Restraint violations depend on the averaging (r⁻⁶ sum against centre) and on pseudo-atom
      corrections already in the depositor's bounds; a column for the centre-averaged distance.

## J. MCP and `/beta` REST endpoints, documentation

**Status:** done on `geometry-j-beta-api` (2026-12-10): every MCP tool at `/beta/<name>` with a
listing at `GET /beta`, documented in `documentation/beta.md` (linked from a note at the bottom of
the README); the RCSB 3D Motif Search pointer; `views/reboxitory.py` removed; the cluster95 /
cluster30 sets and `release_info` described in the structure tools. Open: keeping the tool
descriptions current as other workstreams add tables (below).

Since 2026-12-21 (cb7c4d1) the endpoints are `/tools/<name>`, not `/beta/<name>`, documented in
`docs/mcp/http.md` (Read the Docs); `documentation/beta.md` is gone. `/beta` was never publicised,
so no note about the old path is kept anywhere. The `/beta` below is this section's history.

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
- [x] (Fixed 2026-12-11, 190c042: the mock gives a fresh body per call.) Pre-existing test noise, not from J: `test_structure_tools.TestStatistics.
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
- [x] Merged A–J into `geometry` (2026-12-10); `PIPELINE_VERSION` 4; the MCP description lists
      every table; views are no longer counted at release time. Geometry suite 141 passed, 6 skipped
      (Reduce, DSSP); API MCP tests pass except the two read-only-cursor tests that fail only on a
      SQL_ASCII pg-tmp cluster.
- [ ] Deploy on the server: `docker compose config`, then `docker compose up --build -d`; the mirror
      must include `divided/nmr_data` and `divided/nmr_restraints_v2` (geometry/README.md).
- [ ] On the server, before the full run, with real Reduce and DSSP: `docker compose run --rm
      --no-deps geometry python -m pytest` (the skipped Reduce tests: hetero context, a zinc finger,
      4HHB's proximal His, Reduce's N-terminal and Pro hydrogen names against the ff14SB charge
      templates, protonation of the chain termini); then `--limit 500`, check timings and sizes.
- [ ] Redeploy with the latest `geometry` commit (`git pull`, `docker compose up --build -d`: webapi
      too, for the MCP description) and start the `--all` ingest again. The restraints and
      proton_terms parameters changed, so every entry is processed again; the work cache stays in
      `work/v4`. New since the first attempt: the `rci` release step (compose mounts
      GEOMETRY_RCI_DIR, default /projects/BMRB/software/rci/python3/rci3, at /rci; set it in
      server/.env if the server's .env predates it), bmrb_shift_lists' pH columns, the field sets.
      After the run check: `SELECT split_part(status, ':', 1), count(*) FROM rci_lists GROUP BY 1`
      (mostly ok; the 167-list validation failed 8, non-standard residues or one shift), the time
      the rci step took (release.json), and `SELECT ph_conversion, count(*) FROM bmrb_shift_lists
      GROUP BY 1` (BMRB 2026-12-10: ~350 pH*, ~165 pD).
- What the first `--all` attempt (started 2026-12-10, stopped for the restraints change) showed.
  The full reprocess settles the first three; nothing needs deleting by hand:
  - Cα-only models (2XYY, 3IYH, 1AAT, 1F6G, 1RH2, 1A1D, 1ABN, …: "Reduce added no hydrogens") failed;
    `check_chains` now skips them ("Only Cα atoms …").
  - A charge on top of a proton (overlapping atoms) gave a NaN field (numpy "invalid value in
    divide" in proton_terms). Now charges closer than `FIELD_MIN_DISTANCE` (0.5 Å) are left out.
    Check after the run that none are left: `SELECT DISTINCT pdb_id FROM proton_terms WHERE NOT
    (isfinite(e_bond) AND isfinite(e_sq) AND isfinite(e_bond_neighbors)) OR e_sq > 2.3e13 OR
    abs(e_bond_neighbors) > 4.8e6` (a field of 1 e/Å², a unit charge at 1 Å, is beyond any real
    one). If a later fix like this one must not reprocess everything, delete only the affected
    entries' `<data>/work/v4/<mid>/<ID>/entry.json` and run the ingest again.
  - Some nmr_restraints_v2 files (1AFO, 1AJY, 1AMB, ...) have two `_Constraint_file` loops in their
    `constraint_statistics` saveframe, which pynmrstar refuses ("cannot read ... two loops with the
    same category"). `read_star` now drops that saveframe and parses again. Check after the run:
    `SELECT DISTINCT pdb_id FROM restraint_lists WHERE error LIKE 'Cannot read the file%'`.
  - [ ] mkdssp timed out (300 s, `DSSP_TIMEOUT`) on giant EM assemblies (10LL, 11EQ, 12US: 40,000-
    70,000 residues). They are ok without DSSP (`dssp_error`) and cached, so not retried; the rerun
    will time out on them again. Decide: longer timeout for them, DSSP per chain above some size,
    or leave it.
  - [ ] Startup took 14.5 min before processing began (the cache check: a stat of every archive file
    plus two restraint-file checks per entry, on the archive mount). Listing the restraint
    directories once instead of two stats per entry would help.
- [x] Rerun of the sets (no `--all`), release `20261221T181429Z` (2026-12-21, before 07eb367, so
      PANAV from the jar): 18,904 entries ok, 817 skipped, 115 not in the archive (48 obsolete);
      DSSP failed on 1; RCI 17,650 ok, 263 failed; 6 restraint files unreadable; pH* 745 and pD 70
      lists converted. Field check: no NaN, but 808 protons in 175 entries have `e_sq` > 2.3e13
      (up to 2.7e14). Cause, below: hydrogens on nitrogens that are bonded.
- [x] (B+E+I) **Hydrogens and charges on bonded nitrogens.** Reduce gets no LINK records
      (`hydrogens._pdb_input`, minimal PDB) and treats every chain's first residue as a free N
      terminus, and every Lys NZ / Asn ND2 as free, so it adds NH3+ (or NH2) hydrogens to a nitrogen
      that is an amide. The extra hydrogens sit on the partner (H...O 1.3-1.6 Å). Found from the 808
      (2026-12-21): 586 are H1/H2/H3 of first residues of head-to-tail cyclic peptides (cyclotides,
      θ-defensins: 1HVZ, 2N8E, 5H1H) and lasso peptides (N to Asp CG / Glu CD: 2LS1, 5T56), recorded
      in covalent_links for 69 entries, not recorded for others (5VAV, 7BZ8, 8DYN, 9NY3: found by
      distance only); most of the rest are Lys NZ isopeptides (ubiquitin chains 2N13, lactam staples
      7OSD/6CIX, pilus isopeptides 5U5O/6BBW). A few are real overlaps in NMR models (5UJN Arg74 HE,
      1MEK, 1BPV: H...O ~0.5 Å). Recorded N-C links with an extra H, model 1: Asn ND2 860 residues
      (260 entries, glycosylation), Lys NZ 130 (83), backbone N ~200. Charges are wrong too:
      `residue_template` gives NTERM charges to label_seq_id 1 without a predecessor (cyclic or
      not), and a bonded Lys keeps +1. Fix: after Reduce, find N atoms bonded (by distance, and the
      recorded links) to a heavy atom of another residue or ligand; keep one H, placed on the
      bisector in the amide plane (1.01 Å), and drop the others; no N-terminal template for a bonded
      first residue; the protonation stage reports such N as amides. Needs Reduce to test, and a new
      PIPELINE_VERSION (or deleting the affected entries' work files).
      Why Reduce does this (checked 2026-12-21 with MolProbity's Reduce 3.24 on 1HVZ and 5T56): it is
      Reduce's own behaviour, not our input. LINK records make no difference; it drops two of the
      NH3+ hydrogens but leaves the third at its tetrahedral place, 0.6-0.9 Å from the bonded carbon.
      reduce2 as an alternative: the deferred item below.
      Done (2026-12-21, PIPELINE_VERSION 5): `hydrogens.fix_linked_nitrogens` runs after Reduce. An N
      of an amino acid bonded to a carbon of another residue or of a ligand/glycan (as interactions.py
      finds covalent bonds: covalent radii + `chemistry.COVALENT_TOLERANCE`; a chain's own peptide
      bonds, backbone pairs of peptide neighbours, and an N that already has a peptide bond left out,
      the last as clashes of poor models) keeps 3 minus its heavy neighbours: one H at 1.01 Å on the
      bisector in the plane of its two bonds, named H (backbone N), HZ1 (Lys NZ, equivalent names) or
      the nearest of Reduce's (Asn HD21/HD22); none on an N with three (Pro, an alkylated His ring N).
      `structure.Residue.linked` holds the N and, for a polymer partner, its carbon; with it
      proton_terms uses no N/C-terminal template for a cyclic peptide's ends and neutral templates for
      a linked Lys (LYN, HZ1 taking HZ2's charge), Asp CG / Glu CD (ASH/GLH); protonation leaves out
      N_TERM, C_TERM, LYS_AMINE and Asp/Glu carboxyl groups that are linked (an alkylated His stays);
      a linked first N is a backbone donor. Checked with Reduce 3.24 on 1HVZ model 1: Gly1 H...C(Arg18)
      0.89 -> 2.02 Å, e_sq 4.1e11. Tests: tests/test_hydrogens.py (1HVZ added to tests/data).
      Not done: phi/psi of a cyclic peptide's first residue (no `previous`; the ring is not closed in
      `collect_chains`); Cys SG bonded to a carbon (thioether, heme) is not looked at. After the next
      ingest, rerun the field check: the 808 should be down to the real overlaps.
- [ ] (deferred; user, 2026-12-21: stay with Reduce for now) **reduce2 instead of Reduce.** reduce2
      (cctbx's mmtbx.reduce2, the Richardson lab's Python successor to Reduce) builds hydrogens from
      the model's own bonds and the monomer library, so it gets bonded nitrogens right by itself; we
      correct Reduce's instead (hydrogens.fix_linked_nitrogens, above). Evaluated 2026-12-21:
      - Versions matter. The PyPI wheel (cctbx 2025.11) dropped the second H of every CH2 (HB3,
        HG3, Gly HA3: 519 H on 1UBQ against Reduce's 629, cause not found) and crashed on 5U5O. The
        conda-forge build, cctbx-base 2026.11, has neither problem: use it (or later).
      - Setup (neither package ships the chemical data): micromamba, `micromamba create -c conda-forge
        python=3.12 cctbx-base=2026.11 rdkit` (rdkit: needed for entries with ligands, else
        ModuleNotFoundError); a chem_data folder with `geostd` (github.com/phenix-project/geostd; it
        serves as `mon_lib` too, the CCP4 monomer library is not needed) and `chemical_components`
        (the wwPDB CCD, components.cif.gz split into `<first letter lowercase>/data_<CODE>.cif`;
        the ingest image already has the CCD). cctbx finds chem_data through
        libtbx.env.find_in_repositories, which knows only its own install: wrap it to fall back to the
        folder, then run `iotbx.cli_parser.run_program(mmtbx.programs.reduce2.Program)`. Options as our
        Reduce flags: `use_neutron_distances=True add_flip_movers=True` (model_id counts from 1;
        omitted, every model). ~750 MB environment, 1.7 GB chem_data.
      - Results (2026.11): all nine test entries ran (1HVZ, 5VAV, 5T56, 7BZ8, 2N13, 5U5O, 3M5Q, 1UBQ,
        4HHB). Every bonded N got one H on the bisector of its bonds (H...C 2.00-2.14 Å), recorded
        link or not, named as fix_linked_nitrogens names them (H, HZ1, HD21). Against Reduce 3.24:
        1UBQ the same 629 names; 4HHB, 3M5Q, 5U5O all but ~10 names the same (His tautomers, a few OH
        and N-terminal H); positions the same (median 0.03 Å) except methyl and NH3+ rotations.
        Flips come in its description file, not USER MOD records: parse_flips would be rewritten.
      - Cost: 1-11 s for model 1 of an entry (Reduce: 0.05-0.3 s, about 30-100x); 2N13's 20 models
        41 s, 1.1 GB peak. With the ingest's default of one worker per CPU (REBOXITORY_WORKERS=0,
        no CPU limit in compose) on the 64-core server, ~20,000 entries at ~5-10 s are ~30-60 min
        more per full reprocessing, and `--all` (~230,000) ~5-10 h; memory up to ~1 GB per worker on
        ensembles. Weekly runs only process new and changed entries.
      - Why it might be worth it later: ligand and glycan hydrogens from the CCD (Reduce's het
        dictionary is old), bonded atoms handled in general (Cys thioethers, heme links), and it is
        the maintained one. Switching changes hydrogens on every entry (PIPELINE_VERSION).
      - Caution: run trials with a memory limit (ulimit -v) and keep large downloads off /tmp where
        it is tmpfs: the first trial (the 2025.11 wheel, a 20-model ensemble, with ~4 GB of
        downloads in a tmpfs scratch folder) exhausted a 60 GB workstation.
- [ ] First `--all` ingest (the whole PDB, about 230,000 entries, rather than the sets' ~20,000);
      check counts, timings and disk (estimates: interactions ~5×10^8 rows,
      proton_terms ~10^9 rows / ~45 GB, backbone ~4.5 GB, restraints ~2–3 GB per release).
- [x] Remove the `.worktrees/` checkouts and the `geometry-*` workstream branches (2026-12-21; only
      `origin/geometry` is left on the remote, merged into `v2`).
- [x] Retire the old `reboxitory` repository (removed by the user, 2026-12-21).

---

## L. Nucleic acids, protein-RNA complexes

**Status:** done on `v2` (2026-12-23), but for the open boxes below. The full ingest and the first run of
`convert-mr` are in release 20261223T193218Z, the second in 20261223T214538Z.

### Resume here, L (2026-12-23)

The code is done and tested, and release 20261223T214538Z is live and checked. What is left, in order:

1. On the server: pull the commit that added `SEEDS` (`mr_convert.py`), then from `server/`:

   ```sh
   docker compose build geometry geometry-ingest geometry-convert-mr
   docker compose run --rm geometry-convert-mr   # 83 files, up to three times each
   docker compose run --rm geometry-ingest       # only the entries whose converted file changed
   ```

   No records need deleting. The Docker images were not built with this change here.
2. Check it: `mr_conversions` should have 2B6G as "converted" with 2,134 restraints (it had 35). Release
   20261223T214538Z had 670 converted, 85 partly, 16 rejected, 324 none, 4 failed (1TBA, 2P80, 4A52, 7F7N).
   If other entries gained restraints, correct "It seems rare" in MR_CONVERSION.md ("The result can vary").
3. Update the tool list in the docs, now that `compare_shifts` is deployed: `docs/update_mcp_tools.py`, and
   an entry for it in `docs/mcp/tools.md`.
4. The open boxes below, first the questions and reports for the parser's author.

From a review of a session in which an agent couldn't answer three questions about protein-RNA complexes
through the MCP server, and downloaded files instead: base stacking in every NMR model, shift
perturbations on binding, and the restraints that are protein-RNA hydrogen bonds.

- [x] `nucleic_chains`, `base_stacking`, `nucleic_hbonds` (every model). Compared with a prototype on
      the raw files of 12 complexes: the same stacks (2ERR: Phe160 on G202 in 30 of 30 models).
      0.2 to 1.2 s per NMR entry.
- [x] Entries with nucleic acid and no protein are processed (811 were skipped in release
      20261221T181429Z): `structure.check_chains`; `entries.n_nucleic_chains`. They have rows in the nucleic
      acid tables, `metal_coordination` (the metals now in the nucleic acid's assembly), `covalent_links` and
      the restraint tables; the tables about protein chains stay protein-only. Reduce runs on them as on
      the others (untested here), for the restraints of entries deposited without hydrogens. Skipped still:
      no protein or nucleic acid, and Cα-only or phosphorus-only traces.
- [x] `compare_shifts` (MCP, `tools/compare.py`): one molecule's shifts in two entries, free and bound,
      aligned by sequence, protein or nucleic acid; csp with and without the median offset; warnings for an
      offset, copied values, other conditions, referencing. Checked on real entries: 19777/19776 (an offset
      of dN -0.63, dH +0.107 ppm between the lists), 17272/17273 (the "bound" H and N are all copies of the
      free ones) and HIV TAR RNA, 30788/17408. Only 22 of 99 protein-RNA complex entries have another entry
      with an identical protein sequence, so most complexes have no free form to compare with.
- [x] BMRB's RNA and DNA shifts (`stages/nucleic_shifts.py`, a release step): `bmrb_nucleic_shifts`,
      `bmrb_nucleic_residue_map` and the view `bmrb_nucleic_shifts_mapped`. Not in `bmrb_shifts`, whose
      consumers (PANAV, RCI, random coil, statistics) are for proteins. The match has to cover 80 % of the
      shorter sequence (our choice; the protein rule's ten identical residues would lose the short RNAs).
      Tested with a fixture, and the map on the RNAs of 13 real complexes (12 mapped right, 5-mers
      included; the BMRB entry of the other has no RNA entity). Not yet run on BMRB's whole database.
- [x] Descriptions: the nucleic acid tables in the MCP server's instructions and tool description, and how to
      find hydrogen bond restraints by their atoms instead of the list's label (README, NMR restraints).
      Checked on release 20261221T181429Z: about 240 protein-RNA/DNA ones in some 30 structures. Ambiguous docking
      restraints (2MRU, 7ACS, 6TPH, 2C06, 2MNA) look the same row by row, so the rule is over whole restraints.
- [x] Original `.mr` files (user, 2026-12-23): `reboxitory convert-mr` (`mr_convert.py`, `mr_worker.py`),
      with `wwpdb.utils.nmr`, the parser behind github.com/yokochi47/bmrb-extract. A third source for
      `stages/restraints.py`, after `nmr_data` and `nmr_restraints_v2`, and two tables about the
      conversion (`stages/mr_conversions.py`). Tests, results, the parser's known problems and how to
      update it: **MR_CONVERSION.md**. What else was looked at for the 48 of 97 NMR protein-RNA
      structures (with an exact BMRB link) that have no distance lists: wwPDB validation reports have
      no restraint section for any of them; BMRB's FTP copies have none; the NMR Restraints Grid
      (wattos) has a converted block for one (2MKK).
- [x] First run of `convert-mr` on the server (2026-12-23): 636 entries gained restraints. Results in
      MR_CONVERSION.md.
- [x] Second run (2026-12-23, release 20261223T214538Z), for the 244 entries that wwPDB has a file for, though
      with no restraints in it: 118 of them gained restraints, and 5OEO.
- [ ] Third run, of 83 files: the parser's result can depend on Python's hash seed, and 2B6G came out with 35
      restraints instead of 2,134. The seed is fixed now, and others are tried when most of a file is lost.
- [ ] Ask the parser's author whether wwPDB is about to release these files, and report the problems in
      MR_CONVERSION.md, first RNA `H2''`.
- [ ] `torsion_restraints` from wwPDB's own `nmr_data` files have AMBER's automatic chirality restraints
      among them (2M8D 259 of 351, 6SNJ 454 of 779, 4BS2 510 of 686). Only described for now, with the
      condition that leaves them out: dropping or marking them in the stage has every entry
      processed again, so do it with the next change that does.
- [ ] Ligands and water in `base_stacking` and `nucleic_hbonds` (riboswitches): not included.

## The questions

What each needs, by workstream. "Merged?" means answerable with what is merged into the `geometry`
branch (none of it deployed yet, and nothing yet run with Reduce or at full scale).

| # | Question (short) | Needs | Merged? |
|---|---|---|---|
| 1 | Amide N-H positioned for N-H…π; how many with unusual HN shifts | `contacts` + F | yes |
| 2 | Tyr/Phe in slow exchange; by 10 °C temperature bins | `aromatic_ring_flip_stats` | yes (bins from 0 °C since 2026-12-21) |
| 3 | Surface-exposed aromatic rings | `residues.rsa_*` | yes |
| 4 | NMR structures with X-ray counterparts; backbone RMSD | A (clusters) + G | yes (`structure_pairs`) |
| 5 | BMRB entries with many residues near random coil (IDPs/IDRs) | F | yes |
| 6 | Free Cys; exposed; metal-bound; Cβ/Hβ shifts | B + C + D + F | yes |
| 7 | Proteins with ≤5 Tyr; surface vs buried | `entities`, `residues` + A (clusters, to count proteins) | yes |
| 8 | Val/Leu/Ile methyls exposed; methyls with no other side-chain proton within 5 Å | D | yes (model 1) |
| 9 | Residue clusters like DHFR's active site | RCSB structure motif search (J points there) | redirect |
| 10 | Thr/Ser/Tyr OH: H-bonds, OH-π, water, metals; vs CB/HB shifts | B + C + F | yes (ligand rings not perceived) |
| 11 | Arg/Lys salt bridges; buried and unpaired; shifts | C + F | yes |
| 12 | Asn/Gln NH2: exposure, H-bonds; vs CH2/NH2 shifts and NH2 proton differences | C + D + F | yes |
| 13 | Glu/Asp buried H-bonds and salt bridges; shifts | C + F | yes |
| 14 | Atoms with ring-current shift > X ppm vs their shifts | E + F | yes (`proton_shift_terms`) |
| 15 | Side-chain order parameters | G (ensemble S²), F (shift-based), BMRB's measured S² | yes (`bond_order`: ensemble S² of N-H, CA-HA, CA-CB, methyl axes; `bmrb_order_parameters`: measured, joined on `vector`) |
| 16 | Buried side chains by rotamer; shifts and intra-residue NOEs per rotamer | D + F + H | yes (rotamers in `sidechains`, shifts, intra-residue restraints in `distance_restraints`) |
| 17 | Shifts with random-coil, neighbour and secondary-structure effects removed; the rest from ring currents, H-bonds, electrostatics | E + F | yes (random coil, ring currents, C-H field; N-H field needs a coefficient) |
| 18 | His protonation vs shifts; consistent across models; metal sites | B + C + I + F | yes |
| 19 | Bases stacked on side chains or other bases, in how many NMR models | L | yes (`base_stacking`; next ingest) |
| 20 | Protein-RNA hydrogen bonds in the models (and base pairs, RNA-only structures included) | L | yes (`nucleic_hbonds`; next ingest) |
| 21 | Shift perturbations on complex formation | `compare_shifts` | yes, where the free form is in BMRB |
| 22 | Restraints that are protein-RNA hydrogen bonds | `distance_restraints` | yes, for entries with a parsed restraint file |
| R | Ring flips in slow exchange explained by ring currents? | `ring_protons` + E (calibrations) + F | yes (`proton_shift_terms`, three calibrations) |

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
- 2026-12-10 (user): Include what the archive's files carry unless it costs much, to allow broad
  queries: torsion-angle and RDC restraints are added. The original-format `.mr` files (~980
  entries with nothing else) are not processed (changed 2026-12-23, below).
- 2026-12-10 (user), answers to the open science questions (two rounds the same day).
  - (E) Field coefficients: use Buckingham 1960 and Musher 1962 (J. Chem. Phys. 37:34, "estimates
    for k1 and k2"). Read and stored 2026-12-10 (Open questions (E)).
  - (E) Case 1995 stays the default ring-current calibration.
  - (E) Metals, ligands and non-standard residues get their nominal formal charges (the CCD's
    per-atom formal charge; MSE, SEP etc. the parent residue's charges plus the formal charge of
    the added group). Water is left out unless its hydrogens are in the file.
  - (B+C) Assembly: the caller decides. Prefer false positives to false negatives: compute every
    assembly that lists the chain, tagged with assembly_id, for the client to filter. Crystal
    lattice contacts that are in no assembly are not included.
  - (B+C) Ligand rings: keep the architecture (geometric factors stored, ppm at query time) and use
    MOLMOL's model. Rings with no published intensity get 1 (six-membered), 5/6 (five) or 7/6
    (seven), and the docs say this is an approximation. MOLMOL's `setup/RingShift` (read from its
    SourceForge git, branch Unix, 2026-12-10) is Case 1995: Haigh-Mallion with B = 5.4548e-6 Å,
    Phe 1.46, Tyr 1.24, His 1.35, Trp-5 1.32, Trp-6 1.24, field A = -2.69e-12 esu, the same as
    our case1995 rows, plus Johnson-Bovey and nucleic-acid ring intensities (GUA, ADE, CYT, THY,
    URA; field A -3.11/-2.98e-12), checked against Case 1995 Table 3 on 2026-12-10 (Open questions). MOLMOL lists every
    contribution to a shift, so (user) store the own residue's ring and field contributions
    separately: the default leaves them out, and adding them back gives MOLMOL's total (MOLMOL
    keeps an HN's own ring and, for the field, an HN's own residue). MOLMOL's licence forbids reusing its source, so the method is
    reimplemented from the paper, as now.
  - (C) C-H…π: Brandl et al. 2001 (J. Mol. Biol. 307:357-377), read in full 2026-12-10. Its
    Methods (p. 374) add: π-acceptors also include the Asn/Gln amide, Asp/Glu carboxylate and Arg
    guanidinium groups (no main-chain amides or C-termini). The hydrogen projected onto the
    π-plane is within 1.2 Å of the centre (Phe, Tyr, Trp six-ring, Arg) or 1.0 Å (His, Trp
    five-ring, amide, carboxylate). Every atom has occupancy 1.0 and B < 80 Å². Hydrogens come
    from HGEN at C-H 1.00 Å, and of alternates only the higher-occupancy one is kept. Open choices:
    which atoms define the amide, carboxylate and guanidinium planes (the paper doesn't say), and
    whether the occupancy/B rule filters rows or is stored as columns.
  - (G) S²: store both, with self-pairs (Lange) as the default and without.
  - (G) NMR vs X-ray: 95 % identity is fine. Partners: the best-resolution entry per
    non-NMR method (X-ray, EM, ...), plus every entry sharing a BMRB entry. Chains: "related by
    rotation or translation" means crystallographic symmetry copies, which aren't in the deposited
    coordinates; exactly two deposited copies (a dimer without crystallographic symmetry): both,
    otherwise one. NMR-NMR pairs are added: every model on every model, mean/min/max stored. Done
    in structure_pairs (G). Add Wishart's RCI (Berjanskii & Wishart 2005), run on
    the BMRB shifts, as another per-residue flexibility estimate. The user's copy is in
    /projects/BMRB/software/rci/ (see G).
  - (H) Expand all pseudo-atoms. Keep Reduce's hydrogens for entries deposited without them.
    Done: the expansion now follows Markley 1998 Table 1 (H, Expansion rule).
  - (F) Offer Schwarzinger 2001 and POTENCI random-coil sets as options.
  - (F) Flag doubtful shift referencing; don't exclude. Convert pH/pD/pH* with a formula, after
    checking the sample's solvent. Formula (user: pick between Glasoe & Long 1960 and Krężel & Bal
    2004; picked 2026-12-10): Krężel & Bal, because it gives what a comparison with H2O samples
    needs, the H2O-equivalent pH (protonation states), where Glasoe & Long give pD. Its abstract
    (J Inorg Biochem 98:161-166, PMID 14659645, read 2026-12-10): "A linear correlation between
    pH-meter readings in equivalent D2O and H2O solutions ... pKH = 0.929 pKH* + 0.42". So a pH*
    reading becomes 0.929 · pH* + 0.42. A value recorded as pD has Glasoe & Long's pD = pH* +
    0.40 undone first (checked against the paper 2026-12-10: Eq. 1, 25 °C, the same 0.40 with four
    glass electrodes in acid and base), then the same conversion. Label rules: pD if Type or Val_units says pD, pH* if either says pH*, and "pH" in a
    sample whose solvent is all D2O is taken as pH* (flagged as assumed). BMRB, 2026-12-10:
    16,624 rows pH/pH, ~350 with pH* in Type or units, ~165 with pD. Documented to endpoint users.
    Done (2026-12-10): bmrb_shift_lists.ph is the H2O equivalent, with
    ph_deposited(_type/_units), ph_scale(_assumed), ph_conversion, solvent_systems,
    solvent_source, d2o_only; table ph_conversions holds the constants and citations (pD by
    Glasoe & Long then Krężel & Bal since 2026-12-10). The API's own
    MCP tools (server/.../mcp/semantics.py) still report pH as deposited: bring them in step?
  - (F) Load BMRB's measured order parameters.
- 2026-12-09 (user): Reduce gets the metals, waters (and, by extension, ligands: heme irons) as
  context. NMR restraint distances are stored for every model. The server's wwPDB mirror should
  include `divided/nmr_data` and `divided/nmr_restraints_v2`. Group exposure/surroundings (D) for
  model 1 only, for now. The ff14SB charges (OpenMM's MIT-licensed XML, from AmberTools) may be kept
  in this GPL-3 repository with attribution.
- Earlier (Reboxitory): Reduce adds hydrogens; exact BMRB links by default, author links on
  request; no BLAST links; slow exchange is defined by the caller's parameters.
- 2026-12-23 (user): RNA-only structures are to be included; parsing the original `.mr` files stays
  deferred. (L) Nucleic acid chains get tables of their own rather than rows in `chains`, `entities`
  and `interactions`, whose counts and descriptions are about protein chains.
- 2026-12-23 (user), later the same day: build the conversion of the original `.mr` files, with notes
  that allow following up when bmrb-extract (its parser, `wwpdb.utils.nmr`) is updated: MR_CONVERSION.md.
- 2026-12-23 (L): It is a step of its own (`convert-mr`) with an image of its own, because the parser
  is heavy, slow and can fail; the ingest only reads its files. What the models don't satisfy is left
  out rather than flagged in the restraint tables, as it is mostly on the wrong residues, and
  `mr_conversion_groups` says what was left out. `restraints.PARAMETERS` keeps its old list of
  sources, so that adding this one doesn't have every entry processed again.
- 2026-12-23 (L): The nucleic acid tables use the deposited heavy atoms in every model, not Reduce's
  flipped ones, so that a flip decided model by model doesn't look like a contact that comes and goes.

## Open questions

Answered by the user on 2026-12-10: see Decisions. Every paper asked for is in hand (repository
root, not committed, named by DOI with | for /): Schwarzinger et al. 2001 (ja003760i.pdf), Nielsen
& Mulder 2018 POTENCI (nielsen2018.pdf), Kotowycz & Schaefer 1967, Buckingham 1960, Musher 1961 and
1962, Markley et al. 1998 (both printings), Glasoe & Long 1960, Case 1995. Read 2026-12-10 and
used: Buckingham, Musher 1962, Kotowycz & Schaefer (E fields), Markley (H pseudo-atoms), Glasoe &
Long (F pD), Case 1995's nucleic-acid intensities, which match MOLMOL's file exactly (Table 3,
"This paper": Haigh-Mallion Gua-5 1.00, Gua-6 0.51, Ade-5 1.14, Ade-6 0.90, Cyt 0.37, Thy 0.35,
Ura 0.30, A -3.11e-12; Johnson-Bovey 0.81, 0.49, 0.95, 0.83, 0.31, 0.28, 0.24, A -2.98e-12), for
the nucleic-acid/ligand ring work (stored 2026-12-21). Added 2026-12-21 and used the same day:
Schwarzinger et al. 2000 (10.1023|A:1008386816521.pdf; random coil), Brandl et al. 2001
(10.1006|jmbi.2000.4473.pdf; C-H...pi) and Cross & Wright 1985 (10.1016|0022-2364(85)90346-4.pdf;
heme ring current).

- (E) `proton_terms` for the whole PDB is ~10^9 rows (~45 GB Parquet, ~20 CPU-hours). If too much,
  cap the models of large ensembles first.
- (E, done at merge) Views are no longer counted at release time (`counts` leaves them out).

- (G) `backbone` for every residue of the PDB is ~4.5 GB per release: keep it all, CA only, or only
  clusters with an NMR entry?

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
- Rotamer naming: settled for now as p/t/m chi bins (D, merged). A named library (MolProbity's
  contours, licence unclear) only if the user asks later.
