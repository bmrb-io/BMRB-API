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
| B | Non-polymer atoms and recorded links | `geometry-bc-interactions` | in progress |
| C | Interactions | `geometry-bc-interactions` | in progress |
| D | Side-chain groups, chi angles, rotamers | `geometry-di-sidechains` | in progress |
| E | Shift terms per proton, calibrations | `geometry-e-shift-terms` | paused: designed, sources checked |
| F | BMRB shifts in the geometry database, reference shifts | `geometry-f-shifts` | done, merged (not yet run against production Postgres) |
| G | Ensembles, cross-entry comparisons | `geometry-g-ensembles` | paused: designed |
| H | NMR restraints | `geometry-h-restraints` | paused: data surveyed, designed |
| I | Deposited protonation states | `geometry-di-sidechains` | in progress |
| J | MCP and `/beta` REST endpoints, documentation | `geometry-j-beta-api` | done, merged |
| K | Integration, deployment, first full ingest | `geometry` | in progress: A, F, J merged |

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

**Status:** paused at a checkpoint (2026-12-09), branch `geometry-e-shift-terms`. Sources checked
and design decided (below); **no code written yet**: `stages/proton_terms.py` and
`stages/calibrations.py` are still the stubs (ENABLED = False). `ring_protons` (aromatic protons,
every model, Haigh-Mallion factors by ring type, chain and assembly scopes) is live.
**Serves:** 14, 17, and the ring-current question below.

- [ ] Ring-current factors for every proton (HN, HA, side chains, methyls), not only aromatic ones.
- [ ] Electric field along each X-H bond (Buckingham) from published partial charges (a force
      field whose terms allow redistribution; record which).
- [ ] Hydrogen-bond geometry terms for amide and other protons (from C's criteria, or computed
      here).
- [~] Decide the volume: decided (see below); still to measure rows and seconds per entry.
- [~] `ring_current_calibrations` (and electric-field coefficients): sources found and read
      (below); table not written yet.
- [ ] SQL recipe (g columns + calibration row -> predicted shift) in the module docstring.
- [ ] Tests: `tests/test_proton_terms.py`, `tests/test_calibrations.py`; then ENABLED = True.

### Resume here (next steps, in order)

1. `reboxitory/data/ff14sb_charges.json`: generate it from OpenMM's
   `wrappers/python/openmm/app/data/amber14/protein.ff14SB.xml` (raw.githubusercontent.com,
   openmm/master): per residue template {atom: charge} and {hydrogen: bonded heavy atom} (from the
   `<Bond>` records), for the 20 standard residues plus HID/HIE/HIP, CYX, and the N-/C-terminal
   templates (NXXX, CXXX). Put a header in the JSON: source URL, the XML's `<Info>` (generated
   2018-03-02 from AmberTools 17.6 `leaprc.protein.ff14SB`), its `<Reference>` (Maier et al. 2015
   J. Chem. Theory Comput. 11:3696-3713, as the XML states), and the licence note below. Check that
   pyproject.toml ships `reboxitory/data/*` as package data.
2. `stages/proton_terms.py` `run(data)`, per model (data.model_chains(m)), per assembly context
   (structure.build_contexts, as `_ring_protons` does):
   - protons: with Reduce, every atom whose name starts with "H" in `residue.atoms`, its heavy
     atom = the nearest non-H atom of the residue within 1.3 Å; built (`data.built`), only
     `structure.residue_donors(residue, True)` (N-H) and `structure.ring_hydrogens(residue, True)`
     (aromatic C-H): reuse them, don't re-place hydrogens.
   - ring currents: same loop as `structure._ring_protons` but for all protons, with
     `hydrogens.haigh_mallion_g` (don't duplicate the maths); own residue's rings excluded; sums by
     ring type in "chain" and "assembly" scopes; `n_rings`, `d_nearest_ring`. A test must check
     that aromatic protons get exactly ring_protons' values.
   - electric field at H from point charges (vacuum, no dielectric) of every protein atom of every
     chain copy in the assembly within 15 Å of the proton (filter far copies with a KD-tree, as
     `assembly_atom_sasa` does), excluding the proton's own residue (same copy). Store
     `e_bond` = E·unit(H−X) from all residues except i±1 (same copy, covalent neighbours via
     residue.previous/next), `e_bond_neighbors` = the same from residues i−1 and i+1, and `e_sq` =
     |E|² of the non-neighbour field. Units: esu (statvolt/cm; 1 e/Å² = 4.80320e6 statvolt/cm, from
     e = 4.80320e-10 esu, 1 Å = 1e-8 cm), so a Buckingham coefficient applies directly:
     δ(ppm) = 1e6 · A · e_bond. Vectorize: chunk protons (~2000), `query_ball_point`, concatenate
     pairs, `np.add.at`.
   - charges per residue: template by name; His by Reduce's hydrogens (HD1 and HE2: HIP; HD1: HID;
     HE2: HIE; built: HIE, AMBER's default for HIS); Cys: CYX if SG within 2.5 Å of another SG,
     else CYS; N-terminal template if label_seq_id == 1 and no previous residue; C-terminal if OXT
     is present or label_seq_id == the entity's length (`data.structure.get_entity(...)`); Asp/Glu
     charged, Lys/Arg charged. **A template hydrogen that isn't in the structure gives its charge to
     its heavy atom** (so built mode is united-atom; residue net charge kept). Non-standard
     residues, nucleic acids, ligands, ions and water carry no charge (document as a caveat; B's
     hetero atoms could be added later).
   - H-bond: acceptors = oxygen atoms of protein residues in all copies (base atom for the angle at
     the acceptor: O/OXT->C, OD1/OD2->CG, OE1/OE2->CD, OG/OG1->CB, OH->CZ), own residue (same copy)
     excluded; keep the nearest with H···A ≤ 3.5 Å and X-H···A ≥ 90°. Columns `hb_acceptor`
     ("asym:seq:atom:operator"), `hb_seq_sep` (null across copies), `hb_interchain`, `d_hb`,
     `angle_xha`, `angle_hab`. (C's interactions stage will have the full H-bond list; this is the
     per-proton summary.)
   - methyls and NH3+ (Lys HZ1-3, N-terminal H1-H3): one row per proton (BMRB lists HB1, HB2, HB3
     each, with one value: checked on entry 15000 with get_shift_records), each row carrying the
     average over the group's three protons (ring currents and fields are linear, so the average is
     the fast-rotation value); H-bond columns from the group's closest proton; flag
     `group_averaged`. Keep one row per group with `WHERE NOT group_averaged OR atom LIKE '%1'`.
   - `proton_kind`: "amide" (backbone H), "alpha" (HA, HA2, HA3), "sidechain" (everything else);
     calibrations are keyed on it.
   - Columns not stored, to save volume: H coordinates (ring_protons has them for aromatic H).
3. Volume, decided: every proton of every protein residue, **model 1 for every entry and every
   model of multi-model entries** (as ring_protons; NMR questions are ensemble questions). Expected
   ~10^9 rows at full scale with Reduce (about 8 H per residue × ~10^8 residues for model 1, plus
   ~3×10^8 for NMR ensembles). Measure rows and seconds per entry on 1L2Y/1UBQ/4HHB (built) and
   extrapolate; if too large, add a PARAMETER capping models.
4. `stages/calibrations.py`: two tables, `ring_current_calibrations` (calibration, proton_kind,
   ring_name, intensity, b, b_units, sign, citation, source, verification, notes) and
   `electric_field_calibrations` (calibration, proton_kind, a, b_sq, units, sign convention,
   citation, source, notes), rows expanded for each proton_kind so the join is
   `c.proton_kind = p.proton_kind`. Sign: with this database's g (positive over a ring face),
   δ_rc(ppm) = −b · Σ intensity(type) · g_type (`sign` = −1), shielding over the face.
5. Tests, the SQL recipe in the module docstring, ENABLED = True, this section, final report.

### Sources checked (2026-12-09), with exact locations

Downloads are in the session scratchpad (`e-shift-terms/dl`, `e-shift-terms/txt`), which won't survive;
re-fetch from these URLs.

- **SHIFTX** (Neal, Nip, Zhang & Wishart 2003, J. Biomol. NMR 26:215-240, per its README), as
  shipped in SHIFTX2 v1.13 (http://www.shiftx2.ca/download/shiftx2-v113-linux-20180808.tgz),
  `shiftx2-linux/modules/shiftx/`:
  - `Rings.c` intensities: line 89 PHE 1.05, line 91 TYR 0.92, line 120 TRP 6-ring 1.04, line 145
    TRP 5-ring 0.90, line 172 HIS 0.43.
  - `rings.h` lines 27-29: `HNRC 7.058954` (amide H), `HARC 5.13048` (HA), `HSRC 5.13048` (other H);
    units ppm·Å (G in Å^-1).
  - Sign: `pairwise_gfactor` (Rings.c) gives s = +1 when (ri−po)×(rj−po)·n < 0, with
    n = (r1−r0)×(r_last−r0) (the ring's counterclockwise normal), so SHIFTX's G is negative over a
    ring face, i.e. G_shiftx = −g here; shift = rc_factor·I·G_shiftx = −B·I·g. Upfield over the
    face, as expected.
  - Quirks to record in notes: `RingCurrent` multiplies a negative total by 1.1 (`overall *= 1.1`);
    it includes the residue's own rings ("Self-interaction is included"); ring_protons and
    proton_terms exclude them.
  - Electric field, `Es.c`: comment cites Buckingham (1960) Can. J. Chem. 38:300-307 as
    "sigma = 2E-12 * Ez - 1.0E-18 * E^2" (esu), but the code uses `EPSILON -1.0E-12` and returns
    `-(EPSILON)*q*dot(u,v)*1.0E+22/d`, i.e. shift(ppm) = +1e6 · 1.0e-12 · E_z with E_z along X→H
    in statvolt/cm (u = unit(H−X), v = unit(H−charge); `diff(a,b)` = a−b, Vector.c line 34), linear
    term only, no E². Charges are crude (C 0.9612e-10, O −1.39374e-10, N −0.7209e-10 esu, i.e.
    about +0.20, −0.29, −0.15 e; backbone C/O/N and side-chain OD*/OE*), only atoms within 3 Å
    (`d > 9.0` returns 0), residues i±1 excluded, and for HN the oxygens are skipped (`if( !oxy )`).
    So SHIFTX's coefficient goes with its own charges, not ff14SB's: say so in the notes.
    The comment's 2E-12 and the E² coefficient have an ambiguous sign convention: leave them out
    unless checked against Buckingham 1960 itself.
- **Christensen (2010), MSc thesis, University of Copenhagen, arXiv:1508.00808**, Table 11 (PDF
  p. 55, "Page 54 of 98"), Haigh-Mallion columns (intensity; B):
  SHIFTX: PHE 1.05, TYR 0.92, HIS 0.43, TRP5 0.90, TRP6 1.04, B 5.13 ppm Å (matches the SHIFTX code,
  a check on the thesis's transcription);
  SHIFTS: PHE 1.00, TYR 0.84, HIS 0.90, TRP5 1.04, TRP6 1.02, B 5.455 ppm Å;
  Case (DFT, methane probe; Case 1995 J. Biomol. NMR 6:341): PHE 1.46, TYR 1.24, HIS 1.35 (HIS+ 1.35),
  TRP5 1.32, TRP6 1.24, B 5.455 ppm Å;
  This work (DFT, N-methylacetamide amide-H probe): PHE 1.18, TYR 0.93, HIS 1.22 (HIS+ 1.26),
  TRP5 0.97, TRP6 1.18, B 5.455 ppm Å.
  Section 5.1 (p. 37) gives Δδ_RC = i·B·G. These are **secondary** for SHIFTS and Case 1995:
  store them with verification = "secondary (Christensen 2010, Table 11)", not "checked against
  the publication". The paper (Christensen, Sauer & Jensen 2011, J. Chem. Theory Comput. 7:2078)
  wasn't read.
- Case 1995 (doi:10.1007/BF00197633) is paywalled: only the abstract was read.
- Not usable: PLUMED's CS2Backbone (CamShift) uses per-atom fitted ring coefficients, not
  Haigh-Mallion intensities; ProCS/ProCS15 use the point-dipole model (B = 30.42 ppm Å^-3), not
  Haigh-Mallion; SPARTA+ ships binaries only; Sahakyan & Vendruscolo 2013 is about RNA.
- **Charges: AMBER ff14SB** via OpenMM's `protein.ff14SB.xml` (above). Licence: OpenMM's
  `docs-source/licenses/Licenses.txt` puts its API and Python layer under MIT, but doesn't name
  the force-field data files; the XML was converted from AmberTools 17.6, which ambermd.org
  describes as "mostly released under the GNU General Public License (GPL)" (conda-forge lists
  GPL-3.0-or-later AND LGPL-3.0-or-later AND BSD-3-Clause AND MIT). A question for the PI (below):
  whether a JSON of these charges may live in this repository. ff14SB's charges come from ff94
  (Cornell et al. 1995), not checked this session: cite only Maier et al. 2015 as the XML does.

### Open questions (E)

- Licence of the ff14SB charges for redistribution (OpenMM MIT layer over AmberTools GPL data).
- Which ring-current calibration is the default: SHIFTX (code-checked) or Case 1995 / SHIFTS
  (secondary, from the thesis table) until someone reads Case 1995's table.
- Buckingham coefficients: only SHIFTX's linear 1.0e-12 (with its own crude charges) is verified;
  a verified A and B for C-H and N-H bonds needs Buckingham 1960 or a Case paper (Ösapay & Case
  1991; Sitkoff & Case 1997/1998).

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
- [ ] More random-coil tables (Schwarzinger 2001, POTENCI) if wanted: the tables carry a `source`
      column, and `shift_random_coil` would need one row per source or a choice.
- [ ] Chemical shift referencing (Chem_shift_reference: DSS/TSP, indirect ratios) per list, if
      queries need to exclude badly referenced lists; pD/pH* sample conditions (only "pH" is read,
      as in the MCP tools).
- [ ] J: describe the new tables in the MCP `query_structure_geometry` description and the
      `/v1/tables` notes (`api/app.py`, not changed here).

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
