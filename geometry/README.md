# Structure geometry (Reboxitory)

Part of the BMRB API: the structure tools of its MCP server and the `/beta` structure endpoints
are answered from here. It runs as its own containers (`geometry`, `geometry-ingest`) in the BMRB
API's compose file, `../server/docker-compose.yml`, and is kept apart from the API's code: the
Python package is still `reboxitory`. Work in progress and planned work: [TODO.md](TODO.md).

Geometric surveys of the PDB. Each structure is processed once into tables, and questions become
queries over those tables:

- **residues**: DSSP secondary structure, φ/ψ, and solvent accessibility both in the chain alone
  and in the biological assembly (absolute, and relative to the Tien et al. 2013 maxima)
- **rings**: every aromatic ring (Phe, Tyr, His, and Trp as its 5- and 6-membered rings), with
  centroid, normal and planarity
- **donors**: every N–H: backbone amides, and the side-chain N–H of Trp, His, Asn, Gln, Arg and
  Lys, with hydrogens from Reduce
- **ring_protons**: every aromatic C–H proton of every model (NMR ensembles too), with the
  Haigh–Mallion ring-current geometric factor from the other rings, summed by ring type
- **proton_terms**: every hydrogen of every protein residue in every model, with the same
  ring-current factors, the electric field along its X–H bond and its nearest hydrogen-bond
  acceptor; **ring_current_calibrations** and **electric_field_calibrations** hold published
  constants that turn them into ppm (the views **proton_shift_terms** and **proton_field_shifts**
  apply them)
- **contacts**: every N–H/ring pair with H within 6 Å of the ring centroid in the biological
  assembly, with the distances and angles already measured. A hydrogen bond criterion is a
  `WHERE` clause.

- **distance_restraints**: every atom pair of every distance restraint (NOEs, hydrogen bonds)
  deposited with an NMR entry, mapped to the structure's atoms, with the distance in every model;
  **torsion_restraints** (dihedral restraints, with the angle and its violation in every model) and
  **rdc_restraints** (residual dipolar couplings, with the coupled atoms' vector in every model);
  **restraint_lists** describes each list (see [NMR restraints](#nmr-restraints))

There are also **entries**, **entities** (full sequences), **chains** and **chain_sets**, the last
listing which chains belong to a set such as PISCES; **entity_clusters** puts each protein entity
in the RCSB's sequence clusters (see [Sets](#sets)). With BMRB links, **bmrb_links**,
**bmrb_entity_map** and **bmrb_residue_map** say which PDB residue each BMRB residue is (see
[BMRB entries](#bmrb-entries)). `GET /v1/tables` describes every column.

For example, "how many amide hydrogens are close enough to an aromatic ring to form a hydrogen
bond" is `POST /v1/stats/nh-pi`, and "how many aromatic residues are on protein surfaces" is
`POST /v1/stats/exposure`. Both take tunable criteria, and `POST /v1/sql` answers anything else.

## Running it

From `../server` (the BMRB API's compose file):

```sh
cp .env.example .env                     # set PDB_ARCHIVE, GEOMETRY_DATA_DIR, GEOMETRY_PISCES_DIR
docker compose up --build -d             # the API, and the geometry service on 127.0.0.1:8100/docs
docker compose run --rm geometry-ingest  # process entries and build a release
```

The ingest reads `pub/pdb/data/structures/divided/mmCIF/` and
`pub/pdb/data/monomers/components.cif.gz` from the archive, which is mounted read-only and never
written to, and the NMR restraint files from `pub/pdb/data/structures/divided/nmr_data/` and
`pub/pdb/data/structures/divided/nmr_restraints_v2/` (see [NMR restraints](#nmr-restraints)). It
needs nothing beyond the standard wwPDB tree except the PISCES list and the RCSB's sequence
clusters. The mirror must include those four paths. For example, with the RCSB PDB's rsync server
as wwPDB's template script gives it (`https://files.wwpdb.org/pub/pdb/software/rsyncPDB.sh`:
`rsync.wwpdb.org::ftp`, port 33444, whose root is `/pub/pdb`; PDBe and PDBj have their own):

```sh
for d in mmCIF nmr_data nmr_restraints_v2; do
  rsync -rlpt -z --delete --port=33444 rsync.wwpdb.org::ftp/data/structures/divided/$d/ \
        /archive/pub/pdb/data/structures/divided/$d/
done
rsync -lpt -z --port=33444 rsync.wwpdb.org::ftp/data/monomers/components.cif.gz /archive/pub/pdb/data/monomers/
```

`nmr_data` is about 0.7 GB (NMR-STAR and NEF files of about 4,700 entries) and `nmr_restraints_v2`
about 0.5 GB (about 9,900 entries). Without them, the restraint tables are empty.
`REBOXITORY_NMR_DATA` and `REBOXITORY_NMR_RESTRAINTS_V2` point elsewhere if they are not beside
`divided/mmCIF` (an absolute path, or one relative to `PDB_ARCHIVE`).

PISCES lists are downloaded into `PISCES_DIR`, the only place anything downloaded is written.
`--pisces latest` (the default) looks up the newest list on the PISCES site. If that list is
already in `PISCES_DIR` it is reused, otherwise it is downloaded there. If the site can't be
reached, the newest list already in `PISCES_DIR` is used instead. To run with no network access,
put a list in `PISCES_DIR` yourself and pass it with `--pisces /pisces/<file>`.

The RCSB's sequence clusters (seven files, about 6.6 MB each gzipped) go into
`PISCES_DIR/rcsb-clusters/`, named by the date the RCSB last changed them: a copy of that date
already there is reused, and if the download fails the newest copy there is used. The three
newest copies of each are kept.

The current PISCES list (≤25 %
identity, ≤2.0 Å, X-ray; about 9,200 chains) should take roughly half an hour on 10 cores (300
entries took a minute), most of it in DSSP. The first run
also decompresses the Chemical Component Dictionary (about 500 MB) into `data/cache/`, which
DSSP needs.

Run the same command weekly, after the archive updates. Entries whose files haven't changed are
reused from `data/work/`, so only new and updated entries are processed. Each run builds a new
release in `data/releases/<timestamp>/` and then switches `data/releases/current` to it. The API
picks up the new release within seconds, with no restart; queries already running finish on the
old one. The last three releases are kept. The work cache is kept per pipeline version
(`data/work/v<N>/`): a new version processes every entry again, and once it has built a release the
caches of earlier versions are removed.

Other ingest options (`docker compose run --rm geometry-ingest reboxitory ingest --help`):

```sh
# a specific PISCES list: a file (PISCES_DIR is /pisces in the container), or a URL, which is
#  downloaded into PISCES_DIR
reboxitory ingest --pisces /pisces/cullpdb_pc30.0_res0.0-2.5_...
# a different precompiled PISCES list, chosen by name prefix
reboxitory ingest --pisces latest --pisces-pattern cullpdb_pc50.0_res0.0-2.5_len40-10000_R0.3_Xray+EM
# extra sets: PDB IDs, one per line, optionally with an author chain ("1D3Z" or "1D3Z A")
reboxitory ingest --pisces latest --ids nmr=/data/nmr_pdb_ids.txt
# the PDB entries linked to BMRB entries, and the residue maps (see below)
reboxitory ingest --pisces latest --bmrb postgres
# the same links from the copy an earlier release saved (offline)
reboxitory ingest --pisces latest --bmrb /data/releases/current/sets/bmrb-links.json
# the whole PDB: every entry of the divided mmCIF directory (the PISCES set and the BMRB links
#  are still made, as without --all)
reboxitory ingest --all
# try it out
reboxitory ingest --limit 50
```

With `--all`, entries without protein are recorded as `skipped`. An entry that has left the
archive (obsolete) gets no rows, even if it is still listed in a set: every run looks each entry up
in the archive again. An entry too large for Reduce (more chains than PDB format can name, or
longer than `REBOXITORY_REDUCE_TIMEOUT`) gets hydrogens placed without it: `entries.hydrogens` is
`built` and `entries.error` says why. If a worker process dies (out of memory, say), the entries
it may have been processing are run again one at a time, and the one that kills its worker again
fails with that error; the run goes on.

### Sets

The statistics endpoints count chains in one set at a time (`scope.set_name`, default `pisces`;
`null` for every processed chain). `chain_sets` holds every set:

- `pisces`: the PISCES list (X-ray, ≤2.0 Å, ≤25 % identity by default; `--pisces`).
- `bmrb`: the protein chains of the PDB entities that BMRB entities map to (`--bmrb`; below).
- `cluster95` and `cluster30`: one representative chain per RCSB sequence cluster at 95 % and
  30 % identity, among the chains of the release (with `--all`, the whole PDB). Unlike PISCES,
  they include NMR and EM structures. The representative is chosen by method (X-ray, then EM,
  then NMR, then anything else), then resolution (best first), then modeled residues (most
  first), then PDB ID and `label_asym_id`.
- any set given with `--ids NAME=FILE`.

The RCSB clusters every PDB protein sequence of 10 residues or more weekly (DIAMOND; 100, 95, 90,
70, 50, 40 and 30 % identity, 80 % coverage of each member). `entity_clusters` has one row per
protein entity of the release and identity level; to count proteins rather than entries, count
distinct `cluster_id` at one level. A cluster's number is its line in the RCSB's file, so it
changes from week to week. NMR entries are fine to include in any set: model 1 is used, and
every model for `ring_protons`.

### BMRB entries

`--bmrb` (or `REBOXITORY_BMRB_LINKS`; the compose file sets `postgres` by default) gives every
link between a BMRB entry and a PDB entry, and the sequence of every protein entity of the linked
BMRB entries. `postgres` reads them from BMRB's database with the API's configuration file
(`BMRB_API_CONFIG`, its `postgres` block; read-only), and each release saves them as
`sets/bmrb-links.json`, which `--bmrb FILE` reads back. Links are `exact`
(deposited together) or `author` (named by the depositors); BMRB's BLAST links are not used, as
that search hasn't been rerun in years. Every linked PDB entry is processed. With `REBOXITORY_BMRB_LINKS` set, a
plain `reboxitory ingest` processes both the PISCES list and the BMRB-linked entries.

Each BMRB protein entity a link covers is aligned (BLOSUM62, free end gaps, so tags cost nothing)
to the protein entities of the PDB entry. A pair is kept when at least 10 residues and 30 % of
the aligned pairs are identical, and the PDB entity is the BMRB entity's best match in that
entry or at least 90 % identical to it, so that hemoglobin α is not paired with β. The kept pairs
are `bmrb_entity_map`, and `bmrb_residue_map` maps each aligned BMRB residue (`entry_id`,
`entity_id`, `comp_index_id`, as in `Atom_chem_shift`) to the PDB entity residue
(`pdb_entity_id`, `label_seq_id`), the same in every chain of the entity.

The `bmrb` set is the protein chains of the mapped PDB entities. For that set, the statistics
endpoints take `scope.bmrb_match_types`, which defaults to `["exact"]`: only structures deposited
with the BMRB entry. `GET /v1/bmrb/{entry_id}` (`match_types` also defaults to `exact`) gives an
entry's mapped PDB entities and chains, and with `residues=true` the residue map.

### BMRB chemical shifts

When `BMRB_API_CONFIG` can be read, each release also copies from BMRB's database every assigned
chemical shift of every protein entity in BMRB (`bmrb_shifts`, about 12 million rows; linked to a
PDB entry or not), each shift list's conditions (`bmrb_shift_lists`: pH, temperature in K, pressure,
ionic strength, field strengths) and the protein sequences
(`bmrb_sequences`), so a shift joins to any geometry in one query: `bmrb_shifts_mapped` (a view)
adds the PDB residue key to each shift. Reference tables are built from them: random-coil shifts
with neighbour, temperature and pH corrections (Kjaergaard & Poulsen 2011; `random_coil_shifts`,
`random_coil_corrections`, and `shift_random_coil` with every backbone shift's secondary shift),
`shift_statistics` (by residue, atom and DSSP class of the mapped residue) and `shift_pairs`
(geminal protons, methyl groups and ring sides side by side with their ambiguity codes). Without
the configuration these tables are empty, and `release.json` says why.

pH is given as its H2O equivalent, so samples in H2O and in D2O can be compared (protonation
states). A pH-meter reading in D2O (pH*) is converted with Krężel & Bal (2004), pH = 0.929 pH* +
0.42 (`ph_conversions` holds the constants and the citation). A value counts as pH* when its type
or unit says so, or when it says pH and every sample behind the list is at least 90 % D2O (by the
samples' `Solvent_system` text; `ph_scale_assumed` marks these). A value recorded as pD is first
taken back to the meter reading it came from with Glasoe & Long (1960), pH* = pD − 0.40, then
converted the same way. The deposited value, its type and unit, the scale it was taken as, the
conversion and the solvents are all columns of `bmrb_shift_lists`, so a query can apply its own
rule. The API's MCP tools still report pH as deposited.

### Random Coil Index

`rci_residues` holds the Random Coil Index (Berjanskii & Wishart 2005, J Am Chem Soc
127:14970-14971) of every BMRB protein shift list, per residue and copy of the entity, with the
model-free S², NMR ensemble RMSD and MD RMSD that RCI predicts from it: a shift-based estimate of
flexibility beside the spread of the deposited models (`bond_order`, `ensemble_residues`), joined
through `bmrb_residue_map`. It is computed by the Wishart lab's own program, ported to Python 3
(checked against the Python 2 original on 167 shift lists), with its own settings, from the
backbone shifts in `bmrb_shifts`. RCI knows only the 20 standard residues, so any other residue
(caps, modified or D residues) is left out of its input and has no row. `rci_lists` says whether
RCI ran on each list and what was left out. The program is not in this repository (it has no
licence text): set `GEOMETRY_RCI_DIR` (compose mounts it at `/rci`); without it these tables
are empty. `GET /v1/tables` describes
every column.

### NMR restraints

`distance_restraints`, `torsion_restraints` and `rdc_restraints` have the restraints of every NMR
entry that has a restraint file in the archive: wwPDB's NMR data file (`nmr_data/<mid>/<id>_nmr-data.str.gz`, NMR-STAR; every
deposition since about 2020 and part of the older ones) or else the older remediated restraint
file (`nmr_restraints_v2/<mid>/<id>_mr.str.gz`; entries up to about 2020). Of the 14,971 NMR
entries (December 2026), about 11,300 have one or the other; the original restraint files
(`nmr_restraints/*.mr.gz`, in each program's own format) are not read. One row is an atom pair: an
ambiguous restraint has several rows, alternatives that a query combines as it chooses (an r⁻⁶
sum, the minimum). Atoms are mapped by the files' `label_asym_id`/`label_seq_id` and atom names;
the older files' pseudo-atoms (methyls `MG`, `MD1`, ...; `QD`, `QE` of Phe/Tyr) are expanded into
the hydrogens they stand for, as the IUPAC recommendations define them (Markley et al. 1998,
Table 1: Ile `QG` is the γ1-methylene only, `QR` all of a Phe or Tyr ring's hydrogens, G `Q2` the
amino hydrogens and not H2′/H2″), and the depositor's own names are kept. Distances are of the
deposited coordinates (hydrogens as deposited) in every model, so whether a restraint is
satisfied is a query. Torsion-angle restraints (TALOS-style backbone phi/psi, chi angles from J
couplings, ...) come with the dihedral in every model and how far it is outside the allowed range
(bounds as the file gives them, which may run past ±180°; a restraint with several rows allows any
of their ranges). RDCs come with the coupling as deposited and, per model, the distance and unit
vector between the two atoms in that model's frame: fitting an alignment tensor is left to the
user. Entries deposited without hydrogens get Reduce's. A new or changed
restraint file has its entry processed again.

## The API

Interactive documentation is at `/docs`. All responses identify the release they came from.

| Endpoint | |
|---|---|
| `GET /v1/status` | The current release: sets, counts, parameters, tool versions |
| `GET /v1/tables` | Every table and column, explained, with row counts |
| `POST /v1/stats/nh-pi` | N–H···π hydrogen bonds: counts and fractions, tunable criteria, grouping |
| `POST /v1/stats/exposure` | Solvent exposure of residue types: fraction exposed, mean/median, histogram |
| `GET /v1/entries/{pdb_id}` | Everything computed for one entry (`include=`, `chain=`, `max_h_centroid=`) |
| `GET /v1/bmrb/{entry_id}` | The PDB entities a BMRB entry maps to (`match_types=`, `residues=`, `best_only=`) |
| `POST /v1/sql` | Any single read-only `SELECT` (row cap and time limit apply) |

Errors come back as `{"error": "..."}` with status 400 (fix the request), 404, 422 (invalid
parameters) or 503 (no release yet, or busy).

```sh
# Backbone N-H...pi H-bonds (defaults: H-centroid <= 3.0 Å, N-H...centroid >= 120°, theta <= 40°)
curl -s localhost:8100/v1/stats/nh-pi -H 'Content-Type: application/json' \
  -d '{"group_by": ["ring_name", "seq_sep"]}'

# Aromatic residues on the surface (relative accessibility >= 0.25 in the assembly)
curl -s localhost:8100/v1/stats/exposure -H 'Content-Type: application/json' \
  -d '{"residues": ["PHE", "TYR", "TRP", "HIS"], "histogram": true}'

# The same N-H...pi count as SQL
curl -s localhost:8100/v1/sql -H 'Content-Type: application/json' -d @- <<'EOF'
{"sql": "SELECT c.ring_name, count(*) FROM contacts c JOIN chain_sets s ON s.pdb_id = c.pdb_id AND s.auth_asym_id = c.donor_auth_asym_id AND s.set_name = 'pisces' WHERE c.donor_kind = 'backbone' AND c.d_hm <= 3.0 AND c.angle_nhm >= 120 AND c.theta <= 40 GROUP BY 1 ORDER BY 2 DESC"}
EOF
```

The SQL endpoint opens the release database read-only, with file system access, extension
loading and configuration changes disabled. It accepts exactly one `SELECT` and stops queries
that run past `REBOXITORY_QUERY_TIMEOUT`.

## What the numbers mean

- **Model 1, first alternate conformation, polymers only** (`ring_protons`, `proton_terms`: every model).
  Ligands and water are left out of everything, including solvent accessibility and Reduce.
- **Hydrogens come from Reduce, never from the file**, so X-ray and NMR entries are treated
  alike. Reduce 4.17 (built in the image) runs on every model with `-NUClear -FLIP`: nuclear
  X–H positions, as NMR sees them, and Asn/Gln/His flipped where that makes better hydrogen bonds
  and fewer clashes. The flipped coordinates are used everywhere, and `residues.reduce_flipped`
  and `reduce_flip_category` (K keep, F flip, X uncertain, C both clash) record the decision.
  Reduce reads PDB format, so chain names are shortened for it and mapped back; an entry it
  fails on (or takes longer than `REBOXITORY_REDUCE_TIMEOUT`, 900 s) is an error. Names follow the
  PDB/IUPAC convention used by BMRB.
  With `--no-reduce`, N–H (1.01 Å) and aromatic C–H (1.08 Å) hydrogens are placed on the heavy
  atoms instead, within 0.17 Å and 0.1 Å of the deposited hydrogens of NMR entry 1L2Y
  (`tests/test_geometry.py`, `tests/test_hydrogens.py`), and nothing is flipped.
- **Ambiguous donors are flagged** in `ambiguity`, not dropped:
  - `amide_flip`, `his_tautomer`: Asn/Gln/His whose flip Reduce called uncertain (X) or
    clashing (C). Without Reduce: every Asn/Gln amide, and both His ring N–H.
  - `rotor`: Lys NH₃⁺, whose rotation the heavy atoms don't fix.

  The statistics endpoints leave ambiguous donors out unless `exclude_ambiguous` is false.
- **Ring currents** (`ring_protons`): for each aromatic C–H proton, G = Σ over ring bonds of
  S_ij (1/r_i³ + 1/r_j³) (Haigh–Mallion), S_ij the signed area of the triangle from the foot of the
  proton on the ring plane to atoms i and j, r the proton–atom distances. G (Å⁻¹) is positive over
  a ring face (shielding) and negative beside it in its plane. It is stored summed by ring type
  (Phe, Tyr, Trp5, Trp6, His) for the rings of the proton's own chain copy (`_chain`) and of its
  whole assembly (`_assembly`), within 15 Å, leaving out the proton's own residue. No calibration
  is applied: a shift is B · Σ intensity(type) · G(type), with B, the intensities and the sign
  convention of the calibration you choose (for example Case 1995, J Biomol NMR 6:341), so it can
  be changed without reprocessing. The two sides of a Phe/Tyr ring are HD1/HD2 and HE1/HE2.
- **Shift terms for every proton** (`proton_terms`, every model): the same ring-current factors
  for every hydrogen (with Reduce; with `--no-reduce` only N–H and aromatic C–H exist); the
  electric field at the proton along its X→H bond, in statvolt/cm, from AMBER ff14SB charges (Maier
  et al. 2015, via OpenMM's `protein.ff14SB.xml`, MIT licence:
  `reboxitory/data/ff14sb_charges.LICENSE`) on the protein atoms of the assembly within 15 Å,
  Coulomb's law in vacuum, the proton's own residue left out and the residues before and after it
  kept apart (`e_bond_neighbors`); and the nearest oxygen acceptor (H···O ≤ 3.5 Å, X–H···O ≥ 90°).
  Methyl and NH₃⁺ protons carry their group's average, one row per proton as BMRB lists them.
  The ring-current calibrations: Case 1995 (the default), SHIFTX 2003 (from its source code) and
  Christensen 2010 (a thesis). The electric-field sets: Case 1995 (C–H, fitted with its ring
  currents; the default for C–H), Buckingham 1960 (−2×10⁻¹² E − 10⁻¹⁸ E², an estimate from a model
  hydrogen atom that Buckingham states for any X–H bond and confirmed for C–H only; the default
  for N–H, O–H and S–H, for which no other published value was found) and Musher 1962 (theory for
  C–H, −2.9×10⁻¹² E − 7.38×10⁻¹⁹ E²). Each row says where it was read and how it was checked.
  With this database's sign (G > 0 over a ring face), the shift is δ = −B · Σ intensity · G; the
  field term is δ = −10⁶ · (A · E + B₂ · E²), E² from `e_sq_with_neighbors`. The SQL is in
  `reboxitory/stages/calibrations.py`.
- **Biological assembly.** Each chain's context is the first assembly in the file that contains
  it, built from the mmCIF operators, or the asymmetric unit if none does or the assembly has
  more than 2 million atoms. Contacts are stored for each N–H in its chain's reference copy
  against rings in every copy. `interchain` marks rings in another chain or symmetry copy, and
  `ring_operator` says which copy.
- **Solvent accessibility:** FreeSASA (Lee & Richards), 1.4 Å probe, ProtOr radii, heavy atoms.
  `rsa_assembly` is the one to use for "on the surface"; `rsa_chain` ignores the other chains.
- **Secondary structure:** mkdssp 4.4 (8 states plus P for polyproline II; `-` for none).
  `entries.dssp_ok` is false where it failed.

## Development

```sh
uv venv -p 3.12 .venv && . .venv/bin/activate && uv pip install -e '.[test]'
python -m pytest
```

The DSSP test runs when `mkdssp` works locally: set `REBOXITORY_MKDSSP`, `REBOXITORY_CCD` (a
`components.cif.gz`) and `LIBCIFPP_SHARE` (the directory with `mmcif_pdbx.dic`). In the image:

```sh
docker compose run --rm --no-deps geometry python -m pytest   # from ../server
```

The Reduce tests run where `reduce` works (`REBOXITORY_REDUCE`); elsewhere hydrogens are placed
without it, and those tests are skipped.

Run locally without Docker (PISCES lists go to `$REBOXITORY_DATA/pisces` unless
`REBOXITORY_PISCES_DIR` is set):

```sh
REBOXITORY_DATA=./data PDB_ARCHIVE=/path/to/mirror reboxitory ingest --limit 50
REBOXITORY_DATA=./data reboxitory serve
```

A change to the processing that changes the tables should bump `PIPELINE_VERSION` in
`reboxitory/__init__.py`, so the next ingest reprocesses every entry.
