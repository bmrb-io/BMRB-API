# Structure geometry (Reboxitory)

Part of the BMRB API: the structure tools of its MCP server and the `/tools` structure endpoints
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
- **interactions**: hydrogen bonds, salt bridges, metal contacts, disulfides and other covalent
  links, X–H···π and cation–π, between each protein atom and anything in its assembly (protein,
  nucleic acid, ligand, ion, water), stored generously with the measured geometry;
  **metal_coordination** (every atom near each metal atom) and **covalent_links** (the file's
  `_struct_conn` records) go with it (see [Interactions](#interactions))
- **groups**: each side-chain functional group (methyls, hydroxyls, thiol, amide NH₂, amine,
  guanidinium, carboxylates, imidazole, indole N–H) with its own solvent accessibility and the
  nearest hydrogens and heavy atoms of other residues; **sidechains**: χ1–χ5 and a p/t/m rotamer
  label in every model; **protonation**: each titratable group in every model, as the depositors'
  hydrogens and as Reduce's say (see [Side chains](#side-chains-groups-and-protonation))
- **ensemble_residues**, **bond_order** and **backbone**: for multi-model entries, the spread of
  each residue and of bond vectors (an ensemble S²) across the superposed models, and the N, CA, C
  coordinates of every model; **structure_pairs**: each NMR chain superposed on the best crystal
  or EM structure of its 95 % sequence cluster and on the other NMR structures in it (see
  [Ensembles](#ensembles-and-pairs-of-structures))
- **nucleic_chains**, **base_stacking** and **nucleic_hbonds**: the RNA and DNA chains, and, in every
  model, what stacks on their bases and what hydrogen bonds to them (see [Nucleic acids](#nucleic-acids))
- **distance_restraints**: every atom pair of every distance restraint (NOEs, hydrogen bonds)
  deposited with an NMR entry, mapped to the structure's atoms, with the distance in every model;
  **torsion_restraints** (dihedral restraints, with the angle and its violation in every model) and
  **rdc_restraints** (residual dipolar couplings, with the coupled atoms' vector in every model);
  **restraint_lists** describes each list (see [NMR restraints](#nmr-restraints))

There are also **entries**, **entities** (full sequences), **chains** and **chain_sets**, the last
listing which chains belong to a set such as PISCES; **entity_clusters** puts each protein entity
in the RCSB's sequence clusters (see [Sets](#sets)). With BMRB links, **bmrb_links**,
**bmrb_entity_map** and **bmrb_residue_map** say which PDB residue each BMRB residue is (see
[BMRB entries](#bmrb-entries)), and BMRB's shifts themselves are copied in at each release with
reference tables built from them (see [BMRB chemical shifts](#bmrb-chemical-shifts) and
[Random Coil Index](#random-coil-index)). **release_info** (key/value) says how the release was
built. `GET /v1/tables` describes every table and column, and is the authoritative list.

[QUESTIONS.md](QUESTIONS.md) lists the questions all of this was built to answer, and
[SCIENCE.md](SCIENCE.md) summarises the caveats with the changes we recommend.
Read [Scientific caveats and known problems](#scientific-caveats-and-known-problems) before
drawing conclusions from any of it. For how the pieces fit together (and why DuckDB), see
[../HIGH_LEVEL.md](../HIGH_LEVEL.md).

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

About 980 NMR entries have neither, only the file their authors deposited, in their program's own
format, and for at least 250 more wwPDB's file has no restraints in it. To have those restraints too, mirror `nmr_restraints` the same way (about 11,500 files), and
convert the files before the ingest:

```sh
docker compose run --rm geometry-convert-mr  # reboxitory convert-mr, in an image of its own
docker compose run --rm geometry-ingest
```

The results go to `data/mr-converted/`. The first run has all of them to do, most in under a minute
each but some in several, `GEOMETRY_MR_WORKERS` (8) at a time with about 1 GB of memory each; after that only new and
changed files are done. The ingest then processes the entries with a new file again, and no others.
How it works, what comes out wrong and how to update the parser: [MR_CONVERSION.md](MR_CONVERSION.md).

Settings have two names. The package reads `REBOXITORY_*` environment variables (used in this
README; `reboxitory/config.py` lists them all). Under compose, set the `GEOMETRY_*` variable of the
same name in `server/.env` instead (`GEOMETRY_REDUCE_TIMEOUT`, `GEOMETRY_NMR_DATA`,
`GEOMETRY_BMRB_LINKS`, `GEOMETRY_QUERY_TIMEOUT`, ...; `server/.env.example` lists them): the
compose file passes it on as `REBOXITORY_*`, so a `REBOXITORY_*` line in `.env` has no effect.
Directories are mounted rather than passed: `GEOMETRY_PISCES_DIR` is `/pisces` in the container
(`PISCES_DIR` below) and `GEOMETRY_RCI_DIR` is `/rci`. Defaults differ too: the query timeout is
30 s in the package and 60 s under compose.

PISCES lists are downloaded into `PISCES_DIR`, the only place anything downloaded is written.
`--pisces latest` (the default, unless `--ids` or `--bmrb` is given on the command line without
`--pisces`) looks up the newest list on the PISCES site. If that list is
already in `PISCES_DIR` it is reused, otherwise it is downloaded there. If the site's index can't
be reached, the newest list already in `PISCES_DIR` is used instead (if the index is read but the
list itself can't be downloaded, the ingest stops). To run with no network access,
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

Entries with nucleic acid and no protein are processed too (`n_protein_chains` = 0: they have rows in
[the nucleic acid tables](#nucleic-acids), `metal_coordination`, `covalent_links` and the restraint
tables). With `--all`, entries with neither are recorded as `skipped`. An entry that has left the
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
with neighbour, temperature and pH corrections (Kjaergaard & Poulsen 2011, the default;
Schwarzinger et al. 2000/2001, 8 M urea; and POTENCI, Nielsen & Mulder 2018, run per shift list
in `potenci_lists` and `potenci_random_coil`; `random_coil_shifts`, `random_coil_corrections`, and
`shift_random_coil` with every backbone shift's secondary shift, one row per source: filter on
`is_default` or `source`),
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

### Measured order parameters

`bmrb_order_parameters` has every order parameter BMRB holds for a protein entity (NMR-STAR
`Order_param`: S², τe, the extended model-free S²f, S²s, τf, τs, Rex, the model chosen), as
deposited, with its list's units and sample conditions ID; `vector` names the `bond_order` vector
it stands for (N or H: N–H; CA or HA: CA–HA; Trp NE1/HE1; a methyl carbon or its protons: the
methyl axis), so `bmrb_order_parameters_mapped` joins the measured S² to the ensemble S² of a
structure on (pdb_id, label_asym_id, label_seq_id, vector). Whether a methyl S² is of the axis or
of the C–H bond is not in the deposition. Most are backbone ¹⁵N.

### Chemical shift referencing

`bmrb_shift_referencing` has PANAV's reference offsets (Wang, Wang & Wishart 2010, J Biomol NMR
47:85) for C′, CA, CB and N of every BMRB protein shift list, per copy of the entity, with the
assignments it calls deviant or suspicious: panav_rs (https://github.com/bmrb-io/panav), the
Rust port of PANAV the API's validation runs, with six of the Java PANAV's bugs fixed (its
CHANGES.md), run on the shifts of `bmrb_shifts` and the sequences of `bmrb_sequences`. An offset is
the correction to add, null for an atom with 20 or fewer shifts; `flagged` marks offsets of 1 ppm
(¹³C) or 2 ppm (¹⁵N) and more, this pipeline's threshold. The shifts themselves are left as
deposited.

### NMR restraints

`distance_restraints`, `torsion_restraints` and `rdc_restraints` have the restraints of every NMR
entry that has a restraint file in the archive: wwPDB's NMR data file (`nmr_data/<mid>/<id>_nmr-data.str.gz`, NMR-STAR; every
deposition since about 2020 and part of the older ones) or else the older remediated restraint
file (`nmr_restraints_v2/<mid>/<id>_mr.str.gz`; entries up to about 2020). Of the 14,971 NMR
entries (December 2026), about 11,300 have one or the other. For about 980 more, and some 250 whose file from
wwPDB has no restraints in it, there is only the original file, in the depositor's program's format, which `reboxitory convert-mr` converts
(`source` = `mr_converted`; [MR_CONVERSION.md](MR_CONVERSION.md)): automatically, with the parser
behind wwPDB's OneDep, and keeping only the restraints that the deposited models satisfy.
`mr_conversions` has a row for each file tried, and `mr_conversion_groups` the check. One row is an atom pair: an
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

Restraint lists are labelled by their depositors (`restraint_lists.constraint_type`), and hydrogen
bonds are often in lists labelled "NOE" or "general distance", so it is safer to find them by their
atoms. A restraint counts here when each of its rows pairs an N, O or S with another or with a
hydrogen, and its upper bound is at most 3.6 Å. The limit on alternatives leaves out ambiguous docking
restraints (HADDOCK), which pair every atom of a residue with every atom of an interface under an
upper bound of 2 Å. For the hydrogen bonds between protein and RNA or DNA:

```sql
SELECT r.pdb_id, l.constraint_type, r.list_id, r.restraint_id, r.atoms, r.upper_bound, r.closest
FROM (
  SELECT d.pdb_id, d.list_id, d.restraint_id, max(d.upper) AS upper_bound, min(d.d_mean) AS closest,
         list(concat_ws(' ', d.p1_comp_id, d.p1_auth_seq_id, d.p1_atom_id, '-', d.p2_comp_id, d.p2_auth_seq_id,
                        d.p2_atom_id)) AS atoms
  FROM distance_restraints AS d
  WHERE d.p1_label_asym_id IS NOT NULL AND d.p2_label_asym_id IS NOT NULL
    AND d.p1_label_seq_id IS NOT NULL AND d.p2_label_seq_id IS NOT NULL
  GROUP BY ALL
  HAVING count(*) <= 10 AND max(d.upper) <= 3.6
     AND bool_and(regexp_matches(d.p1_atom_id, '^[HNOS]') AND regexp_matches(d.p2_atom_id, '^[HNOS]')
                  AND NOT (d.p1_atom_id LIKE 'H%' AND d.p2_atom_id LIKE 'H%'))
     AND bool_and((d.pdb_id, d.p1_label_asym_id) IN (SELECT (pdb_id, label_asym_id) FROM nucleic_chains)
               <> (d.pdb_id, d.p2_label_asym_id) IN (SELECT (pdb_id, label_asym_id) FROM nucleic_chains))
) AS r
JOIN restraint_lists AS l ON l.pdb_id = r.pdb_id AND l.list_id = r.list_id AND l.kind = 'distance'
ORDER BY ALL
```

In the December 2026 data these criteria find about 240 restraints in some 30 structures, a quarter of
them outside lists labelled "hydrogen bond".

### Interactions

`interactions` has one row per interaction found by geometry in model 1 between a protein atom in
its chain's reference copy (side a) and any atom of the chain's assembly (side b). Kinds: `hbond`,
`salt_bridge`, `metal`, `covalent`, `disulfide`, `xh_pi` (N–H, O–H, S–H and C–H to a protein
aromatic ring) and `cation_pi` (Lys NZ or Arg CZ to a ring). Rows are stored on generous criteria
(H-bond donor–acceptor ≤ 4.1 Å; salt bridge ≤ 6 Å; metal ≤ 3.5 Å; X···ring centroid ≤ 5 Å, C–H ≤
4.5 Å and ≥ 120°; cation–π ≤ 7 Å) with the measured distances and angles, so a row is a
candidate, and a definition (Baker & Hubbard, PLIP's, your own) is a `WHERE` clause; the table's
description in `GET /v1/tables` gives the usual ones with their sources. Two protein atoms are
listed from both sides (`WHERE NOT mirror` counts each once). Donors whose hydrogen is fixed by the
heavy atoms are judged by the hydrogen; hydroxyls, thiols, NH₃⁺, waters, ligands and non-standard
residues by the heavy atoms only (`ambiguity` = `rotor` where Reduce chose the hydrogen).
`metal_coordination` lists every atom within 3.5 Å (carbon: 2.4 Å) of every metal atom, so a
coordination number is a `GROUP BY` at your cutoff. `covalent_links` is the file's `_struct_conn`,
and `recorded` says whether the file records a bond that geometry found.

### Nucleic acids

`nucleic_chains` lists the RNA and DNA chains with their sequences (`chains` and `entities` are the
protein ones). `base_stacking` has the planar groups near each base ring, in every model: other bases,
Phe, Tyr, Trp and His rings, and Arg guanidinium planes, for centroids within 6 Å and an offset of at
most 4 Å, with the distance, angle, height and offset. `nucleic_hbonds` has the donor-acceptor pairs
within 4.1 Å between a nucleotide and a protein or nucleic acid residue: base pairs, and protein
contacts with bases, sugars and phosphates. Both use the deposited heavy atoms and hydrogens placed
on them, so they are the same with and without Reduce. As elsewhere, a row is a candidate, and the
definition is a `WHERE` clause. The number of models a contact is in, for the side chains stacked on
bases in one entry:

```sql
SELECT b_comp_id, b_auth_seq_id, a_comp_id, a_auth_seq_id, count(DISTINCT model) AS models,
       any_value(n_models_used) AS of_models
FROM base_stacking JOIN entries USING (pdb_id)
WHERE pdb_id = '2ERR' AND b_kind = 'protein' AND distance <= 5.0 AND angle <= 30 AND "offset" <= 2.5
GROUP BY ALL ORDER BY models DESC
```

Side a is always the nucleotide. Two nucleotides are listed from both sides (`WHERE NOT mirror`
counts each pair once). Ligands, ions and water are not included.

BMRB's RNA and DNA shifts are in `bmrb_nucleic_shifts`, apart from the protein ones (same columns; the
conditions are in `bmrb_shift_lists`), and `bmrb_nucleic_residue_map` maps their residues to PDB residues,
for exact and author links. An entity is mapped to the PDB entity it matches best, and only if at least 80 % of
the residues of the shorter of the two are aligned to identical ones. `bmrb_nucleic_shifts_mapped` (a view)
joins the two. The shifts of the base protons of nucleotides that a protein side chain stacks on in the first
model:

```sql
SELECT DISTINCT s.entry_id, s.pdb_id, s.comp_id, s.label_seq_id, s.atom_id, s.value, b.b_comp_id, b.b_auth_seq_id
FROM bmrb_nucleic_shifts_mapped AS s
JOIN nucleic_chains AS c ON c.pdb_id = s.pdb_id AND c.entity_id = s.pdb_entity_id
JOIN base_stacking AS b ON b.pdb_id = c.pdb_id AND b.a_label_asym_id = c.label_asym_id
 AND b.a_label_seq_id = s.label_seq_id
WHERE list_contains(s.match_types, 'exact') AND s.atom_id IN ('H2', 'H5', 'H6', 'H8') AND b.model = 1
  AND b.b_kind = 'protein' AND b.distance <= 5.0 AND b.angle <= 30 AND b."offset" <= 2.5
```

### Side chains, groups and protonation

`groups` (model 1) gives each side-chain functional group its own solvent accessibility (heavy
atoms; a methyl's is its carbon's) and its surroundings in the assembly: the nearest side-chain and
backbone hydrogen of another residue, how many lie within 5 Å, and the nearest heavy atoms. The
hydrogen columns need Reduce's hydrogens and are null without them. `sidechains` (every model) has
χ1–χ5 from the deposited heavy atoms (IUPAC-IUB 1970 atoms; χ to two identical planar branches
folded into (−90°, 90°]) and a rotamer label of one letter per χ between two sp³ atoms: p [0°,
120°), t [120°, 180°] and [−180°, −120°), m [−120°, 0°), the letters of Lovell et al. (2000) with
boundaries halfway between the peaks. `protonation` (every model) gives each titratable group (His
ring, Asp/Glu carboxyl, Lys amine, Cys thiol, Tyr hydroxyl, Arg guanidinium, the termini) as the
deposited hydrogens have it and as Reduce's do.

### Ensembles and pairs of structures

For entries with more than one model, `ensemble_residues` has each residue's dihedral angle order
parameters S(φ), S(ψ) (Hyberts et al. 1992) and RMS fluctuations after superposing the models per
chain on the CA of the "well-defined" residues, S(φ) + S(ψ) ≥ 1.8 (PDBStat's convention, Tejero et
al. 2013); `bond_order` has S² of N–H, CA–HA, CA–CB, Trp NE1–HE1 and methyl-axis vectors across
those superposed models (Lange et al. 2008's formula). `backbone` keeps N, CA and C of every model
(model 1 of single-model entries). `structure_pairs` (built per release) pairs each NMR chain with
the best-resolution structure of each other method in its 95 % RCSB sequence cluster, with every
structure sharing a BMRB entry, and with every other NMR entry of the cluster, aligned by sequence,
with CA and backbone RMSDs over all aligned residues and over the NMR core.

## The API

Interactive documentation is at `/docs`. All responses identify the release they came from.

| Endpoint | |
|---|---|
| `GET /v1/status` | The current release: sets, counts, parameters, tool versions |
| `GET /v1/tables` | Every table and column, explained, with row counts |
| `POST /v1/stats/nh-pi` | N–H···π hydrogen bonds: counts and fractions, tunable criteria, grouping |
| `POST /v1/stats/exposure` | Solvent exposure of residue types: fraction exposed, mean/median, histogram |
| `GET /v1/entries/{pdb_id}` | Everything computed for one entry (`include=`, `chain=`, `max_h_centroid=`); each table is cut at 100,000 rows and those cut are named in `truncated`, so use `/v1/sql` for the per-model tables of large ensembles |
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
that run past `REBOXITORY_QUERY_TIMEOUT`. Values of single-precision columns (most coordinates,
distances and angles) are returned to six significant digits; double-precision values (shifts,
aggregates, the ppm of the views) are returned as they are.

## What the numbers mean

- **Model 1, first alternate conformation, polymers only**, for the core tables (`residues`,
  `rings`, `donors`, `contacts`) and for `interactions`, `metal_coordination`, `covalent_links`
  and `groups`. Every model: `ring_protons`, `proton_terms`, `sidechains`, `protonation`,
  `backbone`, the restraint tables, and the ensemble tables, which are statistics over the models.
  Ligands, ions and water are left out of solvent accessibility, ring currents and the electric
  field; they appear only as partners in `interactions`, `metal_coordination` and
  `covalent_links`, and as context for Reduce.
- **Hydrogens come from Reduce, never from the file**, so X-ray and NMR entries are treated
  alike. Reduce 4.17 (built in the image) runs on every model with `-NUClear -FLIP`: nuclear
  X–H positions, as NMR sees them, and Asn/Gln/His flipped where that makes better hydrogen bonds
  and fewer clashes. The flipped coordinates are used everywhere, and `residues.reduce_flipped`
  and `reduce_flip_category` (K keep, F flip, X uncertain, C both clash) record the decision.
  Reduce reads PDB format, so chain names are shortened for it and mapped back. Reduce sees the
  entry's ligands, metal ions and waters (so a metal-bound His N is not protonated), but only the
  polymer's hydrogens are kept. An entry Reduce fails on is an error, except one that is too large
  for it (more chains than PDB format can name, or longer than `REBOXITORY_REDUCE_TIMEOUT`, 900 s),
  which gets built hydrogens instead (`entries.hydrogens` = `built`, the reason in
  `entries.error`). Names follow the PDB/IUPAC convention used by BMRB.
  Reduce knows only a chain's own peptide bonds, so a nitrogen bonded to a carbon of another
  residue (a head-to-tail cyclic or lasso peptide's first N, a Lys NZ in an isopeptide, an
  N-glycosylated Asn ND2) gets the hydrogens it would have unbonded, one of them pointing at that
  carbon. After Reduce such an N keeps one hydrogen (none if it has three heavy neighbours), on the
  bisector of its two bonds (`hydrogens.fix_linked_nitrogens`), named H on a backbone N, HZ1 on a
  Lys NZ; those residues are not termini and not charged in the electric field (ff14SB's neutral
  templates), and the groups are not in `protonation`.
  With `--no-reduce`, N–H (1.01 Å) and aromatic C–H (1.08 Å) hydrogens are placed on the heavy
  atoms instead, within 0.17 Å and 0.1 Å of the deposited hydrogens of NMR entry 1L2Y
  (`tests/test_geometry.py`, `tests/test_hydrogens.py`), and nothing is flipped.
- **Ambiguous donors are flagged** in `ambiguity`, not dropped:
  - `amide_flip`, `his_tautomer`: Asn/Gln/His whose flip Reduce called uncertain (X) or
    clashing (C). Without Reduce: every Asn/Gln amide, and both His ring N–H.
  - `rotor`: Lys NH₃⁺, whose rotation the heavy atoms don't fix.

  `POST /v1/stats/nh-pi` leaves ambiguous donors out unless `exclude_ambiguous` is false.
- **Ring currents** (`ring_protons`): for each aromatic C–H proton, G = Σ over ring bonds of
  S_ij (1/r_i³ + 1/r_j³) (Haigh–Mallion), S_ij the signed area of the triangle from the foot of the
  proton on the ring plane to atoms i and j, r the proton–atom distances. G (Å⁻¹) is positive over
  a ring face (shielding) and negative beside it in its plane. It is stored summed by ring type
  (Phe, Tyr, Trp5, Trp6, His) for the rings of the proton's own chain copy (`_chain`) and of its
  whole assembly (`_assembly`), within 15 Å, leaving out the proton's own residue (in
  `proton_terms`, its own rings are stored apart, `g_<ring>_own`). No calibration
  is applied: a shift is B · Σ intensity(type) · G(type), with B, the intensities and the sign
  convention of the calibration you choose (for example Case 1995, J Biomol NMR 6:341), so it can
  be changed without reprocessing. The two sides of a Phe/Tyr ring are HD1/HD2 and HE1/HE2.
- **Shift terms for every proton** (`proton_terms`, every model): the same ring-current factors
  for every hydrogen (with Reduce; with `--no-reduce` only N–H and aromatic C–H exist); the
  electric field at the proton along its X→H bond, in statvolt/cm, from AMBER ff14SB charges (Maier
  et al. 2015, via OpenMM's `protein.ff14SB.xml`, MIT licence:
  `reboxitory/data/ff14sb_charges.LICENSE`) on the protein atoms of the assembly within 15 Å,
  Coulomb's law in vacuum, the proton's own residue left out and the residues before and after it
  kept apart (`e_bond_neighbors`), and the own residue's charges beyond two bonds apart too
  (`e_bond_own`); and the nearest oxygen acceptor (H···O ≤ 3.5 Å, X–H···O ≥ 90°).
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
  more than 2 million atoms (`chains.assembly_id` says which; the user's decision, 2026-12-21:
  one assembly per chain, not every assembly). Where the first assembly isn't the functional
  one (4INS: a monomer, so its zinc site is split), contacts and exposure across the missing
  partners are absent. Contacts are stored for each N–H in its chain's reference copy
  against rings in every copy. `interchain` marks rings in another chain or symmetry copy, and
  `ring_operator` says which copy.
- **Solvent accessibility:** FreeSASA (Lee & Richards), 1.4 Å probe, ProtOr radii, heavy atoms.
  `rsa_assembly` is the one to use for "on the surface"; `rsa_chain` ignores the other chains.
- **Secondary structure:** mkdssp 4.4 (8 states plus P for polyproline II; `-` for none).
  `entries.dssp_ok` is false where it failed.

## Scientific caveats and known problems

What a user (or an agent writing SQL) should know before interpreting the numbers. Items marked
*(planned)* have an entry in [TODO.md](TODO.md); the rest are properties of the method.

**Status.** No release has yet been built from the whole PDB with the current pipeline, and the
tests in this repository run without Reduce and DSSP: everything that depends on Reduce's
hydrogens (all of `proton_terms` beyond N–H and aromatic C–H, the hydrogen columns of `groups`,
`protonation.reduce_state`, the hydrogens of `interactions`) has been tested only with deposited
hydrogens standing in for Reduce's.

**Hydrogens and coordinates**

- Reduce's hydrogens replace the deposited ones in NMR entries too, and Reduce may flip Asn, Gln
  and His that the depositors placed from NOEs. Geometry that involves hydrogens (`contacts`,
  `interactions`, `proton_terms`, `ring_protons`, `groups`) is therefore of Reduce's model of the
  structure, not exactly of the deposited one. Only `sidechains`, the ensemble tables, `backbone`
  and the restraint distances use the deposited coordinates.
- Reduce optimises each model on its own, but its flip decisions are recorded for model 1 only
  (`residues.reduce_flipped`, the `ambiguity` flags). In other models of an ensemble an Asn, Gln or
  His may be oriented differently without any flag, which adds noise to per-model `proton_terms`
  and `ring_protons` for those residues and their neighbours.
- Rotatable hydrogens (hydroxyl, thiol, NH₃⁺, and methyl rotation) are where Reduce put them: one
  choice out of a distribution. Distances to them (`groups.d_sc_h`, `interactions.h_distance` on
  `rotor` rows) are indicative.
- Entries too large for Reduce get built hydrogens, so one release mixes entries with every
  hydrogen and entries with only N–H and aromatic C–H. Filter on `entries.hydrogens` before
  counting aliphatic protons, C–H···π rows or `groups` hydrogen columns.
- Only the first alternate conformation is used, and occupancy and B-factors are not considered
  (`residues.mean_b` is there to filter on). Outside the PISCES set there is no resolution or
  quality filter: join `entries` and choose one.
- A chain's context is the *first* assembly in the file that lists it, which is not always the
  biologically relevant one (4INS: the monomer, so each zinc sees one of its three His), and
  assemblies over 2 million atoms fall back to the asymmetric unit, where neighbours made by
  symmetry are missing. Crystal-lattice contacts are never included. *(planned: every assembly,
  tagged)*
- X-ray structures are crystals, mostly at cryogenic temperature; BMRB shifts are of solutions (or
  solids) under the conditions in `bmrb_shift_lists`. A shift joined to a crystal structure
  compares two different samples.

**Solvent accessibility and secondary structure**

- Ligands, cofactors, ions, glycans and water are left out, so a residue lying against a heme, a
  nucleotide or a glycan counts as exposed. Nucleic-acid chains are included.
- Relative accessibility divides FreeSASA areas (ProtOr radii, heavy atoms) by the Tien et al.
  (2013) theoretical maxima. Whether those were derived with comparable radii has not been
  checked against the paper: values above 1 occur, and thresholds from other programs (0.25 for
  "exposed") carry over only roughly.
  Non-standard residues (MSE, phosphorylated residues, ...) have no `rsa_*`.
- Model 1 only, for both DSSP and accessibility: in an NMR ensemble a residue's exposure and
  secondary structure can differ between models. *(planned for `groups`)*

**Ring currents** (`ring_protons`, `proton_terms.g_*`, `proton_shift_terms.delta_rc_*`)

- `delta_rc_*` (and `ring_protons`) count the rings of Phe, Tyr, Trp and His only. DNA and RNA
  bases are in `g_<base ring>_assembly` and `delta_rc_nucleic` (Case 1995's intensities). Ligand
  rings are perceived from the coordinates (flat, conjugated 5- and 6-membered rings: aromatic
  ones, flavins, ...), stored in `g_ligand5/6_assembly` and given an intensity by size alone
  (`delta_rc_ligand`, calibration `ring_size`, an approximation with no source). Protons near them
  are flagged (`n_ligand_rings`, `d_nearest_ligand_ring`): treat those shifts as incompletely
  explained. Porphyrins (hemes) are recognised from those rings, four pyrroles bridged by four
  meso atoms, and get Cross & Wright's (1985) five-loop Haigh–Mallion model: the 16-atom
  N–Cα–Cmeso macrocycle (intensity 1.993) plus the four pyrroles (0.55), in `g_porphyrin_assembly`,
  `g_pyrrole_assembly` and `delta_rc_porphyrin` (calibration `crosswright1985`). It is
  fitted to heme-pocket protons of three cytochromes, 1–8 ppm upfield, and on the structure
  they used it reproduces their value for His16 Hδ2 of cytochrome c551 within 0.06 ppm. A
  chlorin (chlorophyll: one pyrrole reduced) is not found as a porphyrin; its flat rings stay
  ligand rings. Non-standard residues of protein chains (phosphotyrosine, ...) carry no rings.
- The proton's own residue's rings and charges are left out of the totals and the calibrations
  (so the ring current an aromatic side chain puts on its own HA, HB and amide proton, which
  changes with χ1 and χ2, is not in `delta_rc_*`). That is right when the reference being
  subtracted already contains the residue's average own-ring effect (random-coil or per-residue
  statistics), and wrong for an absolute prediction. They are stored apart (`g_<ring>_own`,
  `e_bond_own`; `delta_rc_own`, `delta_el_own` in `proton_shift_terms`), to add knowingly: no
  calibration was fitted with them, and the own field leaves out only the atoms within two bonds.
- The three calibrations disagree substantially (His intensity 0.43 in SHIFTX, 1.35 in Case 1995),
  and none distinguishes neutral from protonated His in the stored rows. Case 1995, the default,
  was fitted to DFT shieldings of a methane probe together with an electric-field term, and is
  applied here to every kind of proton; on Trp-cage it overshoots the largest upfield shifts (E in
  TODO.md). Report results under more than one calibration.
- A measured shift is an average over the conformations in solution. Average G over the models of
  an ensemble before comparing, and average the two sides of a Phe or Tyr ring (HD1/HD2, HE1/HE2)
  unless the ring is known to flip slowly. A single crystal structure gives one conformer.
- Rings beyond 15 Å (centroid) are ignored. G falls off as 1/r³, so each is under 1 % of a ring at
  3 Å, but in a large aromatic-rich assembly there are many of them.

**Electric field** (`proton_terms.e_*`, `delta_el`)

- It is Coulomb's law in vacuum, with full formal charges on every Asp, Glu, Lys, Arg and chain
  terminus within 15 Å and no solvent or counter-ion screening. An unscreened unit charge 5 Å away
  already gives about 0.5 ppm with Case's coefficient, so `delta_el` is dominated by charged side
  chains whose real effect in water is several times smaller. Case's coefficient was fitted for
  the local field of nearby polar groups. Treat `delta_el` as qualitative, and prefer
  `e_bond_neighbors` and close polar groups (the hydrogen-bond columns) for local effects.
- The cutoff is applied atom by atom, not by residue or charge group, so a residue straddling 15 Å
  contributes a partial, non-neutral set of charges.
- Protonation is fixed, not pH-dependent: Asp, Glu, Lys and Arg always charged; His as Reduce
  protonated it (HIE when hydrogens are built); Cys as CYX only when another SG of the asymmetric
  unit is within 2.5 Å. The sample pH of the BMRB entry is not used.
- Ligands, metal ions, water, nucleic acids and non-standard residues (MSE, phosphorylated
  residues, ...) carry no charge at all: a Zn²⁺, a phosphate or a DNA backbone next to a proton is
  invisible to `e_bond`. *(planned: formal charges from the CCD)* Atoms missing from the model
  lose their charge, so truncated side chains and chain breaks leave non-integer residue charges.
- For N–H, O–H and S–H the only coefficient is Buckingham's (1960) order-of-magnitude estimate for
  a model hydrogen atom; nobody has fitted one for amide protons with these charges. The E² term
  is computed from the field of everything but the proton's own residue, which is not the square
  of the total field at the proton.
- `proton_shift_terms` is not a shift predictor. It has no peptide-group (or side-chain carbonyl)
  magnetic anisotropy, no explicit hydrogen-bond term and no solvent term, which for amide and
  alpha protons are as large as the terms it does have. Use it to ask how much of a deviation ring
  currents or fields *could* explain, not to predict shifts.

**Interactions**

- Rows are candidates, stored on loose criteria. Counting rows without a `WHERE` on distance and
  angle counts things nobody would call a hydrogen bond or a salt bridge.
- Waters and ligands have no hydrogens: every N and O of a ligand, glycan or nucleic acid is both
  donor and acceptor (so a phosphate or carbonyl oxygen appears as a possible donor), judged by
  distance alone. Asp and Glu are always acceptors only; a protonated carboxylic acid is not a
  donor here.
- Salt bridges are between protein groups only (no ligand phosphates or carboxylates, no nucleic
  acids), and His is always listed as a possible cation: check `ambiguity` (`his_neutral`,
  `his_tautomer`).
- C–H···π follows Brandl et al. 2001: C–H to aromatic rings in `xh_pi`, C–H to the Asn/Gln
  amide, Asp/Glu carboxylate and Arg guanidinium planes in `ch_pi`, both stored at Brandl's
  distance (C to the centre ≤ 4.5 Å) and angle (≥ 120°). Their third criterion is a `WHERE` on
  `h_offset` (the H's in-plane offset: < 1.2 Å for Phe, Tyr, Trp-6, Arg; < 1.0 Å for His, Trp-5,
  amide, carboxylate); the table description has the full recipe. The paper doesn't say which
  atoms define the amide, carboxylate and guanidinium planes: the conjugated ones are used (Asn
  CG, OD1, ND2; Arg NE, CZ, NH1, NH2; ...), centred on their mean, as the rings are, where Brandl
  used the centre of mass. Their rule of occupancy 1.0 and B < 80 Å² for every atom can't be
  applied (no per-atom occupancy or B is stored; SCIENCE §4). Hydrogens are Reduce's at nuclear
  positions (C–H about 1.09 Å; Brandl's HGEN put them at 1.00 Å), and without Reduce only
  aromatic C–H have one. There is no π–π stacking kind, and ligand rings are not ring partners.
- `covalent` is distance within the covalent radii plus 0.4 Å: in poorly refined models it also
  catches clashes. `recorded = false` rows need a look before being called crosslinks.

**Side chains and protonation**

- The rotamer letters are 120° bins, not a rotamer library: there are no outliers, no
  probabilities and no names for the χ angles that end on planar groups.
- `protonation.deposited_state` in NMR entries mostly reflects the residue templates of the
  structure-calculation program (which His tautomer it builds by default), not a measurement, and
  `reduce_state` is a geometric heuristic that knows nothing of pH. Neither is evidence of a pKa.
  "unprotonated" Cys includes disulfide and metal-bound Cys.

**Ensembles and structure pairs**

- `bond_order.s2`, `s_phi`/`s_psi` and the RMSFs measure the spread of the deposited models, which
  reflects restraint density and the refinement protocol at least as much as motion. They are not
  relaxation order parameters, and depositors choose which and how many models to deposit. `s2`
  has a floor of about 1/N for N models (each model paired with itself counts);
  `s2_distinct` leaves those pairs out (about 0 for random orientations). Compare like with
  like. BMRB's measured order parameters are in `bmrb_order_parameters`, with the `bond_order`
  vector each stands for, to compare against.
- Models are superposed chain by chain, so motion of one chain or domain against another is
  removed between chains but not between domains of one chain: a two-domain protein with a
  flexible linker has large RMSFs in whichever domain the core fit does not favour.
- `structure_pairs` picks the non-NMR partner by resolution alone within a 95 % identity cluster:
  it may be a mutant, a ligand-bound or apo form, a different oligomer, or one chain of a complex,
  and only its first chain is compared (both of exactly two). An RMSD between an NMR structure and
  "its crystal structure" therefore includes real differences between the samples. One global
  superposition is used, so multi-domain proteins give large RMSDs from domain orientation alone.

**NMR restraints**

- Whether a restraint is violated depends on choices the files do not record: r⁻⁶ summation or
  centre averaging for ambiguous and pseudo-atom restraints, and whether the depositor already
  added pseudo-atom corrections to the upper bounds. With expanded pseudo-atoms and an r⁻⁶ sum,
  bounds that include a centre-averaging correction look looser than they were.
- Prochiral groups assigned by floating chirality can be labelled the other way round in the
  restraints and in the coordinates; the tables take the names as given.
- The deposited restraint list is not always the one behind the deposited models (lists from
  earlier rounds, restraints given zero weight). The `nmr_restraints_v2` files were made against
  the coordinates of 2008–2020, and rows whose atoms no longer match are left unmapped
  (`restraint_lists.n_unmapped`).
- `torsion_restraints` from wwPDB's own files (`nmr_data`) include AMBER's automatic chirality restraints
  where the depositor used AMBER, which are not measurements and can be more than half of an entry's
  rows; the table's description has the condition that leaves them out.
- Restraints with `source` = `mr_converted` are selected by their fit to the models, so don't use them to
  ask how well models satisfy their restraints, and some are missing (`mr_conversions.n_left_out`,
  `n_not_placed`). Without the conversion step, those entries have no restraints.
- About a quarter of NMR entries have no restraint file converted by wwPDB, and they are not a random
  quarter (older entries, original-format files only), so archive-wide restraint statistics are
  biased towards newer depositions.
- For entries deposited without hydrogens, distances are to Reduce's hydrogens (`coordinates` =
  `reduce`), whose rotatable positions are arbitrary.
- No alignment tensor is fitted for RDCs, and dipolar couplings of different nuclei in one list are
  on whatever scale the depositor used (`scale_factor`, `weight`, when given).

**BMRB shifts and reference values**

- `bmrb_nucleic_shifts` has no counterpart of the protein tables' checks: no random-coil values,
  statistics or referencing offsets for RNA and DNA.
- `bmrb_shifts` holds every protein shift in BMRB: solution and solid-state, folded, denatured and
  disordered, paramagnetic, in micelles, at any pressure. `shift_statistics` (subset `all`) is
  computed over all of them without the filtering BMRB's own statistics apply, so its SDs are
  inflated by outliers; use `median` and `mad`, or compute statistics over a filtered set.
- Chemical shift referencing is checked but not corrected. Mis-referenced lists (¹³C and ¹⁵N
  lists offset by a constant, from another reference compound or an indirect-referencing mistake)
  are in every table, and in every `delta` of `shift_random_coil`; `bmrb_shift_referencing` has
  PANAV's offsets per list and chain to filter on or correct with. PANAV's ¹⁵N offsets scatter
  more than its ¹³C ones, and an offset is null for an atom with 20 or fewer shifts.
- Deuterium isotope effects are not corrected: in perdeuterated proteins the ¹³Cα and ¹³Cβ shifts
  move upfield, which shows up as secondary shift. Neither the labelling of the sample nor a
  correction is in the tables.
- The random-coil values are Kjaergaard & Poulsen's, measured on disordered peptides at 5 °C and pH
  6.5, with a linear temperature coefficient extrapolated to the list's temperature and a pH
  correction for the Asp, Glu or His residue itself only (model-peptide pKa values, no effect on
  its neighbours). Cys values are for reduced cysteine (the Cβ of a disulfide-bonded Cys is
  roughly 10 ppm downfield of it, so every oxidised Cys has a large `delta`), Pro is trans, and non-standard neighbours contribute
  nothing (`neighbors_standard`). The constants were copied from the authors' calculator, not
  checked against the papers.
- The second source, Schwarzinger et al. (Ac-GGXGG-NH2 in 8 M urea, pH 2.3, 20 °C; neighbour
  corrections for HA, CA, H, N and C, none for CB), has no temperature or pH dependence: its
  `rc_value` is the same at every condition, and denaturant and acid pH shift some values (Asp,
  Glu and His are protonated). It has oxidised-Cys and cis-Pro values in `random_coil_shifts`
  (states "oxidized", "cis"), which `shift_random_coil` doesn't choose by itself.
- The third source, POTENCI (Nielsen & Mulder 2018), is its own program (MIT; in
  `reboxitory/vendor/`, unchanged), run on each shift list's protein sequence at the list's
  temperature, pH and ionic strength. Besides per-residue values and neighbour corrections it has
  corrections for pairs of residue classes, corrections next to the chain ends, and pH corrections
  from pKa values it predicts for the whole sequence, so its values can't be rebuilt from
  `random_coil_shifts` (which holds its central shifts for reference). It predicts nothing for
  the first and last residue of a sequence or for sequences under five residues, and gives
  non-standard residues nothing. Unknown conditions: 298 K, no pH correction (pH 7 values),
  ionic strength 0.1 M (`potenci_lists` says which were assumed; only M and mM units are read).
  The program's central shifts differ from the paper's Table 2 by up to 0.18 ppm (Asp N); the
  program's are used, as every POTENCI user gets them. Releases build it in parallel, a few
  seconds per distinct sequence and condition. *(Not chosen by the structure, as for
  Schwarzinger: cis-Pro, oxidised Cys.)*
- `bmrb_shift_lists.ph` is an H₂O-equivalent estimate. The Krężel & Bal relation was derived for
  pKa values, and is used here to convert a sample's pH* reading; a "pH" in a ≥ 90 % D₂O sample is
  *assumed* to be an uncorrected reading (`ph_scale_assumed`), and a "pD" is assumed to be reading
  + 0.40. Depositors' practice varies and is not recorded. The corrections are a few tenths of
  a unit (up to about 0.7 for a pD near 10); `ph_deposited` keeps the original. The API's own MCP tools
  (`get_experimental_conditions`, ...) still report pH as deposited, so the two can differ.
- Temperatures recorded in K but below 150 K are flagged, not corrected, and field strengths are
  parsed from free text (`field_strengths_raw` keeps it). Lists without linked experiments fall
  back on every spectrometer or sample of the entry (`field_strength_source`, `solvent_source`).
- Ambiguity codes are missing for about 15 % of shifts, and identical values on the two sides of a
  ring or for two geminal protons usually mean one averaged or unresolved signal reported twice,
  not two measurements that coincide.

**Mapping BMRB to PDB**

- An `exact` link means the structure was deposited with the BMRB entry; it does not mean the
  shifts were measured under the conditions of the structure, or on the same construct. `author`
  links are whatever the depositors named (homologues, complexes, other states).
- Entities are paired by sequence alignment (at least 10 identical residues and 30 % identity), so
  a BMRB entity can map to a mutant or a longer or shorter construct; filter on `identical`, and on
  `bmrb_entity_map.identity` when it matters.
- A BMRB entity maps to a PDB *entity*, hence to every chain of it. In a homo-oligomer each chain
  has its own environment but BMRB usually has one set of shifts: a join gives one row per chain,
  and the right treatment (average over chains, or pick one) is the query's. The same holds for
  the models of an ensemble.
- `shift_statistics` by DSSP class uses one chain (the first) of one PDB entity per BMRB entity,
  and model 1.

**Sets and counting**

- `pisces` is X-ray only (≤ 2.0 Å, ≤ 25 % identity by default), so statistics over it say nothing
  about NMR structures. `cluster30`/`cluster95` take one representative per cluster, X-ray first.
  `bmrb` is redundant (many entries of one protein). The default set of the statistics endpoints
  is `pisces`: state the set with every number.
- `cluster_id` is a line number in that week's RCSB file and changes between releases.
- The Random Coil Index comes from the Wishart lab's program with its own settings, covers only
  the 20 standard residues, and its S² and RMSD columns are RCI's empirical predictions.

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
