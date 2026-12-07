# Reboxitory

Geometric surveys of the PDB. Each structure is processed once into tables, and questions become
queries over those tables:

- **residues**: DSSP secondary structure, φ/ψ, and solvent accessibility both in the chain alone
  and in the biological assembly (absolute, and relative to the Tien et al. 2013 maxima)
- **rings**: every aromatic ring (Phe, Tyr, His, and Trp as its 5- and 6-membered rings), with
  centroid, normal and planarity
- **donors**: every N–H: backbone amides, and the side-chain N–H of Trp, His, Asn, Gln, Arg and
  Lys, with hydrogens built on the heavy atoms
- **contacts**: every N–H/ring pair with H within 6 Å of the ring centroid in the biological
  assembly, with the distances and angles already measured. A hydrogen bond criterion is a
  `WHERE` clause.

There are also **entries**, **chains** and **chain_sets**, the last listing which chains belong to a
non-redundant set such as PISCES. `GET /v1/tables` describes every column.

For example, "how many amide hydrogens are close enough to an aromatic ring to form a hydrogen
bond" is `POST /v1/stats/nh-pi`, and "how many aromatic residues are on protein surfaces" is
`POST /v1/stats/exposure`. Both take tunable criteria, and `POST /v1/sql` answers anything else.

## Running it

```sh
cp .env.example .env            # set PDB_ARCHIVE to your wwPDB mirror (the directory holding pub/)
mkdir -p data data/pisces       # or wherever REBOXITORY_DATA_DIR and PISCES_DIR point
docker compose build
docker compose run --rm ingest  # process the newest PISCES list and build a release
docker compose up -d api        # http://localhost:8100/docs
```

The ingest reads `pub/pdb/data/structures/divided/mmCIF/` and
`pub/pdb/data/monomers/components.cif.gz` from the archive, which is mounted read-only and never
written to. It needs nothing beyond the standard wwPDB tree except the PISCES list.

PISCES lists are downloaded into `PISCES_DIR`, the only place anything downloaded is written.
`--pisces latest` (the default) looks up the newest list on the PISCES site. If that list is
already in `PISCES_DIR` it is reused, otherwise it is downloaded there. If the site can't be
reached, the newest list already in `PISCES_DIR` is used instead. To run with no network access,
put a list in `PISCES_DIR` yourself and pass it with `--pisces /pisces/<file>`.

The current PISCES list (≤25 %
identity, ≤2.0 Å, X-ray; about 9,200 chains) should take roughly half an hour on 10 cores (300
entries took a minute), most of it in DSSP. The first run
also decompresses the Chemical Component Dictionary (about 500 MB) into `data/cache/`, which
DSSP needs.

Run the same command weekly, after the archive updates. Entries whose files haven't changed are
reused from `data/work/`, so only new and updated entries are processed. Each run builds a new
release in `data/releases/<timestamp>/` and then switches `data/releases/current` to it. The API
picks up the new release within seconds, with no restart; queries already running finish on the
old one. The last three releases are kept.

Other ingest options (`docker compose run --rm ingest reboxitory ingest --help`):

```sh
# a specific PISCES list: a file (PISCES_DIR is /pisces in the container), or a URL, which is
#  downloaded into PISCES_DIR
reboxitory ingest --pisces /pisces/cullpdb_pc30.0_res0.0-2.5_...
# a different precompiled PISCES list, chosen by name prefix
reboxitory ingest --pisces latest --pisces-pattern cullpdb_pc50.0_res0.0-2.5_len40-10000_R0.3_Xray+EM
# extra sets: PDB IDs, one per line, optionally with an author chain ("1D3Z" or "1D3Z A")
reboxitory ingest --pisces latest --ids bmrb=/data/bmrb_linked_pdb_ids.txt
# try it out
reboxitory ingest --limit 50
```

The statistics endpoints count chains in one set at a time (`scope.set_name`, default `pisces`).
`--ids` is how to add, for example, the NMR structures linked to BMRB entries. NMR entries are
fine to include; only model 1 is used.

## The API

Interactive documentation is at `/docs`. All responses identify the release they came from.

| Endpoint | |
|---|---|
| `GET /v1/status` | The current release: sets, counts, parameters, tool versions |
| `GET /v1/tables` | Every table and column, explained, with row counts |
| `POST /v1/stats/nh-pi` | N–H···π hydrogen bonds: counts and fractions, tunable criteria, grouping |
| `POST /v1/stats/exposure` | Solvent exposure of residue types: fraction exposed, mean/median, histogram |
| `GET /v1/entries/{pdb_id}` | Everything computed for one entry (`include=`, `chain=`, `max_h_centroid=`) |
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

- **Model 1, first alternate conformation, polymers only.** Ligands and water are left out of
  everything, including solvent accessibility.
- **Hydrogens are built, never read from the file**, so X-ray and NMR entries are treated alike.
  N–H bonds are 1.01 Å (nuclear position), and names follow the PDB/IUPAC convention used by BMRB.
  Built positions are within 0.17 Å of the deposited hydrogens of NMR entry 1L2Y
  (`tests/test_geometry.py`). The donor N is stored with every contact, so distances can be
  recomputed for another bond length.
- **Ambiguous donors are flagged** in `ambiguity`, not dropped:
  - `amide_flip`: Asn/Gln amides may be flipped in the model. Asn/Gln/His flips are not
    corrected; Reduce is not run.
  - `his_tautomer`: both His ring N–H are listed.
  - `rotor`: the Lys NH₃⁺ is placed staggered.

  The statistics endpoints leave ambiguous donors out unless `exclude_ambiguous` is false.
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
docker compose run --rm --no-deps api python -m pytest
```

Run locally without Docker (PISCES lists go to `$REBOXITORY_DATA/pisces` unless
`REBOXITORY_PISCES_DIR` is set):

```sh
REBOXITORY_DATA=./data PDB_ARCHIVE=/path/to/mirror reboxitory ingest --limit 50
REBOXITORY_DATA=./data reboxitory serve
```

A change to the processing that changes the tables should bump `PIPELINE_VERSION` in
`reboxitory/__init__.py`, so the next ingest reprocesses every entry.
