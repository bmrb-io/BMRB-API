# Interpreting the results

The tools count what was deposited, by rules that are parameters wherever possible. This page lists
what to know before reading a count as a finding. Each result's {ref}`provenance <provenance>` says
which rules and data it used.

## Chemical shifts and conditions

**Slow ring flips** (`aromatic_ring_flip_stats`)
: "Slow" means only that the deposited shifts of the two sides of a Phe or Tyr ring differ by more
  than a threshold (by default 0.02 ppm for ¹H and 0.2 ppm for ¹³C, on any one of the δ or ε pairs). No
  exchange rate is measured. Identical values on both sides usually mean one averaged signal entered
  twice, and a ring with a value for one side only is left out of `fraction_slow` unless
  `single_value` is `fast`. Rings are counted once per shift list and per copy of the entity, so
  entries with several conditions, and homo-oligomers, count more than once (see `distinct_residues`
  and `entries`). Ambiguity codes are missing for many shifts, and are not used unless
  `ambiguity_codes` is given.

**Pairs in `aggregate_shifts`**
: These use `identical_tolerance_ppm`, 0 by default, which is stricter than the ring tool's
  thresholds: the two tools can disagree on the same data until the tolerances are set alike.

**Outliers in `aggregate_shifts`**
: Values are used as deposited, and a few are far outside any real range (a backbone ¹H at 131 ppm).
  They set `min` and `max` and can distort `mean` and `stddev`. The median and the percentiles (`p05`,
  `p25`, `p75`, `p95`) barely feel them.

**What is counted, and how to narrow it** (`get_shift_records`, `aggregate_shifts`, `aromatic_ring_flip_stats`)
: Everything deposited counts unless the request filters it out: solid-state, denatured, paramagnetic and
  mis-referenced lists too. These filters are all off by default. A result that used any says, under
  `filters_applied`, what each one left out on its own.

  - `entry_set: "filtered"` uses the entries behind the *filtered* tables of BMRB's
    [chemical shift statistics](https://bmrb.io/ref_info/csstats.php), and gives the same numbers. It leaves
    out entries with an aromatic ligand or a paramagnetic molecule, or with any shift more than 8 standard
    deviations from the mean or outside fixed limits. An entry is left out whole, so this drops about a
    fifth of protein shifts. It is meant for reference values, not for counting what is in the archive.
  - `exclude_misreferenced` leaves out protein shift lists that PANAV
    ([Wang, Wang & Wishart 2010](https://doi.org/10.1007/s10858-010-9407-y)) finds off by at least 1 ppm for
    C, CA or CB, or 2 ppm for N. This is an estimate, and an unusual protein can be flagged wrongly. The
    shifts themselves are never corrected. `get_experimental_conditions` gives the offsets.
  - `sample_states`, `folding_states` and `paramagnetic` go by what the depositors wrote, sorted into
    classes. Where an entry doesn't say, the class is `unknown`, which is kept only if it is asked for.
    Folding state is blank for about a quarter of molecules, so look at how many are unknown before
    drawing conclusions from the rest.

**Conditions**
: Normalised from free text. Temperatures are in K (°C converted; ranges and unrecognised units are
  null; values under 150 K are flagged, not corrected). pH is the H₂O equivalent in every tool, and
  `ph_range` and pH groups use it. A pH-meter reading in D₂O (pH*: labelled so, or labelled pH in a
  shift list whose samples are all at least 90 % D₂O) is converted by Krężel & Bal (2004),
  pH = 0.929 pH* + 0.42; a pD is first taken back to its pH*, pD − 0.40 (Glasoe & Long 1960). The
  value as deposited is beside it (`ph_deposited`), with what it was read as (`ph_scale`: pH, pH* or
  pD); `get_experimental_conditions` also gives the deposited type and units and whether the scale
  was assumed from the solvent. The correction is at most about half a pH unit. The structure
  geometry table `bmrb_shift_lists` applies the same rule. A sample condition list with several
  pH or temperature values repeats its shifts in `get_shift_records`. Field strengths are parsed to ¹H
  MHz; a shift list that links no experiments is given every spectrometer of its entry
  (`field_strength_source` says so).

**Temperature bins** (`group_by: temperature` in `aggregate_shifts` and `aromatic_ring_flip_stats`)
: Bins are `temperature_bin_k` wide and start at `temperature_bin_origin_k` (default 273.15 K, 0 °C),
  so 10 K bins are 0–10 °C, 10–20 °C and so on. A bin includes its lower edge, not its upper.
  Temperatures are first rounded to the nearest 0.5 K from the origin, so one recorded as 303 K and one
  recorded as 30 °C (303.15 K) fall in the same bin. Each group gives its edges as
  `temperature_k_from`/`temperature_k_to` and `temperature_c_from`/`temperature_c_to`.

**Differences between two entries** (`compare_shifts`)
: Differences are the compared entry minus the reference. Two entries of the same molecule often differ by a
  constant for each nucleus (referencing, pH, temperature): `warnings` says when they seem to, and
  `csp_offset_removed` is the combined difference without it. A "bound" entry can also hold the free form's
  values unchanged, which `warnings` points out. A difference shows that the surroundings of an atom changed,
  not that it touches the partner.

**Sequence relations** (`find_related_entries`, the `blast` links of `get_pdb_links`)
: These are by sequence similarity: a related entry or structure can be a mutant, a fragment, a
  complex or another state of the protein.

(structure-geometry)=
## Structure geometry

The structure geometry tools read tables computed from PDB structures, with hydrogens added by
[Reduce](https://github.com/rlabduke/reduce):

- secondary structure (DSSP), solvent accessibility, aromatic rings, N-H groups and N-H...ring
  contacts;
- interactions: hydrogen bonds, salt bridges, metal sites, disulfides, X-H...π and cation-π;
- side-chain groups, rotamers and protonation states;
- for every proton: ring-current factors, the electric field along its bond and its hydrogen-bond
  geometry, with published calibrations that turn them into ppm;
- NMR ensembles: per-residue spread, order parameters of the deposited models, comparisons with
  crystal structures of the same protein;
- RNA and DNA, alone or with protein: base stacking (on bases, aromatic side chains and Arg) and
  hydrogen bonds, in every model;
- NMR restraints (distances, torsion angles, RDCs) measured in every model.

The same database holds BMRB's protein chemical shifts with their conditions, random-coil and
statistical reference shifts, the Random Coil Index, BMRB's RNA and DNA shifts (without reference
values), and maps from BMRB entities and residues to PDB chains and residues, so a shift can be joined to the geometry around its atom in one SQL query.

These are building blocks, not predictions: the tables store geometry and generous candidate lists,
and the criteria, calibrations and choice of structures are the caller's. What is and isn't modelled,
and how far the numbers can be trusted, is listed under "Scientific caveats and known problems" in the
[geometry service's README](https://github.com/bmrb-io/BMRB-API/blob/master/geometry/README.md#scientific-caveats-and-known-problems).

### Sets of chains

The statistics tools (`count_nh_pi_contacts`, `residue_exposure_stats`) count over one set of chains,
chosen with `set_name`:

`pisces` (the default)
: A non-redundant set of high-resolution X-ray chains from
  [PISCES](https://dunbrack.fccc.edu/pisces/): at most 25 % sequence identity, 2.0 Å resolution or
  better.

`cluster95` and `cluster30`
: One representative chain per RCSB sequence cluster at 95 % or 30 % sequence identity. The
  representative is chosen X-ray first, then EM, then NMR, then by best resolution, then by the most
  modelled residues. Unlike `pisces`, these include NMR and EM structures.

`bmrb`
: The chains of PDB structures linked to BMRB entries (redundant: many entries per protein).
  `bmrb_match_types` chooses which links: `exact` (deposited with the BMRB entry, the default), or also
  `author` (named by the depositors).

`null`
: Every processed chain, redundant ones included.

The choice changes the answer, so it is reported in the result's provenance. For example:

```bash
curl -X POST https://api.bmrb.io/v2/tools/count_nh_pi_contacts \
     -H 'Content-Type: application/json' \
     -d '{"set_name": "cluster30", "group_by": ["ring_name"]}'

curl -G https://api.bmrb.io/v2/tools/residue_exposure_stats \
     --data-urlencode set_name=pisces --data-urlencode residues=TRP --data-urlencode histogram=true
```

### SQL

`query_structure_geometry` without arguments lists every table with a one-line summary and its columns.
With `tables`, it describes those tables in full: what a row is, what is left out, and the meaning and
unit of each column. Read that before querying a table. With `sql`, it runs one read-only `SELECT` (in the [DuckDB](https://duckdb.org/docs/sql/introduction) dialect). The table
`release_info` says how the current release was built: tool versions, parameters, sets and row counts.
