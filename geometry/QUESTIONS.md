# The questions this was built to answer

The design and test reference: the users' example questions, as they were asked, with where the
answer comes from and what limits it today. A change to the tables or tools should make at least
one of these easier or more trustworthy, and should not take a criterion out of the caller's
hands: the aim is **broad queries over BMRB and structure data, filtered by the user's own
criteria**.

Numbers match the table in [TODO.md](TODO.md#the-questions). "Limits" points at
[SCIENCE.md](SCIENCE.md), which summarises the caveats and proposes the changes.

| # | Question (as asked) | Answered from | Main limits today (SCIENCE.md §) |
|---|---|---|---|
| 1 | In PDB, how many protein amide NH groups are positioned close enough to an aromatic ring to form a hydrogen bond with the aromatic p-pi orbitals? How many of them have unusual amide proton chemical shifts? | `count_nh_pi_contacts`; `contacts` ⨝ `bmrb_shifts_mapped`, `shift_random_coil`, `proton_shift_terms` | "Unusual" needs a reference: no referencing check, no sample-kind filter (§1); protein rings only (§3) |
| 2 | In BMRB, how many TYR and PHE rings are in slow exchange? How many per decade of temperature (e.g. 0-10 C, 10-20 C, 20-30C, 30-40 C)? | `aromatic_ring_flip_stats` (`group_by: temperature`, `temperature_bin_k: 10`: bins 0-10 °C, 10-20 °C, ... from `temperature_bin_origin_k`, default 0 °C) | "Slow" = two different deposited values (§9) |
| 3 | In PDB, how many aromatic rings are surface-exposed? | `residue_exposure_stats`; `residues.rsa_*`, `groups` | Ligands left out of SASA; model 1; normalisation (§5) |
| 4 | In PDB, How many NMR structures have corresponding X-ray structures? What is the distribition of backbone RMSD among the NMR and corresponding X-ray structures? | `structure_pairs` | One partner chosen by resolution; global fit only (§7) |
| 5 | In BMRB how many entries have X (% or number) residues with chemical shifts close to random coil? - detect IDPs or IDRs. | `shift_random_coil`, `rci_residues` | Referencing offsets look like structure; one random-coil set; denatured samples not marked (§1) |
| 6 | In PDB, how many proteins have cysteine residues that are not involved in a disulfide bond? How many of these are solvent-exposed? Of those, how many are coordinated to a metal atom? Is there anything unusual about the 13C-beta carbon and 1H-beta proton chemical shifts for these cysteine residues? | `interactions` (disulfide, metal), `metal_coordination`, `groups`, `protonation`; shifts through the map | Random-coil Cys is reduced only (§1); counting "proteins" needs `entity_clusters` (§8); first assembly (§4) |
| 7 | In PDB, how many proteins have 5 or fewer Tyr residues? Of those, how many are at the surface vs. buried? | `entities`, `residues`, `entity_clusters` | SASA limits (§5); what one "protein" is (§8) |
| 8 | Val/Leu/Ile: How many Methyl groups are solvent exposed? How many methyl groups are not within 5A to a proton of another amino acids side-chain? | `groups` (`sasa_assembly`, `d_sc_h`, `n_sc_h_5`) | Model 1 only; needs Reduce's hydrogens; first assembly (§2, §4, §5) |
| 9 | In PDB, how many proteins have residues clustered in a manner similar to the active site of DHFR? | Not here: the RCSB's 3D Motif Search (the server instructions point to it) | — |
| 10 | Thr: how many Thr side-chain O-H are in interactions as for example i) clasical hydrogen bonds ii) OH/pi interaction with aromatic rings iii) water hydrogen bonds iv) matal coordination? Correlate with CB-HB chemical shift (absolute, delta random coil). Ser, Tyr: same query for OH | `interactions` (`hbond`, `xh_pi`, `metal`), shifts through the map | Hydroxyl H is a rotor: judged by heavy atoms; water and ligands untyped; ligand rings absent (§2, §6) |
| 11 | How many Arg, Lys are froming salt bridges? How many Arg/Lys are not solvent exposed and not forming salt bridges? Chemical shift distribution of all non-solvent exposed Arg/Lys. | `interactions` (`salt_bridge`), `groups` | No ligand, phosphate or nucleic-acid partners; SASA without ligands (§5, §6) |
| 12 | Asn,Gln: How many NH2s are solvent exposed? How many NH2s are in hydrogen bonds? Correlate these geometric parameters with chemical shifts. (CH2 group next to NH2, NH2 shifts (absolute, delta), difference of the 2 proton shifts in NH2 group) | `groups`, `interactions`, `shift_pairs` | Reduce may flip the amide against the deposited NMR model, which swaps the two protons (§2) |
| 13 | Glu,Asp: Search buried hydrogen bonded and salt bridges. Correlate with chemical shifts | `interactions`, `groups`, shifts | Always treated as deprotonated; pH of the shifts against the structure's (§6, §8) |
| 14 | Find all atoms with ring current shifts > X ppm. Compare to chemical shifts. | `proton_shift_terms` (three calibrations) | Protein rings only, own residue's ring left out, per-model values not averaged (§3) |
| 15 | Estimate side-chain order parameters. | `bond_order` (ensemble S²), `bmrb_order_parameters` (measured), `rci_residues` | Ensemble spread is not dynamics; measured side-chain S² are few (methyls, a few hundred lists); no side-chain RCI (§7) |
| 16 | Sort all buried side-chains into X-ray side-chain rotamer libraries. Show the chemical shift distribution and intra residue NOEs for each rotamer. | `sidechains` (χ, p/t/m), `groups`, `distance_restraints` | Bins, not a library; restraint files are not peak lists (§6, §7) |
| 17 | Generate a table of chemical shift differences where all random coil, next neighbor and secondary structure contributions are removed. All remaining shifts should be explained by ring currents, hydorgen bonds and elactrostatics | `shift_random_coil`, `shift_statistics` (by DSSP), `proton_shift_terms`, `proton_field_shifts` | The largest gap: unscreened field, no peptide-group anisotropy, no referencing check (§1, §3) |
| 18 | Look at protonation state of all histidines and compare to assigned chemical shifts. Are all single protonated histidines in a NMR structure protonated at the same position? How many histidines are in metal coordination sites? Is there a correlation with chemical shifts? | `protonation` (every model, deposited and Reduce's), `metal_coordination`, shifts | Deposited states reflect software templates; no shift-based tautomer indicator; no pKa (§6) |
| 19 | (From a session on protein-RNA complexes, December 2026, as are 20 to 22; reworded.) Which side chains stack on the RNA's bases, and in how many of the NMR models? | `base_stacking` | Rings and Arg planes only, no ligands; the models' spread depends on the restraints used |
| 20 | Which protein-RNA hydrogen bonds are in the models, and in how many of them? | `nucleic_hbonds` | No water-mediated ones |
| 21 | How do the shifts of the protein and the RNA change when the complex forms? | `compare_shifts` (MCP); `bmrb_shifts`, `bmrb_nucleic_shifts` | Few complexes have their free form in BMRB; offsets between lists |
| 22 | Which of the NMR restraints are protein-RNA hydrogen bonds? | `distance_restraints` (README, NMR restraints) | About half of the NMR protein-RNA structures have only an original `.mr` file, which is not read |
| R | Are ring flips in slow exchange explained by ring currents? | `ring_protons`, `proton_shift_terms`, `shift_pairs` | As 2 and 14 |

## Using these as tests

Each question should stay answerable by one tool call or one SQL statement through
`query_structure_geometry`. When a table changes, write the query for the affected questions
against the test release (`tests/`), and keep a worked query per question in the documentation
once the first full release exists (TODO K).

## First run against a full release (2026-12-21)

Release `20261211T131128Z` (pipeline 4, Reduce 4.17, mkdssp 4.4.10): the default sets, 19,829
PDB entries, not `--all`. Asked through the live MCP server. "Plausible" means the numbers agree
with what is known or behave as they physically should; it is no proof the tables are right.

| # | Asked | Result | Verdict |
|---|---|---|---|
| 1 | `count_nh_pi_contacts` (defaults, PISCES); HN minus random coil, with and without a contact | 3,073 of 2.13 M backbone N-H (0.14 %); TYR > PHE > TRP > HIS. HN with a contact: mean −0.37 ppm, 20 % below −1 ppm (others: 0.00, 5 %) | plausible |
| 2 | `aromatic_ring_flip_stats`, 10 K bins from 0 °C | slow fraction 6.3 % (0–10 °C), 4.4 %, 4.6 %, 3.2 %, 2.8 %, 1.9 % (50–60 °C) | plausible: falls with temperature |
| 3 | `residue_exposure_stats` (defaults) | exposed (RSA ≥ 0.25, assembly): HIS 41 %, TYR 19 %, TRP 15 %, PHE 13 % | plausible |
| 4 | `structure_pairs`, NMR vs best X-ray | **bug found**: 18 % of pairs weren't the same sequence (RCSB clusters join domains; fixed in `aa45949`, needs a rebuild). With ≥ 90 % identity: 1,246 NMR entries, core backbone RMSD median 1.6 Å (quartiles 1.1, 2.6) | plausible after the fix |
| 5 | `shift_random_coil`: lists whose CA and CB are within 0.5 ppm of random coil | ≥ 80 % of residues: 513 lists, 450 entries | plausible |
| 6 | Cys by disulfide / metal (SG ≤ 2.6 Å) / free, with Cβ shifts | Cβ median 40.9 ppm disulfide, 31.1 metal, 28.4 free buried, 28.1 free exposed | plausible: the shifts confirm the classes |
| 7 | cluster30 representatives with 1–5 Tyr | 6,260 proteins; 36 % of their Tyr exposed (19 % in proteins with more) | plausible |
| 8 | `groups` methyls of Val/Leu/Ile (PISCES) | 20–25 % with SASA > 10 Å²; under 1 % with no other side-chain H within 5 Å | plausible (packed) |
| 9 | (redirect to RCSB motif search) | – | – |
| 10 | Ser/Thr/Tyr OH partners (PISCES) | donates to protein 46–63 %, water ~59 %, nothing ~10 %. OH-π 16–24 % at the stored loose cutoffs: apply criteria | plausible |
| 11, 13 | buried (group SASA < 5 Å²) Arg/Lys/Asp/Glu: salt bridge or H-bond | 55–70 % in a salt bridge, 97–99.7 % paired with water included | plausible (buried charges are paired) |
| 12 | Asn/Gln NH2 proton difference vs NH2 H-bond to protein | median ~0.69 ppm either way; > 1 ppm: 16.5 % vs 9.3 % (Asn) | plausible |
| 14 | HA ring-current shift (default calibration) vs HA minus random coil | predicted ≤ −1.0: observed −0.73; −1..−0.5: −0.27; ±0.1: −0.03; > 0.1: +0.14 | plausible: monotonic, observed about half the predicted |
| 15 | `bond_order` S² by vector, core vs not | core ~0.96 (N-H, CA-HA), Leu methyls 0.74; outside the core ~0.2 | plausible (model spread, not measured S²) |
| 16 | buried Leu/Ile/Val by rotamer; Leu Cδ1−Cδ2 by rotamer | Leu mt > tp, Ile mt > mm, Val t; Cδ1−Cδ2 +1.75 ppm (mt), −0.23 (tp) | plausible in sign; compressed against the ±5 ppm of the pure rotamers |
| 17 | (as 14, other atoms) | N-H field still has no calibration | partly |
| 18 | His: Reduce tautomer across models; 13C by tautomer | 27 % of His keep one state in every model; Cδ2/Cε1/Cγ medians the same for HID, HIE, HIP (within 0.5 ppm) | **not usable**: Reduce's tautomers don't track the solution state |
| R | Phe/Tyr HD1/HD2: split vs predicted side difference | ~2.4 % split whatever the prediction; among 790 split rings r = 0.01 (also for X-ray structures and splits > 0.15 ppm) | **no signal**, not a bug: the ring protons' own shifts do track their ring current (r = 0.30); the side difference is below what the terms resolve (TODO, E) |

Problems besides the result columns:

- `/v1/sql` provenance named no tables for queries with `JOIN ... USING` (fixed in `aa45949`).
- `aromatic_ring_flip_stats` and the other server tools already had the new temperature bins live.
- 1DQG's C-terminal O and OXT are 15 Å apart in the file: one salt-bridge row at 15 Å.
- The proton-terms view times out when self-joined over everything; restrict it to the
  structures needed first (`pdb_id IN (...)`), and pivot with `FILTER` rather than joining twice.
