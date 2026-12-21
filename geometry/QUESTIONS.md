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
| 15 | Estimate side-chain order parameters. | `bond_order` (ensemble S²), `rci_residues` | Ensemble spread, not dynamics; measured S² not loaded; no side-chain RCI (§7) |
| 16 | Sort all buried side-chains into X-ray side-chain rotamer libraries. Show the chemical shift distribution and intra residue NOEs for each rotamer. | `sidechains` (χ, p/t/m), `groups`, `distance_restraints` | Bins, not a library; restraint files are not peak lists (§6, §7) |
| 17 | Generate a table of chemical shift differences where all random coil, next neighbor and secondary structure contributions are removed. All remaining shifts should be explained by ring currents, hydorgen bonds and elactrostatics | `shift_random_coil`, `shift_statistics` (by DSSP), `proton_shift_terms`, `proton_field_shifts` | The largest gap: unscreened field, no peptide-group anisotropy, no referencing check (§1, §3) |
| 18 | Look at protonation state of all histidines and compare to assigned chemical shifts. Are all single protonated histidines in a NMR structure protonated at the same position? How many histidines are in metal coordination sites? Is there a correlation with chemical shifts? | `protonation` (every model, deposited and Reduce's), `metal_coordination`, shifts | Deposited states reflect software templates; no shift-based tautomer indicator; no pKa (§6) |
| R | Are ring flips in slow exchange explained by ring currents? | `ring_protons`, `proton_shift_terms`, `shift_pairs` | As 2 and 14 |

## Using these as tests

Each question should stay answerable by one tool call or one SQL statement through
`query_structure_geometry`. When a table changes, write the query for the affected questions
against the test release (`tests/`), and keep a worked query per question in the documentation
once the first full release exists (TODO K).
