# Scientific caveats: summary and recommended changes

The full list of caveats is in [README.md](README.md#scientific-caveats-and-known-problems). This
is the short version, grouped by cause, with what we recommend doing about each. Question numbers
(Q1–Q18) are those of [QUESTIONS.md](QUESTIONS.md).

**The rule the recommendations follow.** The tool exists so that users filter by their own
criteria. So a caveat is not fixed by choosing for the user. It is fixed by one of:

1. **a column to filter on** (a flag, a quality measure, an estimate of an error), never applied;
2. **an alternative stored beside the default** (another calibration, another model of the same
   effect), chosen in the query;
3. **a missing ingredient computed**, where today the answer is silently incomplete.

Literature below is named from memory to point at the method. Per this project's rule, every
constant must be read from the source before it goes into a table.

## Priorities

| | Change | Kind | Unlocks | Size |
|---|---|---|---|---|
| 1 | Describe each shift list: sample kind, labelling, referencing offset estimate (§1) | filter columns | Q1, 5, 6, 10–14, 17 | medium |
| 2 | Electric field stored by source and with screened alternatives (§3) | alternatives | Q17, 14 | medium |
| 3 | Peptide-group anisotropy factor per proton (§3) | missing ingredient | Q1, 17 | medium |
| 4 | Deposited hydrogens for NMR entries; flips per model (§2) | alternative + flag | Q10, 12, 18, 8 | medium |
| 5 | Ligand, heme and nucleic-acid rings and charges (§3; already decided; rings done, heme macrocycle too; charges open) | missing ingredient | Q14, 17, 10, 11 | large |
| 6 | Every structure partner, with what differs; local fits (§7) | filter columns | Q4 | small |
| 7 | Accessibility with ligands, and over the models of an ensemble (§5) | alternatives | Q3, 6, 7, 8, 11 | small–medium |
| 8 | Named rotamers and probabilities beside the χ angles (§6) | alternative | Q16 | small |
| 9 | Validate against a benchmark before the first release is used (§10) | — | everything | medium |

## 1. BMRB shifts are taken as deposited

**Problem.** Every protein shift list is in: solid-state, denatured, paramagnetic, micelle-bound,
perdeuterated, mis-referenced. Statistics over them are inflated, a referencing offset looks like
secondary structure (Q5) or an "unusual" shift (Q1, Q6), and deuterium isotope shifts look like
secondary shift. The random-coil set is one set (disordered peptides at 5 °C), with reduced Cys
and trans Pro only.

**Recommend.**

- **Sample-kind columns on `bmrb_shift_lists`**, derived from tags already in NMR-STAR: sample
  state (solution, solid, micelle, ...) from the experiment and sample loops; denaturant (urea,
  guanidinium, SDS, TFE and their concentrations) from `Sample_component`; paramagnetic from the
  entity/assembly tags and from metal components; isotope labelling including ²H from
  `Sample_component.Isotopic_labeling`; pressure. Each is a column with its raw text kept, like
  the pH columns are now. Nothing is excluded.
- **A referencing offset estimate per list and nucleus** as columns (`ref_offset_c`, `_n`, `_h`,
  with the number of residues behind it and a confidence), never applied to the shifts. The
  established approach is LACS (Wang & Markley 2005: the offset from the intercept of Cα/C′/Hα
  secondary shift against Cα − Cβ) and PANAV (Wang et al. 2010); simpler, the median secondary
  shift of the list against the archive. A view then gives corrected shifts for those who want
  them. This is the decided "flag, don't exclude" (TODO, Decisions F). Done 2026-12-21 with PANAV
  (`bmrb_shift_referencing`, per list and chain; 13C and 15N only, no 1H offset).
- **Outlier scores per shift**: z-score against `shift_statistics` for its residue and atom, so
  "unusual" (Q1, Q6) is a `WHERE` clause with the user's threshold.
- **`shift_statistics` over a filtered subset** as well as `all` (solution, diamagnetic, no
  denaturant, offsets within a tolerance), as BMRB's own filtered statistics are.
- **Random coil**: the alternative sets already decided (Schwarzinger and POTENCI: done 2026-12-21); a
  `cys_state` (reduced, disulfide, metal-bound) from the mapped structure and from the entry's
  bond loop, with oxidised-Cys reference values (Sharma & Rajarathnam 2000 is the usual source for
  the Cβ rule); cis/trans Pro from the structure's ω; a deuterium isotope correction table
  (Maltsev, Ying & Bax 2012) applied in a view only when the list is perdeuterated.
- **A per-residue disorder score** for Q5 built from the secondary shifts of several nuclei
  (the neighbour-corrected secondary chemical shift idea of ncSPC or CheSPI), stored as a number,
  so "close to random coil" stays a threshold the user sets. RCI is already there as a second
  opinion.

## 2. Hydrogens are Reduce's

**Problem.** Reduce's hydrogens replace the deposited ones, including in NMR entries, where the
deposited ones were refined against NOEs. Reduce may flip Asn/Gln/His (which swaps the two NH₂
protons of Q12 and changes the His tautomer of Q18); flips are recorded for model 1 only; rotor
hydrogens (OH, SH, NH₃⁺) are one arbitrary choice; oversized entries have only N–H and aromatic
C–H.

**Recommend.**

- **For entries deposited with hydrogens, keep theirs**, and add Reduce's only where missing, or
  compute both and tag rows with `h_source` (`deposited`, `reduce`). For NMR structures the
  deposited hydrogens are the structure; Reduce's are a second opinion. The restraint tables
  already work this way.
- **Record flips per model** (or apply model 1's decision to every model), so an ensemble is
  internally consistent.
- **For rotor hydrogens, store the range, not one position**: for a hydroxyl, the best
  donor-hydrogen-acceptor angle achievable by rotating about the C–O bond (computed from the heavy
  atoms) beside the angle with Reduce's hydrogen. Then Q10 can ask "could donate" and "does
  donate in Reduce's model" separately.
- Run large entries through Reduce chain by chain with their neighbours, rather than falling back
  to built hydrogens.

## 3. Shift terms are incomplete and the field is unscreened

**Problem.** `proton_shift_terms` has ring currents (protein rings only, own residue's ring left
out) and a vacuum Coulomb field with full charges on every charged side chain within 15 Å, cut
off atom by atom, with nothing on ligands, metals or nucleic acids. It has no peptide-group
anisotropy and no hydrogen-bond term. For Q17 the remainder after random coil cannot be expected
to be explained by what is there, and `delta_el` is dominated by distant unscreened charges.

**Recommend.**

- **Store the field by source and by model of screening, as columns**, and let the calibration
  view pick: (a) partial charges of backbone and neutral side chains, (b) formal-charge groups
  (Asp, Glu, Lys, Arg, His⁺, termini), (c) ligands, metals and nucleic acids once they have
  charges; each as vacuum Coulomb and with a distance-dependent dielectric (ε = r and ε = 4r are
  the common simple choices). Cut off by whole residue or charge group, not by atom. Case's
  coefficient was fitted with local polar groups, so (a) is the term it calibrates; (b) is what
  needs screening. Users then choose, and can see how much an answer depends on the choice.
- **Add the peptide-group magnetic anisotropy geometric factor** (McConnell's equation for the
  C=O and C–N bonds of nearby peptide groups and side-chain amides and carboxylates), stored per
  proton like the ring-current factor, with calibrations as table rows (Ösapay & Case 1991;
  Williamson & Asakura 1993). This is the largest missing term for HN and Hα and what makes Q17
  meaningful.
- **Hydrogen-bond term**: the geometry is already stored for HN and Hα; add a calibration view
  with a published distance dependence (the empirical 1/r³ forms used by Wagner, Pardi & Wüthrich
  1983 for HN and by SHIFTX) so the term has a ppm value under a named model.
- **Rings and charges of ligands, hemes and nucleic acids**: already decided (TODO, Decisions E,
  B+C). The own residue's ring and field are stored apart since 2026-12-21. Rings done
  2026-12-21: DNA/RNA bases with Case 1995's intensities; ligand rings perceived from the
  coordinates, intensity by size (an approximation), and a flag (`n_ligand_rings`,
  `d_nearest_ligand_ring`) for protons near them; porphyrins (hemes) by Cross & Wright 1985's
  five-loop Haigh–Mallion model (macrocycle and pyrroles, `delta_rc_porphyrin`). Still missing:
  charges on ligands, metals and nucleic acids.
- **His ring intensity by protonation state**, as two calibration rows where the source gives
  them, joined on `protonation`.
- **An ensemble-averaged view** (`proton_terms_mean`: factors averaged over models, and over the
  two sides of Phe/Tyr rings when asked), because a shift is compared with the average, not with
  model 1.
- State in the view's description, and keep stating, that it is a set of terms and not a shift
  predictor. A useful check on the whole is a column with a published predictor's value for the
  same proton (SHIFTX2 or SPARTA+ run at ingest, licence permitting): users could then ask where
  our terms and a full predictor disagree.

## 4. One assembly, first altloc, no crystal contacts

**Problem.** Context is the first assembly that lists the chain (4INS: a monomer, so the zinc
site is incomplete), assemblies over 2 M atoms fall back to the asymmetric unit, only the first
alternate conformation is used, and lattice neighbours are never there.

**Decided (user, 2026-12-21).** Keep the first assembly and document it (README, Methods); not
every assembly. **Recommend.** Add `altloc` and `occupancy` of the atoms used
as columns on `residues`/`groups`/`interactions` and a `has_altlocs` flag, so users can drop
disordered residues (Brandl's rule of occupancy 1 and B < 80 Å² then becomes a `WHERE`). Add a
per-residue `lattice_contact` flag (any atom of a symmetry mate within 4 Å, from the unit cell)
for X-ray entries: cheap with gemmi's neighbour search, and it lets users separate crystal
packing from the molecule's own contacts in Q3, Q8, Q11.

## 5. Solvent accessibility

**Problem.** Ligands, cofactors, ions and glycans are left out (a residue against a heme counts
as exposed); model 1 only; relative values use the Tien et al. (2013) maxima, which were not
derived with FreeSASA's radii.

**Recommend.** Store a second accessibility **with hetero groups present** (`sasa_complex`,
`rsa_complex`): the difference is itself useful (ligand-buried surface). For multi-model entries
store mean, minimum and maximum over models (or per model for `groups`, already planned).
Compute our own normalisation maxima from Gly-X-Gly tripeptides with the same FreeSASA settings,
keeping Tien's as a second column, so `rsa > 1` goes away and thresholds mean what they say. All
absolute areas stay, so any user normalisation remains possible.

## 6. Interactions, rotamers, protonation

**Problem.** Interactions are generous candidates (by design), but some chemistry is missing or
untyped: ligand and water N/O are donor and acceptor alike; Asp/Glu never donate; His is always a
cation candidate; salt bridges are protein–protein only; no π–π stacking; C–H···π criteria are our
own. Rotamers are 120° bins. Protonation states are templates (deposited) or a pH-less heuristic
(Reduce).

**Recommend.**

- **Type ligand atoms from the CCD**: donor if the component's atom carries hydrogens, acceptor
  from element and bonding, formal charge for salt bridges to phosphates, carboxylates and metals.
  That removes phosphate oxygens as "donors" and adds protein–ligand and protein–nucleic-acid salt
  bridges (Q11, Q13).
- **Keep ambiguity as columns, not decisions**: `acid_could_donate` for Asp/Glu within
  hydrogen-bond distance of an acceptor-only atom (a signature of a protonated acid);
  water-mediated contacts as a kind (`water_bridge`: two polar atoms sharing a water).
- Add `pi_pi` (ring pairs with centroid distance, interplanar angle and offset stored). The
  Brandl et al. (2001) C–H···π measurements are done (2026-12-21: `ch_pi`, `h_offset`).
- **Rotamers**: beside χ and the p/t/m letters, add the name and probability from a rotamer
  library, as columns: the backbone-dependent library (Shapovalov & Dunbrack 2011) for a
  probability given φ/ψ, and MolProbity's (Lovell et al. 2000; Top8000) for a name and an outlier
  flag. For ensembles, the fraction of models in each rotamer per residue, which also speaks to
  Q15.
- **Protonation**: add a predicted pKa per titratable group (PROPKA 3 is open source) as a
  column, so that with the shift list's pH a user can ask for groups expected to be charged; add
  the shift-based evidence for His where it exists (the ¹³Cδ2/¹³Cγ/¹⁵N shift patterns that
  distinguish the tautomers and the cation; the rule and its source to be chosen and cited), as
  `his_state_from_shifts`. Then Q18 compares three independent opinions: deposited, geometric,
  spectroscopic.

## 7. Ensembles, pairs of structures, restraints

**Problem.** Ensemble S² and RMSF measure the spread of the deposited models, which depends on
restraint density and protocol. `structure_pairs` keeps one non-NMR partner per method, chosen by
resolution, with one global superposition. Restraint violations depend on averaging and on
pseudo-atom corrections the files do not record.

**Recommend.**

- **Pairs (Q4)**: keep the best-resolution partner as the default row but add what a user needs
  to filter: number of sequence differences in the aligned region, whether either structure has
  ligands or metals the other lacks, the oligomeric states, the partner's resolution and R-free,
  crystal temperature. Add RMSD after a **local fit** (per domain where a domain assignment
  exists, or a sliding window) beside the global one, and a per-residue distance table for the
  pair. Consider all partners within the cluster above a resolution cutoff, flagged `best`,
  rather than one.
- **Order parameters (Q15)**: both S² variants (decided), BMRB's measured S² loaded (decided), the
  number of restraints per residue from the restraint tables as a column beside each ensemble
  measure (so spread from sparse restraints can be told from spread with dense ones), and the
  side-chain Random Coil Index (Berjanskii & Wishart 2013) if the program is available.
- **Restraints (Q16)**: store both the r⁻⁶-summed and the centre-averaged distance, and for
  prochiral pairs the violation under the swapped assignment as well, so each convention is a
  column. For Q16 note that restraint lists are not NOE peak lists: where BMRB entries carry peak
  lists (NMR-STAR `Peak` loops) those could be loaded later as the direct evidence.

## 8. Joining BMRB to PDB

**Problem.** The map is by sequence alignment: a mutant or another construct can match; every
chain of a homo-oligomer matches, multiplying rows; an `exact` link does not mean the same
conditions; "how many proteins" depends on what counts as one.

**Recommend.** Make the choices columns: `n_mismatches` and `is_identical_construct` on
`bmrb_entity_map`; a `representative_chain` flag (one chain per entity, the most complete) and a
view that averages the environment over the chains of an entity and over models; the structure's
experimental pH and temperature (`_exptl_crystal_grow`, NMR sample conditions in the PDB file)
beside the shift list's, so a mismatch is visible. For counting proteins, document the three
units (PDB entity, 95 % cluster, 30 % cluster) with a worked query each, since Q6 and Q7 change
several-fold between them.

## 9. Counting conventions in the PostgreSQL tools

**Problem.** "Slow exchange" is two different deposited values; identical values usually mean one
averaged signal entered twice; rings count once per list and copy; the pair tolerance of
`aggregate_shifts` (0) differs from the ring tool's thresholds; the tools report pH as deposited
while the geometry tables convert it. (Temperature bins were centred on multiples of the width in
kelvin, which did not give Q2's 0–10, 10–20 °C decades: fixed 2026-12-21, see TODO.)

**Recommend.** Give both tools the same default tolerance,
or name the difference in both descriptions. Offer `count_unit` (`ring per list`, `distinct
residue`, `entry`) in the ring tool so the unit is chosen, not inferred from three numbers. Bring
the tools' pH in step with `bmrb_shift_lists.ph` by returning both (`ph`, `ph_deposited`), which
is the open question in TODO (F).

## 10. Nothing has been validated at scale

**Problem.** No release has been built from the whole PDB with Reduce and DSSP, and the terms
have been checked only on single cases (Trp-cage).

**Recommend, before results are quoted.** (a) The full run, with the failure and fallback rates
reported in `release_info`. (b) A fixed benchmark in the repository's tests: a few dozen
well-studied proteins with high-resolution structures and complete, well-referenced shifts
(the SHIFTX2 or SPARTA+ training sets are the usual choice), on which each term's correlation
with the secondary shift is recorded per release, so a change that makes the terms worse is
seen. (c) For each of the questions in QUESTIONS.md, one worked query and its answer on the
release, reviewed by someone who knows the expected order of magnitude (N–H···π frequencies from
the literature, the fraction of slow rings, the NMR–X-ray RMSD distribution). (d) Known answers as
regression tests: the zinc site of insulin, the heme pocket of myoglobin, a disulfide-rich toxin,
an IDP.
