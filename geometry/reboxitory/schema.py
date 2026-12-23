""" The tables: their columns, types and meaning. The one place they are defined.

The ingest writes these columns, the release database is built from them, and the API serves
these descriptions at /v1/tables, so a column documented here is a column that exists.

The core tables are here; each stage in reboxitory/stages/ defines its own, which are added to
TABLES when the stage is enabled. A table definition has:
  description  what one row is
  columns      [(name, pyarrow type, description), ...]
  order        the ORDER BY of the release table (optional)
  per_entry    for tables the ingest writes per entry: whether GET /v1/entries/{pdb_id} includes the
               table when the caller doesn't choose (optional; default False)
"""

import pyarrow as pa

from reboxitory.columns import B, F, I, LS, RESIDUE_KEY, S, TS, prefixed as _prefixed


TABLES = {
    'entries': {
        'order': 'pdb_id',
        'description': 'One row per PDB entry that was processed, whether or not it succeeded.',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('status', S, '"ok"; "error" (see error); or "skipped": no protein or nucleic acid chains, or only a '
                          'backbone trace, so nothing to process. Entries not "ok" have no rows in the other tables.'),
            ('error', S, 'Why processing failed, or why the entry was skipped. For "ok" entries, what went '
                         'partly wrong: DSSP failed, or the entry was too large for Reduce, so its hydrogens were '
                         'placed without it (hydrogens "built").'),
            ('method', S, 'Experimental method(s) (_exptl.method), such as "X-RAY DIFFRACTION" or "SOLUTION NMR".'),
            ('resolution', F, 'Resolution in Å, for diffraction and EM entries.'),
            ('title', S, 'Entry title (_struct.title).'),
            ('deposition_date', S, 'Date of the initial deposition, YYYY-MM-DD.'),
            ('n_models', I, 'Models in the file.'),
            ('n_models_used', I, 'Models processed: ring_protons and proton_terms have every one; the other tables model 1.'),
            ('hydrogens', S, '"reduce" (Reduce -NUClear -FLIP added them, and flipped Asn/Gln/His where it chose to) or '
                             '"built" (N-H and aromatic C-H placed on the heavy atoms; nothing flipped).'),
            ('n_protein_chains', I, 'Protein polymer chains in the asymmetric unit. 0 for an entry with nucleic acid '
                                    'only: it has no rows in the tables about protein chains.'),
            ('n_nucleic_chains', I, 'RNA and DNA chains in the asymmetric unit (nucleic_chains).'),
            ('dssp_ok', B, 'Whether DSSP ran; when false, residues.dssp is null for the entry (without protein, '
                           'it is not run).'),
            ('source_file', S, 'The mmCIF file, relative to the archive root.'),
            ('source_mtime', TS, 'Modification time of that file when it was read.'),
            ('processed_at', TS, 'When the entry was processed.'),
            ('pipeline_version', I, 'Reboxitory processing version.'),
        ],
    },
    'chains': {
        'order': 'pdb_id, label_asym_id',
        'description': 'One row per protein polymer chain of every processed entry (model 1).',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('label_asym_id', S, 'mmCIF label_asym_id.'),
            ('auth_asym_id', S, 'Author chain ID.'),
            ('entity_id', S, 'mmCIF entity ID.'),
            ('n_residues', I, 'Residues modeled (with coordinates).'),
            ('sequence', S, 'One-letter sequence of the modeled residues (non-standard ones as their parent, or X).'),
            ('assembly_id', S, 'The biological assembly used for this chain\'s context (the first that contains '
                               'it), or "asym" when no assembly contains it.'),
            ('assembly_copies', I, 'Polymer chains in that assembly, counting symmetry copies.'),
        ],
    },
    'entities': {
        'order': 'pdb_id, entity_id',
        'description': 'One row per protein entity (distinct polymer molecule) of every processed entry that has a '
                       'modeled chain, with its full sequence as deposited, modeled or not. label_seq_id is the '
                       'position in this sequence, the same in every chain of the entity.',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('entity_id', S, 'mmCIF entity ID; chains.entity_id.'),
            ('description', S, 'The entity\'s name (_entity.pdbx_description).'),
            ('length', I, 'Residues in the full sequence.'),
            ('sequence', S, 'One-letter full sequence (non-standard residues as their parent, or X); the character '
                            'at position label_seq_id (from 1) is that residue.'),
            ('comp_ids', LS, 'The full sequence as residue codes (the first, where several are deposited at one '
                             'position).'),
            ('n_chains', I, 'Protein chains of this entity in the asymmetric unit.'),
        ],
    },
    'chain_sets': {
        'order': 'set_name, pdb_id, auth_asym_id',
        'description': 'Which chains belong to which named set. Statistics are taken over a set, so join to it '
                       '(on pdb_id, auth_asym_id) to restrict to non-redundant chains. The release\'s sets are '
                       'listed in /v1/status.',
        'columns': [
            ('set_name', S, 'The set: "pisces" (the PISCES list: X-ray, non-redundant), "cluster95" and '
                            '"cluster30" (one representative chain per RCSB sequence cluster at 95 or 30 % identity, '
                            'X-ray, EM or NMR; the rule is in entity_clusters\' description), "bmrb" (the chains of PDB '
                            'entities that BMRB entities map to), or one given to the ingest with --ids.'),
            ('pdb_id', S, 'PDB ID.'),
            ('auth_asym_id', S, 'Author chain ID.'),
            ('source', S, 'Where the set came from (file name or URL).'),
            ('length', I, 'Chain length, as the set lists it (PISCES); for cluster sets, chains.n_residues.'),
            ('method', S, 'Method, as the set lists it (PISCES); for cluster sets, entries.method.'),
            ('resolution', F, 'Resolution, as the set lists it (PISCES); for cluster sets, entries.resolution.'),
            ('r_factor', F, 'R-factor, as the set lists it (PISCES).'),
            ('r_free', F, 'Free R-factor, as the set lists it (PISCES).'),
        ],
    },
    'residues': {
        'per_entry': True,
        'order': 'pdb_id, label_asym_id, label_seq_id',
        'description': 'One row per amino acid residue of every protein chain (model 1, first alternate '
                       'conformation): secondary structure, backbone dihedrals, solvent exposure, and Reduce\'s '
                       'Asn/Gln/His flip decision.',
        'columns': RESIDUE_KEY + [
            ('complete', B, 'All heavy atoms of a standard residue are modeled (null for non-standard residues).'),
            ('dssp', S, 'DSSP secondary structure: H, G, I, P (polyproline II), E, B, T, S, or "-" for none.'),
            ('phi', F, 'Backbone phi, degrees (null at chain ends and breaks).'),
            ('psi', F, 'Backbone psi, degrees (null at chain ends and breaks).'),
            ('sasa_chain', F, 'Solvent accessible surface area of the residue in its chain alone, Å² '
                              '(heavy atoms, 1.4 Å probe, ProtOr radii).'),
            ('sasa_assembly', F, 'The same, in the biological assembly (other polymer chains and symmetry copies '
                                 'present; ligands and water left out).'),
            ('rsa_chain', F, 'sasa_chain relative to the residue type\'s maximum (Tien et al. 2013); can exceed 1.'),
            ('rsa_assembly', F, 'sasa_assembly relative to the maximum. Use this for "on the surface".'),
            ('mean_b', F, 'Mean B-factor of the residue\'s heavy atoms.'),
            ('reduce_flipped', B, 'Asn, Gln, His: Reduce flipped the side chain from its deposited orientation (the '
                                  'coordinates here are the flipped ones). Null for other residues, without Reduce, '
                                  'or where Reduce made no decision (see reduce_flip_category).'),
            ('reduce_flip_category', S, 'Reduce\'s category for that decision: K (keep), F (flip), X (uncertain: the '
                                        'orientations score within 0.5 of each other), C (both clash). Null where '
                                        'Reduce made none: the side chain is incomplete (amide or ring atoms missing), '
                                        'or its N is bonded to or overlapping another atom (a crosslink such as a '
                                        'lactam or lasso peptide, a covalent ligand, or a severe clash).'),
        ],
    },
    'rings': {
        'per_entry': True,
        'order': 'pdb_id, label_asym_id, label_seq_id, ring_name',
        'description': 'One row per aromatic ring (PHE, TYR, HIS, and TRP as TRP5 and TRP6) with all its atoms modeled.',
        'columns': RESIDUE_KEY + [
            ('ring_name', S, 'PHE, TYR, HIS, TRP5 (pyrrole) or TRP6 (benzene ring of the indole).'),
            ('ring_id', S, 'Identifies the ring within the entry: label_asym_id:label_seq_id:ring_name.'),
            ('cx', F, 'Ring centroid x, Å (asymmetric unit frame).'),
            ('cy', F, 'Ring centroid y.'),
            ('cz', F, 'Ring centroid z.'),
            ('nx', F, 'Unit ring normal x.'),
            ('ny', F, 'Unit ring normal y.'),
            ('nz', F, 'Unit ring normal z.'),
            ('planarity_rmsd', F, 'RMS distance of the ring atoms from their best plane, Å.'),
            ('dssp', S, 'DSSP code of the ring\'s residue.'),
        ],
    },
    'donors': {
        'per_entry': True,
        'order': 'pdb_id, label_asym_id, label_seq_id, donor_atom, h_atom',
        'description': 'One row per N-H: backbone amides (not Pro, not the first residue of a chain or after a '
                       'break) and side chain N-H of Trp, His, Asn, Gln, Arg and Lys. Hydrogens from Reduce (which '
                       'protonates His on one ring N or both), or placed on the heavy atoms (entries.hydrogens).',
        'columns': RESIDUE_KEY + [
            ('donor_atom', S, 'The N, such as "N" or "NE1".'),
            ('h_atom', S, 'The H (PDB/IUPAC name), such as "H" or "HE1".'),
            ('donor_id', S, 'Identifies the N-H within the entry: label_asym_id:label_seq_id:h_atom.'),
            ('donor_kind', S, '"backbone" or "sidechain".'),
            ('ambiguity', S, 'Null when the H position is settled. "amide_flip" (Asn/Gln: the side chain amide may be '
                             'flipped in the model), "his_tautomer" (His: which ring N is protonated is uncertain), '
                             '"rotor" (Lys NH3+: rotation not fixed by the heavy atoms). With Reduce, amide_flip and '
                             'his_tautomer mark only the residues whose flip it called uncertain (X) or clashing (C), '
                             'or made no decision on; without it, every Asn/Gln, and both His ring N-H.'),
            ('nx', F, 'N x, Å (asymmetric unit frame).'),
            ('ny', F, 'N y.'),
            ('nz', F, 'N z.'),
            ('hx', F, 'H x.'),
            ('hy', F, 'H y.'),
            ('hz', F, 'H z.'),
            ('dssp', S, 'DSSP code of the donor\'s residue.'),
        ],
    },
    'contacts': {
        'per_entry': True,
        'order': 'pdb_id, donor_label_asym_id, donor_label_seq_id, h_atom, d_hm',
        'description': 'One row per N-H and aromatic ring whose H is within the cutoff (6 Å) of the ring centroid, '
                       'in the biological assembly. The N-H is taken in its own chain\'s reference copy, and rings '
                       'in every copy of every chain of the assembly, so each symmetry-equivalent pair is stored '
                       'once. Same-residue pairs are left out. Filter on the measures to apply hydrogen bond '
                       'criteria.',
        'columns': [('pdb_id', S, 'PDB ID.'), ('assembly_id', S, 'The assembly the contact was found in.')]
        + _prefixed('donor_', [c for c in RESIDUE_KEY if c[0] != 'pdb_id'], 'Donor residue')
        + [
            ('donor_atom', S, 'The donor N.'),
            ('h_atom', S, 'The H.'),
            ('donor_id', S, 'donors.donor_id of the N-H.'),
            ('donor_kind', S, '"backbone" or "sidechain".'),
            ('donor_ambiguity', S, 'donors.ambiguity.'),
            ('donor_dssp', S, 'DSSP code of the donor residue.'),
        ]
        + _prefixed('ring_', [c for c in RESIDUE_KEY if c[0] != 'pdb_id'], 'Ring residue')
        + [
            ('ring_name', S, 'PHE, TYR, HIS, TRP5 or TRP6.'),
            ('ring_id', S, 'rings.ring_id of the ring.'),
            ('ring_dssp', S, 'DSSP code of the ring residue.'),
            ('ring_operator', S, 'The assembly operator that places the ring\'s copy, as named in the mmCIF.'),
            ('interchain', B, 'The ring is in another chain, or in another copy of the same chain.'),
            ('seq_sep', I, 'ring label_seq_id minus donor label_seq_id, for pairs in the same chain copy; else null.'),
            ('d_hm', F, 'H to ring centroid, Å.'),
            ('d_nm', F, 'N to ring centroid, Å.'),
            ('height', F, 'Distance of H from the ring plane, Å.'),
            ('offset', F, 'In-plane distance from the centroid to the point under H, Å.'),
            ('theta', F, 'Angle between centroid->H and the ring normal, degrees (0 = H straight over the centroid).'),
            ('angle_nhm', F, 'N-H...centroid angle at H, degrees (180 = N-H points at the centroid).'),
            ('angle_nh_normal', F, 'Angle between N->H and the ring normal pointing into the ring face, degrees '
                                   '(0 = N-H perpendicular to the ring, pointing into it).'),
            ('d_h_ring_atom_min', F, 'H to the nearest ring atom, Å.'),
        ],
    },
    'ring_protons': {
        'order': 'pdb_id, model, label_asym_id, label_seq_id, atom',
        'description': 'One row per aromatic C-H proton (Phe HD1/HD2/HE1/HE2/HZ, Tyr HD1/HD2/HE1/HE2, Trp HD1/HE3/HZ2/'
                       'HZ3/HH2, His HD2/HE1) of every model, with the Haigh-Mallion ring-current geometric factor G '
                       'from the other aromatic rings, summed by ring type. G (Å^-1) is the sum over ring bonds of the '
                       'signed triangle area S_ij times (1/r_i^3 + 1/r_j^3): positive over a ring face (shielded, '
                       'upfield), negative beside it in its plane. A ring-current shift is B * sum over types of '
                       'intensity(type) * g_<type>_<scope>, with B and the intensities of the calibration used, in '
                       'its sign convention. Rings within %g Å (centroid) count, except the proton\'s own residue\'s.'
                       % 15.0,
        'columns': [('pdb_id', S, 'PDB ID.'), ('model', I, 'Model number (1 for X-ray and EM entries).')]
        + [c for c in RESIDUE_KEY if c[0] != 'pdb_id'] + [
            ('atom', S, 'The proton, such as "HD1" (PDB/IUPAC and BMRB names).'),
            ('carbon', S, 'The carbon it is bonded to, such as "CD1".'),
            ('ring_name', S, 'The ring that carbon is in: PHE, TYR, TRP5, TRP6 or HIS.'),
            ('assembly_id', S, 'The biological assembly of the chain (chains.assembly_id).'),
            ('hx', F, 'H x, Å (asymmetric unit frame).'),
            ('hy', F, 'H y.'),
            ('hz', F, 'H z.'),
            ('n_rings', I, 'Rings counted, in the assembly.'),
            ('nearest_ring', S, 'The nearest of them: ring_id, then ":" and the assembly operator of its copy.'),
            ('d_nearest_ring', F, 'Proton to that ring\'s centroid, Å.'),
        ] + [('g_%s_%s' % (kind.lower(), scope), F,
              'Sum of G over the %s rings %s.' % (kind, 'of the proton\'s own chain copy' if scope == 'chain'
                                                   else 'of every chain copy in the assembly'))
             for kind in ('PHE', 'TYR', 'TRP5', 'TRP6', 'HIS') for scope in ('chain', 'assembly')],
    },
    'bmrb_links': {
        'order': 'entry_id, entity_id, pdb_id, match_type',
        'description': 'Links from BMRB entries to PDB entries, as BMRB lists them. They decide which entries are in '
                       'the "bmrb" set; bmrb_entity_map says which molecules they pair up.',
        'columns': [
            ('entry_id', S, 'BMRB entry ID, such as "5387".'),
            ('entity_id', S, 'BMRB entity ID, for a link found for one entity; null for a link of the whole entry.'),
            ('pdb_id', S, 'PDB ID.'),
            ('match_type', S, '"exact" (deposited together with the BMRB entry) or "author" (named by its '
                              'depositors).'),
            ('pdb_chain', S, 'For a link of one entity: the PDB chain, when BMRB records it.'),
        ],
    },
    'bmrb_entity_map': {
        'order': 'entry_id, entity_id, pdb_id, pdb_entity_id',
        'description': 'Which PDB protein entity each linked BMRB protein entity corresponds to, by aligning their '
                       'sequences. Every BMRB entity a link covers (all of the entry\'s, for an entry-level link) is '
                       'aligned to every protein entity of the PDB entry, and the pairs that align well are kept. '
                       'Use match_types to choose links: "exact" alone is the usual choice.',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('pdb_id', S, 'PDB ID.'),
            ('pdb_entity_id', S, 'PDB entity ID (entities.entity_id, chains.entity_id).'),
            ('match_types', LS, 'The kinds of link between the two entries that cover this pair: exact, author.'),
            ('bmrb_length', I, 'Residues in the BMRB entity sequence.'),
            ('pdb_length', I, 'Residues in the PDB entity\'s full sequence.'),
            ('n_aligned', I, 'Aligned residue pairs (end overhangs, such as tags, are not penalized).'),
            ('n_identical', I, 'Aligned pairs with the same residue (non-standard residues as their parent).'),
            ('identity', F, 'n_identical / n_aligned.'),
            ('bmrb_coverage', F, 'n_aligned / bmrb_length.'),
            ('pdb_coverage', F, 'n_aligned / pdb_length.'),
            ('best', B, 'The pair with the most identical residues among this BMRB entity\'s pairs in this PDB entry.'),
            ('alignment', S, 'CIGAR string of the alignment, BMRB as the query: M aligned, I BMRB only, D PDB only.'),
        ],
    },
    'bmrb_residue_map': {
        'description': 'Residue to residue: each aligned BMRB residue (entry_id, entity_id, comp_index_id, as in '
                       'Atom_chem_shift) and the PDB residue it corresponds to (pdb_id, pdb_entity_id, label_seq_id). '
                       'Join to residues, rings or donors through chains: chains.entity_id = pdb_entity_id, then '
                       'label_asym_id and label_seq_id; every chain of the entity matches. Filter on '
                       'bmrb_entity_map (match_types, identity) to choose which pairs to trust.',
        'columns': [
            ('entry_id', S, 'BMRB entry ID.'),
            ('entity_id', S, 'BMRB entity ID.'),
            ('comp_index_id', I, 'BMRB residue number (Entity_comp_index.ID, Atom_chem_shift.Comp_index_ID).'),
            ('bmrb_comp_id', S, 'BMRB residue code.'),
            ('pdb_id', S, 'PDB ID.'),
            ('pdb_entity_id', S, 'PDB entity ID.'),
            ('label_seq_id', I, 'mmCIF label_seq_id: the position in the PDB entity sequence.'),
            ('pdb_comp_id', S, 'PDB residue code.'),
            ('identical', B, 'The two are the same residue (non-standard residues as their parent).'),
        ],
    },
}


CORE_TABLES = dict(TABLES)


def _with_stages() -> None:
    """ Adds the tables of the enabled stages (reboxitory/stages/) to TABLES. """

    from reboxitory.stages import stage_tables

    for name, table in stage_tables().items():
        if name in TABLES:
            raise ValueError('Table %s is defined twice' % name)
        TABLES[name] = table


_with_stages()


def arrow_schema(table: str) -> pa.Schema:
    return pa.schema([pa.field(name, kind) for name, kind, _ in TABLES[table]['columns']])


def column_names(table: str) -> list[str]:
    return [name for name, _, _ in TABLES[table]['columns']]


def describe() -> dict:
    """ The tables and columns, for the API. """

    return {name: {'description': table['description'],
                   'columns': [{'name': column, 'type': str(kind), 'description': text}
                               for column, kind, text in table['columns']]}
            for name, table in TABLES.items()}
