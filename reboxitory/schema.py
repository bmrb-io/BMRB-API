""" The tables: their columns, types and meaning. The one place they are defined.

The ingest writes these columns, the release database is built from them, and the API serves
these descriptions at /v1/tables, so a column documented here is a column that exists.
"""

import pyarrow as pa

S, I, F, B = pa.string(), pa.int32(), pa.float32(), pa.bool_()
TS = pa.timestamp('s', tz='UTC')

RESIDUE_KEY = [
    ('pdb_id', S, 'PDB ID, upper case, such as "1UBQ".'),
    ('label_asym_id', S, 'mmCIF label_asym_id of the polymer chain (unique per chain in the entry).'),
    ('label_seq_id', I, 'mmCIF label_seq_id: position in the entity sequence, from 1.'),
    ('auth_asym_id', S, 'Author chain ID, as used by PISCES and most viewers.'),
    ('auth_seq_id', I, 'Author residue number.'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue (chemical component) code, such as "PHE".'),
]


def _prefixed(prefix: str, columns: list, what: str) -> list:
    return [(prefix + name, kind, '%s: %s' % (what, text)) for name, kind, text in columns]


TABLES = {
    'entries': {
        'description': 'One row per PDB entry that was processed, whether or not it succeeded.',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('status', S, '"ok", or "error" (see error); entries in error have no rows in the other tables.'),
            ('error', S, 'Why processing failed.'),
            ('method', S, 'Experimental method(s) (_exptl.method), such as "X-RAY DIFFRACTION" or "SOLUTION NMR".'),
            ('resolution', F, 'Resolution in Å, for diffraction and EM entries.'),
            ('title', S, 'Entry title (_struct.title).'),
            ('deposition_date', S, 'Date of the initial deposition, YYYY-MM-DD.'),
            ('n_models', I, 'Models in the file. Only model 1 is used.'),
            ('n_protein_chains', I, 'Protein polymer chains in the asymmetric unit.'),
            ('dssp_ok', B, 'Whether DSSP ran; when false, residues.dssp is null for the entry.'),
            ('source_file', S, 'The mmCIF file, relative to the archive root.'),
            ('source_mtime', TS, 'Modification time of that file when it was read.'),
            ('processed_at', TS, 'When the entry was processed.'),
            ('pipeline_version', I, 'Reboxitory processing version.'),
        ],
    },
    'chains': {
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
    'chain_sets': {
        'description': 'Which chains belong to which named set (such as the PISCES list). Statistics are taken '
                       'over a set, so join to it to restrict to non-redundant chains.',
        'columns': [
            ('set_name', S, 'The set, such as "pisces".'),
            ('pdb_id', S, 'PDB ID.'),
            ('auth_asym_id', S, 'Author chain ID.'),
            ('source', S, 'Where the set came from (file name or URL).'),
            ('length', I, 'Chain length, as the set lists it (PISCES).'),
            ('method', S, 'Method, as the set lists it (PISCES).'),
            ('resolution', F, 'Resolution, as the set lists it (PISCES).'),
            ('r_factor', F, 'R-factor, as the set lists it (PISCES).'),
            ('r_free', F, 'Free R-factor, as the set lists it (PISCES).'),
        ],
    },
    'residues': {
        'description': 'One row per amino acid residue of every protein chain (model 1, first alternate '
                       'conformation): secondary structure, backbone dihedrals and solvent exposure.',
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
            ('mean_b', F, 'Mean B-factor of the residue\'s atoms.'),
        ],
    },
    'rings': {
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
        'description': 'One row per N-H: backbone amides (not Pro, not the first residue of a chain or after a '
                       'break) and side chain N-H of Trp, His, Asn, Gln, Arg and Lys, with hydrogens built on '
                       'the heavy atoms.',
        'columns': RESIDUE_KEY + [
            ('donor_atom', S, 'The N, such as "N" or "NE1".'),
            ('h_atom', S, 'The H (PDB/IUPAC name), such as "H" or "HE1".'),
            ('donor_id', S, 'Identifies the N-H within the entry: label_asym_id:label_seq_id:h_atom.'),
            ('donor_kind', S, '"backbone" or "sidechain".'),
            ('ambiguity', S, 'Null when the H position follows from the heavy atoms. "amide_flip" (Asn/Gln: the '
                             'side chain amide may be flipped in the model), "his_tautomer" (His: both ring N-H are '
                             'listed; which is protonated is unknown), "rotor" (Lys NH3+: staggered, rotation unknown).'),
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
}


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
