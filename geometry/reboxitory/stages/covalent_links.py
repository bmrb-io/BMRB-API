""" Covalent and coordination links as the file records them (_struct_conn): disulfides, metal
coordination, glycosylation, isopeptide and other crosslinks, covalent ligands. TODO.md: B.

The file's records only; geometry-based detection of the same (a disulfide or crosslink the file
doesn't record, such as the His-Tyr crosslink of cytochrome c oxidase) is in interactions.py.
Model 1 (struct_conn is not per model).

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, S, prefixed
from reboxitory.stages import EntryStage

ENABLED = False

_PARTNER = [
    ('label_asym_id', S, 'label_asym_id (polymer or not).'),
    ('label_seq_id', I, 'label_seq_id; null for non-polymer residues.'),
    ('auth_asym_id', S, 'Author chain ID.'),
    ('auth_seq_id', I, 'Author residue number.'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue or ligand code.'),
    ('atom', S, 'Atom name.'),
    ('kind', S, '"polymer", "ligand", "metal" or "water".'),
    ('symmetry', S, 'The symmetry operator of this partner, as the file gives it (1_555: none).'),
]

TABLES = {
    'covalent_links': {
        'description': 'One row per _struct_conn record of an entry: a covalent bond, disulfide or metal coordination '
                       'the file records, between two atoms at least one of which is in a protein chain.',
        'order': 'pdb_id, link_id',
        'columns': [('pdb_id', S, 'PDB ID.'),
                    ('link_id', S, '_struct_conn.id.'),
                    ('conn_type', S, '_struct_conn.conn_type_id: covale, disulf, metalc, hydrog, ...')]
        + prefixed('p1_', _PARTNER, 'First partner') + prefixed('p2_', _PARTNER, 'Second partner')
        + [('distance', F, 'Distance between the two atoms in model 1, Å (as the file gives it, or computed).')],
    },
}


def run(data) -> dict:
    """ data: structure.EntryData. Read data.file.block's _struct_conn; resolve each partner to
    model 1's atoms (polymer: data.polymer; others: data.file.hetero). """
    raise NotImplementedError


STAGE = EntryStage(name='covalent_links', tables=TABLES, run=run, enabled=ENABLED)
