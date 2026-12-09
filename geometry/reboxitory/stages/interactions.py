""" Interactions between atoms, found by geometry, with Reduce's hydrogens: hydrogen bonds (every
donor and acceptor: backbone, side chain, water, ligand), salt bridges, metal coordination,
disulfides, X-H...pi (N-H, O-H, S-H and C-H to aromatic rings; contacts already has N-H...ring),
cation-pi. TODO.md: C.

Needs the non-polymer atoms the core leaves out (data.file.hetero: metals, water, ligands),
placed in each assembly copy by the same operators (Context.copies has only polymer chains; the
assembly generators list the non-polymer subchains too). Model 1.

The hydrogens of rotatable groups (Ser/Thr/Tyr OH, Lys NH3+, Cys SH, water) are Reduce's
choice: give each H-bond through one an ambiguity flag, as donors.ambiguity does for amides.

Draft columns; the implementer owns them. A second table of the non-polymer atoms themselves
(metal ions and the like, with their coordination) may well be worth having.
"""

from reboxitory.columns import F, I, S, B, prefixed
from reboxitory.stages import EntryStage

ENABLED = False

_SIDE = [
    ('label_asym_id', S, 'label_asym_id.'),
    ('label_seq_id', I, 'label_seq_id; null for non-polymer.'),
    ('auth_asym_id', S, 'Author chain ID.'),
    ('auth_seq_id', I, 'Author residue number.'),
    ('comp_id', S, 'Residue, ligand or ion code (HOH for water).'),
    ('atom', S, 'Atom name (the heavy atom; h_atom has the hydrogen, for donors).'),
    ('kind', S, '"polymer", "ligand", "metal" or "water".'),
    ('operator', S, 'Assembly operator of this copy.'),
]

TABLES = {
    'interactions': {
        'description': 'One row per interaction found by geometry in model 1, between an atom of a protein chain '
                       '(side a, in its reference copy) and any other atom of its assembly (side b).',
        'order': 'pdb_id, a_label_asym_id, a_label_seq_id, a_atom, kind',
        'columns': [('pdb_id', S, 'PDB ID.'),
                    ('kind', S, 'hbond, salt_bridge, metal, disulfide, xh_pi, cation_pi.'),
                    ('assembly_id', S, 'The assembly (chains.assembly_id).')]
        + prefixed('a_', _SIDE, 'Side a') + [('a_h_atom', S, 'Side a: the hydrogen, when a is the donor.')]
        + prefixed('b_', _SIDE, 'Side b') + [('b_h_atom', S, 'Side b: the hydrogen, when b is the donor.')]
        + [('distance', F, 'Heavy atom to heavy atom (or to ring centroid), Å.'),
           ('h_distance', F, 'H to acceptor (or to ring centroid), Å; null without an H.'),
           ('angle', F, 'Donor-H...acceptor angle, degrees; null without an H.'),
           ('interchain', B, 'The two sides are in different chain copies.'),
           ('seq_sep', I, 'b_label_seq_id - a_label_seq_id within one chain copy; null otherwise.'),
           ('ambiguity', S, 'Null when the H is settled; otherwise why it is not (amide_flip, his_tautomer, rotor).')],
    },
}

# Geometric criteria; part of the work cache key
PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='interactions', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
