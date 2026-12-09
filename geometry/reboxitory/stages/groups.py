""" Functional groups of side chains, each with its own solvent accessibility and surroundings:
methyls (Ala CB, Val CG1/CG2, Leu CD1/CD2, Ile CG2/CD1, Thr CG2, Met CE), hydroxyls (Ser OG, Thr
OG1, Tyr OH), thiol (Cys SG), amides (Asn ND2, Gln NE2), amine (Lys NZ), guanidinium (Arg),
carboxylates (Asp, Glu), imidazole (His), indole N-H (Trp NE1). TODO.md: D.

Solvent accessibility per atom is already computed (data.atom_sasa_chain/assembly, aligned with
Chain.atom_names), so a group's is a sum over its heavy atoms. Surroundings: the nearest
proton of another residue, and the count within cutoffs, with Reduce's hydrogens. Model 1.

Draft columns; the implementer owns them.
"""

from reboxitory.columns import F, I, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'groups': {
        'description': 'One row per side-chain functional group of every protein residue (model 1).',
        'order': 'pdb_id, label_asym_id, label_seq_id, group_name',
        'columns': RESIDUE_KEY + [
            ('group_name', S, 'The group, named by its central heavy atom: CB (Ala methyl), CG1, OG1, ND2, NZ, ...'),
            ('group_kind', S, 'methyl, hydroxyl, thiol, amide, amine, guanidinium, carboxylate, imidazole, indole_nh.'),
            ('sasa_chain', F, 'Solvent accessible surface of the group\'s heavy atoms, chain alone, Å².'),
            ('sasa_assembly', F, 'The same, in the biological assembly.'),
            ('nearest_proton', F, 'Distance from any of the group\'s hydrogens to the nearest hydrogen of another '
                                  'residue, Å.'),
            ('n_protons_5', I, 'Hydrogens of other residues within 5 Å of any of the group\'s hydrogens.'),
        ],
    },
}

PARAMETERS = {}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='groups', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
