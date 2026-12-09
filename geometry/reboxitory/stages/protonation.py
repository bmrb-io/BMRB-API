""" Protonation states: what the depositors' hydrogens say (NMR structures are calculated with
hydrogens, and the choice of His tautomer, for example, is theirs), and what Reduce chose, for
every titratable group, in every model. TODO.md: I.

data.file.deposited_hydrogens has the hydrogens the file had on each polymer residue, per model
(empty for most X-ray entries); data.structure has Reduce's, per model (data.model_chains).

Draft columns; the implementer owns them.
"""

from reboxitory.columns import I, LS, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = False

TABLES = {
    'protonation': {
        'description': 'One row per titratable group (His ring, Asp/Glu carboxyl, Lys amine, Cys thiol, Tyr '
                       'hydroxyl, chain termini) of every protein residue, in every model: its protonation as '
                       'deposited and as Reduce placed it.',
        'order': 'pdb_id, model, label_asym_id, label_seq_id, group_name',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number.')] + RESIDUE_KEY[1:] + [
            ('group_name', S, 'HIS_RING, ASP_CARBOXYL, GLU_CARBOXYL, LYS_AMINE, CYS_THIOL, TYR_HYDROXYL, N_TERM, C_TERM.'),
            ('deposited_hydrogens', LS, 'The group\'s hydrogens in the file; null if the file has no hydrogens on '
                                        'this residue.'),
            ('deposited_state', S, 'For His: HID (ND1-H), HIE (NE2-H), HIP (both); for others: protonated or '
                                   'deprotonated. Null without deposited hydrogens.'),
            ('reduce_hydrogens', LS, 'The group\'s hydrogens as Reduce placed them.'),
            ('reduce_state', S, 'The same states, from Reduce\'s hydrogens.'),
        ],
    },
}


def run(data) -> dict:
    """ data: structure.EntryData. """
    raise NotImplementedError


STAGE = EntryStage(name='protonation', tables=TABLES, run=run, enabled=ENABLED)
