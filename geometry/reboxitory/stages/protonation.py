""" Protonation states: what the depositors' hydrogens say (NMR structures are calculated with
hydrogens, and the choice of His tautomer, for example, is theirs), and what Reduce chose, for
every titratable group, in every model. TODO.md: I.

data.file.deposited_hydrogens has the names of the hydrogens the file had on each polymer residue,
per model (empty for most X-ray entries), so the deposited state is read from names. Surveyed in
400 small NMR entries (2026-12-09), the files use the remediated (IUPAC) names only: His HD1/HE2,
Asp HD2, Glu HE2, Lys HZ1-3, Cys HG, Tyr HH, Arg HE/HH11/HH12/HH21/HH22, N terminus H1-3 (or H and
H2), C terminus HXT; the other names IUPAC allows (Asp HD1, Glu HE1) are accepted too. Reduce's
state is read from geometry (each hydrogen to the heavy atom it is bonded to, groups.chain_hydrogens),
so it doesn't depend on Reduce's naming.
"""

from reboxitory.columns import I, LS, RESIDUE_KEY, S
from reboxitory.stages import EntryStage
from reboxitory.stages.groups import chain_hydrogens

ENABLED = True

HIS_RING, N_TERM, C_TERM = 'HIS_RING', 'N_TERM', 'C_TERM'
# residue -> (group, {heavy atom: the deposited names of its hydrogens})
SIDE_CHAIN = {
    'HIS': (HIS_RING, {'ND1': ('HD1',), 'NE2': ('HE2',)}),
    'ASP': ('ASP_CARBOXYL', {'OD1': ('HD1',), 'OD2': ('HD2',)}),
    'GLU': ('GLU_CARBOXYL', {'OE1': ('HE1',), 'OE2': ('HE2',)}),
    'LYS': ('LYS_AMINE', {'NZ': ('HZ1', 'HZ2', 'HZ3')}),
    'CYS': ('CYS_THIOL', {'SG': ('HG',)}),
    'TYR': ('TYR_HYDROXYL', {'OH': ('HH',)}),
    'ARG': ('ARG_GUANIDINIUM', {'NE': ('HE',), 'NH1': ('HH11', 'HH12'), 'NH2': ('HH21', 'HH22')}),
}
TERMINI = {N_TERM: {'N': ('H', 'H1', 'H2', 'H3')}, C_TERM: {'OXT': ('HXT',)}}
# The number of hydrogens of the protonated form; the unprotonated form has one fewer
PROTONATED = {'ASP_CARBOXYL': 1, 'GLU_CARBOXYL': 1, 'LYS_AMINE': 3, 'CYS_THIOL': 1, 'TYR_HYDROXYL': 1,
              'ARG_GUANIDINIUM': 5, N_TERM: 3, C_TERM: 1}

PROTONATED_STATE, UNPROTONATED_STATE, OTHER_STATE = 'protonated', 'unprotonated', 'other'

_STATES = ('HIS_RING: HID (H on ND1 only), HIE (NE2 only), HIP (both), none (neither). Others: "protonated" with '
           'the extra proton (Asp/Glu COOH, Lys NH3+, Cys SH, Tyr OH, Arg with 5 H, N-terminal NH3+ (NH2+ for Pro), '
           'C-terminal COOH), "unprotonated" without it (COO-, Lys NH2, Cys without HG, which also means a '
           'disulfide or a metal-bound Cys, Tyr O-, Arg with 4 H, N-terminal NH2, C-terminal COO-), or "other" for a '
           'count that is neither (such as a Lys with one HZ).')

TABLES = {
    'protonation': {
        'description': 'One row per titratable group of every protein residue, in every model, with what the '
                       'structure says about its protonation: the depositors\' hydrogens (NMR structures are '
                       'calculated with hydrogens; most X-ray entries have none) and Reduce\'s. Groups: His ring, '
                       'Asp/Glu carboxyl, Lys amine, Cys thiol, Tyr hydroxyl, Arg guanidinium (standard residues '
                       'only), and the chain termini (N_TERM: the N of any amino acid at label_seq_id 1; C_TERM: any '
                       'residue with an OXT). A group covalently bonded to another residue is not titratable and '
                       'has no row: the N terminus of a head-to-tail cyclic or a lasso peptide, a Lys NZ in an '
                       'isopeptide, the Asp or Glu that closes a lasso peptide\'s ring. A row is left out when there is nothing to report: the file has no '
                       'hydrogens on the residue in that model and Reduce did not run (entries.hydrogens = '
                       '\'built\'), so without Reduce X-ray entries have no rows. Reduce runs with the entry\'s '
                       'ligands, metal ions and waters present, so a metal-bound His N or Cys S is left '
                       'unprotonated; it does not protonate Asp/Glu. Example, question "are the singly protonated '
                       'His of an NMR ensemble protonated at the same N in every model": GROUP BY pdb_id, '
                       'label_asym_id, label_seq_id over group_name = \'HIS_RING\' and count DISTINCT '
                       'deposited_state.',
        'order': 'pdb_id, model, label_asym_id, label_seq_id, group_name',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number, from 1, in file order (as ring_protons.model).')]
        + RESIDUE_KEY[1:] + [
            ('group_name', S, 'HIS_RING, ASP_CARBOXYL, GLU_CARBOXYL, LYS_AMINE, CYS_THIOL, TYR_HYDROXYL, '
                              'ARG_GUANIDINIUM, N_TERM or C_TERM.'),
            ('deposited_hydrogens', LS, 'The group\'s hydrogens in the file (by name: those on the His ring N, the '
                                        'carboxyl O, NZ, SG, OH, NE/NH1/NH2, the N-terminal N, OXT); empty if the '
                                        'residue has hydrogens but none on the group; null if the file has no '
                                        'hydrogens on this residue in this model.'),
            ('deposited_state', S, 'The state from deposited_hydrogens; null when that is null. ' + _STATES),
            ('reduce_hydrogens', LS, 'The group\'s hydrogens as Reduce placed them (those bonded to the same atoms); '
                                     'null without Reduce.'),
            ('reduce_state', S, 'The state from reduce_hydrogens, as for deposited_state; null without Reduce.'),
        ],
    },
}


def state(group: str, by_atom: dict, residue_name: str) -> str:
    """ The state of a group from {heavy atom: number of its hydrogens}. """

    if group == HIS_RING:
        nd1, ne2 = by_atom.get('ND1', 0) > 0, by_atom.get('NE2', 0) > 0
        return {(True, True): 'HIP', (True, False): 'HID', (False, True): 'HIE', (False, False): 'none'}[(nd1, ne2)]
    full = PROTONATED[group] - (1 if group == N_TERM and residue_name == 'PRO' else 0)
    count = sum(by_atom.values())
    if count == full:
        return PROTONATED_STATE
    if count == full - 1:
        return UNPROTONATED_STATE
    return OTHER_STATE


# The atom whose bond to another residue (Residue.linked) makes a group an amide, no longer titratable. A
#  His alkylated at one ring N keeps its other one, so it stays.
_LINKED_ATOM = {N_TERM: 'N', 'LYS_AMINE': 'NZ', 'ASP_CARBOXYL': 'CG', 'GLU_CARBOXYL': 'CD', C_TERM: 'C'}


def residue_groups(residue) -> list:
    """ [(group, {heavy atom: deposited hydrogen names})] of a structure.Residue whose atoms are all there,
    leaving out a group bonded to another residue (Residue.linked), which isn't titratable: the N
    terminus of a head-to-tail cyclic or a lasso peptide, a Lys NZ in an isopeptide, a lasso peptide's
    Asp or Glu. """

    found = []
    side = SIDE_CHAIN.get(residue.name)
    if side is not None and residue.has(*side[1]):
        found.append(side)
    if residue.label_seq == 1 and residue.has('N', 'CA'):
        found.append((N_TERM, TERMINI[N_TERM]))
    if residue.has('OXT'):
        found.append((C_TERM, TERMINI[C_TERM]))
    linked = getattr(residue, 'linked', frozenset())
    return [(group, atoms) for group, atoms in found if _LINKED_ATOM.get(group) not in linked]


def run(data) -> dict:
    """ data: structure.EntryData. """

    rows = []
    for model in range(1, data.n_models + 1):
        for chain in data.model_chains(model):
            if not chain.is_protein:
                continue
            hydrogens = None if data.built else chain_hydrogens(chain)
            for index, residue in enumerate(chain.residues):
                groups = residue_groups(residue)
                if not groups:
                    continue
                deposited = data.file.deposited_hydrogens.get((model, residue.subchain, residue.label_seq))
                if deposited is None and hydrogens is None:
                    continue
                reduce_h = hydrogens.of_residue(index) if hydrogens is not None else None
                for group, atoms in groups:
                    row = dict(pdb_id=data.pdb_id, model=model, **residue.key(), group_name=group,
                               deposited_hydrogens=None, deposited_state=None, reduce_hydrogens=None, reduce_state=None)
                    if deposited is not None:
                        names = set(deposited)
                        by_atom = {atom: sum(h in names for h in h_names) for atom, h_names in atoms.items()}
                        row['deposited_hydrogens'] = [h for h_names in atoms.values() for h in h_names if h in names]
                        row['deposited_state'] = state(group, by_atom, residue.name)
                    if reduce_h is not None:
                        on_group = sorted(h for h, parent in reduce_h.items() if parent in atoms)
                        by_atom = {atom: sum(reduce_h[h] == atom for h in on_group) for atom in atoms}
                        row['reduce_hydrogens'] = on_group
                        row['reduce_state'] = state(group, by_atom, residue.name)
                    rows.append(row)
    return {'protonation': rows}


STAGE = EntryStage(name='protonation', tables=TABLES, run=run, enabled=ENABLED)
