""" Functional groups of side chains, each with its own solvent accessibility and surroundings:
methyls, hydroxyls, the Cys thiol, the Met thioether, the Asn/Gln amide NH2, the Lys amine, the
Arg guanidinium, the Asp/Glu carboxylates, the His imidazole and the Trp indole N-H. TODO.md: D.

Model 1 only (solvent accessibility is computed for model 1). A group's solvent accessibility is
the sum of the per-atom values (EntryData.atom_sasa_chain/assembly) over its heavy atoms; hydrogens
are not part of that calculation (ProtOr united-atom radii), so a methyl's is its carbon's.

Surroundings are measured in the chain's assembly context (every protein chain copy of the
assembly the chain is at home in, as for the core's contacts): the nearest hydrogen of another
residue to any of the group's hydrogens, and how many there are within a cutoff, kept apart for
side-chain and backbone hydrogens; the same for heavy atoms. Hydrogens are Reduce's. Without
Reduce (entries.hydrogens = 'built') the structure has no hydrogens (the core builds N-H and
aromatic C-H only for its own tables), so every hydrogen column is null and only the heavy-atom
distances are given. Ligands, metal ions, water and nucleic acids are not counted.

chain_hydrogens (which hydrogen is bonded to which heavy atom, by distance, so that it doesn't
depend on Reduce's names) is shared with protonation.py.
"""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from reboxitory.columns import F, I, LS, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = True

# A hydrogen belongs to the nearest heavy atom of its own residue within this distance, Å (Reduce's
#  nuclear X-H bonds are 0.97-1.10 Å)
BOND_MAX = 1.35
# Distances are searched up to this, Å: a null distance means nothing within it
SEARCH_RADIUS = 10.0
# The counts are of hydrogens within this distance of any of the group's hydrogens, Å
COUNT_CUTOFF = 5.0

BACKBONE_HEAVY = frozenset(('N', 'CA', 'C', 'O', 'OXT'))
# Hydrogens on these are backbone hydrogens (H, H1-H3, HA, Gly HA2/HA3, HXT); all others are side chain
BACKBONE_H_PARENTS = frozenset(('N', 'CA', 'OXT'))

METHYL, HYDROXYL, THIOL, THIOETHER = 'methyl', 'hydroxyl', 'thiol', 'thioether'
AMIDE, AMINE, GUANIDINIUM, CARBOXYLATE = 'amide_nh2', 'amine', 'guanidinium', 'carboxylate'
IMIDAZOLE, INDOLE_NH = 'imidazole', 'indole_nh'

# residue -> [(group name: its central heavy atom, kind, heavy atoms)]
GROUPS = {
    'ALA': [('CB', METHYL, ('CB',))],
    'VAL': [('CG1', METHYL, ('CG1',)), ('CG2', METHYL, ('CG2',))],
    'LEU': [('CD1', METHYL, ('CD1',)), ('CD2', METHYL, ('CD2',))],
    'ILE': [('CG2', METHYL, ('CG2',)), ('CD1', METHYL, ('CD1',))],
    'THR': [('OG1', HYDROXYL, ('OG1',)), ('CG2', METHYL, ('CG2',))],
    'MET': [('SD', THIOETHER, ('SD',)), ('CE', METHYL, ('CE',))],
    'SER': [('OG', HYDROXYL, ('OG',))],
    'TYR': [('OH', HYDROXYL, ('OH',))],
    'CYS': [('SG', THIOL, ('SG',))],
    'ASN': [('ND2', AMIDE, ('ND2',))],
    'GLN': [('NE2', AMIDE, ('NE2',))],
    'LYS': [('NZ', AMINE, ('NZ',))],
    'ARG': [('CZ', GUANIDINIUM, ('NE', 'CZ', 'NH1', 'NH2'))],
    'ASP': [('CG', CARBOXYLATE, ('CG', 'OD1', 'OD2'))],
    'GLU': [('CD', CARBOXYLATE, ('CD', 'OE1', 'OE2'))],
    'HIS': [('CE1', IMIDAZOLE, ('CG', 'ND1', 'CD2', 'CE1', 'NE2'))],
    'TRP': [('NE1', INDOLE_NH, ('NE1',))],
}

_NEAREST = ('Distance from any of the group\'s hydrogens to the nearest %s hydrogen of another residue (any '
            'chain copy of the assembly), Å. Null without Reduce\'s hydrogens (entries.hydrogens = \'built\'), '
            'if the group has no hydrogens (Met SD, an unprotonated carboxylate), or if none is within %g Å.')
_COUNT = ('How many %s hydrogens of other residues are within %g Å of any of the group\'s hydrogens (each counted '
          'once). Null when the distance column is null for lack of hydrogens; 0 if none.')
_ID = ('The nearest %s hydrogen, as "label_asym_id:label_seq_id:atom:operator" (operator: the assembly operator '
       'of its chain copy, as in contacts.ring_operator).')
_HEAVY = ('Distance from any of the group\'s heavy atoms to the nearest %s heavy atom of another residue (any chain '
          'copy of the assembly), Å; null if none within %g Å. Available with or without Reduce.')

TABLES = {
    'groups': {
        'description': 'One row per side-chain functional group of every standard amino acid residue of every protein '
                       'chain, model 1, if all the group\'s heavy atoms are modeled: methyls (Ala CB, Val CG1/CG2, Leu '
                       'CD1/CD2, Ile CG2/CD1, Thr CG2, Met CE), hydroxyls (Ser OG, Thr OG1, Tyr OH), thiol (Cys SG), '
                       'thioether (Met SD), amide NH2 (Asn ND2, Gln NE2), amine (Lys NZ), guanidinium (Arg NE, CZ, NH1, '
                       'NH2), carboxylates (Asp CG, OD1, OD2; Glu CD, OE1, OE2), imidazole (His ring) and indole N-H '
                       '(Trp NE1). Solvent accessibility of the group\'s heavy atoms (hydrogens are not part of the '
                       'calculation: ProtOr united-atom radii, 1.4 Å probe; a methyl\'s is its carbon\'s), and its '
                       'surroundings in the chain\'s assembly: the nearest side-chain and backbone hydrogens of other '
                       'residues and their counts within %g Å (hydrogens are Reduce\'s, all null without it), and the '
                       'nearest heavy atoms. Backbone hydrogens are those on N, CA or OXT (H, H1-H3, HA, Gly HA2/HA3, '
                       'HXT); every other hydrogen is a side-chain one. "Another residue" includes the neighbours in '
                       'sequence and residues of other chains; ligands, metal ions, water and nucleic acids are not '
                       'counted. With Reduce, Asn/Gln/His positions are Reduce\'s (residues.reduce_flipped). Example, '
                       'question "Val/Leu/Ile methyls with no side-chain proton of another residue within 5 Å": '
                       'WHERE group_kind = \'methyl\' AND comp_id IN (\'VAL\', \'LEU\', \'ILE\') AND n_sc_h_5 = 0.'
                       % COUNT_CUTOFF,
        'order': 'pdb_id, label_asym_id, label_seq_id, group_name',
        'columns': RESIDUE_KEY + [
            ('group_name', S, 'The group, by its central heavy atom: the methyl carbon (CB, CG1, CG2, CD1, CD2, CE), '
                              'OG, OG1, OH, SG, SD, ND2, NE2, NZ, CZ (Arg), CG (Asp), CD (Glu), CE1 (His, the carbon '
                              'between the two ring N), NE1 (Trp).'),
            ('group_kind', S, 'methyl, hydroxyl, thiol, thioether, amide_nh2, amine, guanidinium, carboxylate, '
                              'imidazole or indole_nh.'),
            ('atoms', LS, 'The group\'s heavy atoms.'),
            ('hydrogens', LS, 'The hydrogens bonded to those atoms in the structure (Reduce\'s, such as a methyl\'s '
                              'three, or His HD1/HD2/HE1/HE2 as Reduce protonated it); empty if none; null without '
                              'Reduce.'),
            ('sasa_chain', F, 'Solvent accessible surface of the group\'s heavy atoms, the chain alone, Å².'),
            ('sasa_assembly', F, 'The same, in the chain\'s biological assembly (chains.assembly_id).'),
            ('assembly_id', S, 'The assembly the surroundings were measured in (as chains.assembly_id; "asym" for the '
                               'asymmetric unit).'),
            ('d_sc_h', F, _NEAREST % ('side-chain', SEARCH_RADIUS)),
            ('n_sc_h_5', I, _COUNT % ('side-chain', COUNT_CUTOFF)),
            ('nearest_sc_h', S, _ID % 'side-chain'),
            ('d_bb_h', F, _NEAREST % ('backbone', SEARCH_RADIUS)),
            ('n_bb_h_5', I, _COUNT % ('backbone', COUNT_CUTOFF)),
            ('nearest_bb_h', S, _ID % 'backbone'),
            ('d_sc_heavy', F, _HEAVY % ('side-chain (not N, CA, C, O, OXT)', SEARCH_RADIUS)),
            ('d_bb_heavy', F, _HEAVY % ('backbone (N, CA, C, O, OXT)', SEARCH_RADIUS)),
        ],
    },
}

PARAMETERS = {'bond_max': BOND_MAX, 'search_radius': SEARCH_RADIUS, 'count_cutoff': COUNT_CUTOFF}


# ----------------------------------------------------------------------------------------------------------
# Hydrogens and the heavy atoms they are bonded to
# ----------------------------------------------------------------------------------------------------------

@dataclass
class ChainHydrogens:
    """ The hydrogens of one chain (one model), each with its residue and the heavy atom it is bonded to. """
    names: list
    coords: np.ndarray  # (n, 3)
    residue: np.ndarray  # index into Chain.residues
    parent: list  # the bonded heavy atom's name

    def of_residue(self, index: int) -> dict:
        """ {hydrogen name: heavy atom name} of one residue. """
        return {self.names[k]: self.parent[k] for k in np.flatnonzero(self.residue == index)}


def chain_hydrogens(chain) -> ChainHydrogens:
    """ Every hydrogen of the chain's residues that is within BOND_MAX of a heavy atom of its own
    residue, assigned to the nearest one. A Chain's residue atoms are its heavy atoms (Chain.atom_names)
    plus the hydrogens in the structure (none without Reduce). """

    heavy = {}
    for name, owner in zip(chain.atom_names, chain.atom_residue):
        heavy.setdefault(int(owner), set()).add(name)
    names, coords, owners = [], [], []
    for index, residue in enumerate(chain.residues):
        own = heavy.get(index, set())
        for name, position in residue.atoms.items():
            if name not in own:
                names.append(name)
                coords.append(position)
                owners.append(index)
    if not names or len(chain.coords) == 0:
        return ChainHydrogens([], np.zeros((0, 3)), np.zeros(0, dtype=int), [])
    coords, owners = np.array(coords, dtype=float), np.array(owners, dtype=int)
    k = min(4, len(chain.coords))
    distances, indices = cKDTree(chain.coords).query(coords, k=k, distance_upper_bound=BOND_MAX)
    distances, indices = distances.reshape(len(coords), k), indices.reshape(len(coords), k)
    keep, parents = [], []
    for row in range(len(coords)):
        for distance, atom in zip(distances[row], indices[row]):
            if np.isfinite(distance) and chain.atom_residue[atom] == owners[row]:
                keep.append(row)
                parents.append(chain.atom_names[atom])
                break
    keep = np.array(keep, dtype=int)
    return ChainHydrogens([names[k] for k in keep], coords[keep].reshape(-1, 3), owners[keep], parents)


# ----------------------------------------------------------------------------------------------------------
# The stage
# ----------------------------------------------------------------------------------------------------------

@dataclass
class _Points:
    """ Points of the chain copies of an assembly: coordinates, which copy and residue they belong
    to, whether they are backbone, and a label. """
    coords: np.ndarray
    copy: np.ndarray
    residue: np.ndarray
    backbone: np.ndarray
    labels: list


def _concat(parts: list) -> _Points:
    if not parts:
        return _Points(np.zeros((0, 3)), np.zeros(0, dtype=int), np.zeros(0, dtype=int), np.zeros(0, dtype=bool), [])
    return _Points(np.concatenate([p.coords for p in parts]), np.concatenate([p.copy for p in parts]),
                   np.concatenate([p.residue for p in parts]), np.concatenate([p.backbone for p in parts]),
                   [label for p in parts for label in p.labels])


def _nearest(points: np.ndarray, point_group: np.ndarray, point_copy: np.ndarray, point_residue: np.ndarray,
             n_groups: int, others: _Points, cutoff: float = None):
    """ Per group (the groups owning `points`), for side chain and backbone others separately: the
    nearest distance (nan if none within SEARCH_RADIUS), the index of the nearest other point (-1), and
    the number of distinct other points within cutoff. Points of the group's own residue (same copy,
    same residue) are left out. """

    result = {}
    for backbone in (False, True):
        nearest = np.full(n_groups, np.nan)
        which = np.full(n_groups, -1)
        counts = np.zeros(n_groups, dtype=int)
        result[backbone] = (nearest, which, counts)
    if len(points) == 0 or len(others.coords) == 0:
        return result
    pairs = cKDTree(points).sparse_distance_matrix(cKDTree(others.coords), SEARCH_RADIUS, output_type='ndarray')
    if len(pairs) == 0:
        return result
    i, j, d = pairs['i'], pairs['j'], pairs['v']
    own = (others.copy[j] == point_copy[i]) & (others.residue[j] == point_residue[i])
    i, j, d = i[~own], j[~own], d[~own]
    groups = point_group[i]
    for backbone in (False, True):
        nearest, which, counts = result[backbone]
        mask = others.backbone[j] == backbone
        g, o, dist = groups[mask], j[mask], d[mask]
        if len(g) == 0:
            continue
        order = np.lexsort((dist, g))
        g, o, dist = g[order], o[order], dist[order]
        first = np.unique(g, return_index=True)[1]
        nearest[g[first]] = dist[first]
        which[g[first]] = o[first]
        if cutoff is not None:
            close = dist <= cutoff
            distinct = np.unique(np.stack([g[close], o[close]], axis=1), axis=0) if close.any() else np.zeros((0, 2), int)
            counts += np.bincount(distinct[:, 0], minlength=n_groups) if len(distinct) else 0
    return result


def run(data) -> dict:
    """ data: structure.EntryData. """

    pdb_id = data.pdb_id
    with_h = not data.built
    hydrogens = {c.subchain: chain_hydrogens(c) for c in data.protein_chains} if with_h else {}
    rows = []
    for context in data.contexts:
        copy_index = {id(copy): k for k, copy in enumerate(context.copies)}
        # The groups of the context's home chains, in their reference copies
        groups, g_heavy, g_h = [], [], []  # g_*: (group index, coordinates, copy, residue)
        for subchain, home in context.home.items():
            chain = data.polymer[subchain]
            atom_index = {}
            for k, (name, owner) in enumerate(zip(chain.atom_names, chain.atom_residue)):
                atom_index.setdefault((int(owner), name), k)
            chain_h = hydrogens.get(subchain)
            home_k = copy_index[id(home)]
            for r, residue in enumerate(chain.residues):
                definitions = GROUPS.get(residue.name)
                if not definitions:
                    continue
                residue_h = chain_h.of_residue(r) if chain_h is not None else None
                for name, kind, atoms in definitions:
                    indices = [atom_index.get((r, atom)) for atom in atoms]
                    if any(k is None for k in indices):
                        continue
                    g = len(groups)
                    h_names = sorted(h for h, parent in residue_h.items() if parent in atoms) \
                        if residue_h is not None else None
                    groups.append((chain, residue, name, kind, atoms, indices, h_names))
                    for k in indices:
                        g_heavy.append((g, home.apply(chain.coords[k][None])[0], home_k, r))
                    for h in h_names or []:
                        g_h.append((g, home.apply(residue.atoms[h][None])[0], home_k, r))
        if not groups:
            continue

        # Every protein chain copy's heavy atoms and hydrogens near the groups
        reach = cKDTree(np.array([p[1] for p in g_heavy]))
        heavy_parts, h_parts = [], []
        for k, copy in enumerate(context.copies):
            chain = data.polymer[copy.subchain]
            if not chain.is_protein or len(chain.coords) == 0:
                continue
            coords = copy.apply(chain.coords)
            distance, _ = reach.query(coords, distance_upper_bound=SEARCH_RADIUS + 2 * BOND_MAX)
            near = np.isfinite(distance)
            if not near.any():
                continue
            names = [n for n, keep in zip(chain.atom_names, near) if keep]
            heavy_parts.append(_Points(coords[near], np.full(near.sum(), k), chain.atom_residue[near],
                                       np.array([n in BACKBONE_HEAVY for n in names], dtype=bool), [None] * len(names)))
            chain_h = hydrogens.get(copy.subchain)
            if chain_h is not None and len(chain_h.names):
                h_coords = copy.apply(chain_h.coords)
                distance, _ = reach.query(h_coords, distance_upper_bound=SEARCH_RADIUS + 2 * BOND_MAX)
                near = np.flatnonzero(np.isfinite(distance))
                labels = ['%s:%d:%s:%s' % (copy.subchain, chain.residues[chain_h.residue[n]].label_seq,
                                           chain_h.names[n], copy.operator) for n in near]
                h_parts.append(_Points(h_coords[near], np.full(len(near), k), chain_h.residue[near],
                                       np.array([chain_h.parent[n] in BACKBONE_H_PARENTS for n in near], dtype=bool),
                                       labels))
        heavy, others_h = _concat(heavy_parts), _concat(h_parts)

        def columns(points):
            if not points:
                return np.zeros((0, 3)), np.zeros(0, dtype=int), np.zeros(0, dtype=int), np.zeros(0, dtype=int)
            return (np.array([p[1] for p in points]), np.array([p[0] for p in points]),
                    np.array([p[2] for p in points]), np.array([p[3] for p in points]))

        coords, owner, copy_k, residue_k = columns(g_heavy)
        by_heavy = _nearest(coords, owner, copy_k, residue_k, len(groups), heavy)
        coords, owner, copy_k, residue_k = columns(g_h)
        by_h = _nearest(coords, owner, copy_k, residue_k, len(groups), others_h, COUNT_CUTOFF)

        for g, (chain, residue, name, kind, atoms, indices, h_names) in enumerate(groups):
            row = dict(pdb_id=pdb_id, **residue.key(), group_name=name, group_kind=kind, atoms=list(atoms),
                       hydrogens=h_names, assembly_id=context.assembly_id,
                       sasa_chain=float(data.atom_sasa_chain[chain.subchain][indices].sum()),
                       sasa_assembly=float(data.atom_sasa_assembly[chain.subchain][indices].sum()))
            for prefix, backbone in (('sc', False), ('bb', True)):
                nearest, which, counts = by_h[backbone]
                has_h = bool(h_names)
                row['d_%s_h' % prefix] = float(nearest[g]) if has_h and np.isfinite(nearest[g]) else None
                row['n_%s_h_5' % prefix] = int(counts[g]) if has_h else None
                row['nearest_%s_h' % prefix] = others_h.labels[which[g]] if has_h and which[g] >= 0 else None
                nearest_heavy = by_heavy[backbone][0][g]
                row['d_%s_heavy' % prefix] = float(nearest_heavy) if np.isfinite(nearest_heavy) else None
            rows.append(row)
    return {'groups': rows}


STAGE = EntryStage(name='groups', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
