""" Ensembles: how much each residue varies across the models of an entry (after superposition), the
order parameter S² of bond vectors across the models, and the backbone coordinates that
structure_pairs.py compares across entries. TODO.md: G.

Coordinates are the deposited heavy atoms (sidechains.deposited_structure: before any Reduce flip,
which Reduce decides model by model and would otherwise show up as motion). Bond vectors that
involve a hydrogen (N-H, CA-HA) are derived from the heavy atoms in each model, so the rows are the
same whether Reduce or the pipeline placed the hydrogens (Reduce places these geometrically too).

Superposition, chain by chain (so the motion of one chain against another in a complex is removed):
every model is fitted on model 1, then FIT_CYCLES times on the mean of the fitted models, by the
least-squares rotation (Kabsch 1976, Acta Cryst A32:922; here by singular value decomposition, with
the reflection excluded). The atoms fitted are the CA of the chain's "well-defined" residues: those
with S(φ) + S(ψ) ≥ CORE_MIN_ORDER, the convention of PDBStat (Tejero et al. 2013, J Biomol NMR
56:337, PMC3932191: "PDBStat uses the default convention that if the sum of backbone DAOPs S(ϕ) +
S(ψ) ≥ 1.8, then the entire residue is taken to be 'well defined'"), with the dihedral angle order
parameter of Hyberts et al. (1992) Protein Sci 1:736, as PDBStat's Eqn 1 gives it:
S = (1/N) sqrt((Σ sin ϕ)² + (Σ cos ϕ)²) over the N models. That choice of core needs no prior
superposition, so floppy termini can't distort it, however long they are. A fit on every CA is kept
too (rmsf_ca_all), so a user can see the effect of the choice.

S² of an ensemble of unit vectors: Lange et al. (2008) Science 320:1471, Supporting Online Material,
"S² = 4π/5 Σ_{M=-2..2} ⟨Y2M(θ,ϕ)⟩⟨Y*2M(θ,ϕ)⟩", computed after superposing the models (they fitted
the backbone of ubiquitin's residues 1-70). By the addition theorem of spherical harmonics this is
(3/2) Σ_ij ⟨u_i u_j⟩² - 1/2 over the Cartesian components u_i, which is what is computed here
(tests/test_ensembles.py checks the two agree).
"""

import warnings

import numpy as np

from reboxitory.chemistry import PEPTIDE_BOND_MAX
from reboxitory.columns import B, F, I, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = True

CORE_MIN_ORDER = 1.8
# Fewer core residues than this: fit on every CA instead
MIN_CORE = 3
FIT_CYCLES = 3
MAIN_CHAIN = frozenset(('N', 'CA', 'C', 'O', 'OXT'))

# Side-chain bond vectors besides CA-CB: (vector name, kind, from atom, to atom). Methyl symmetry
#  axes: the bond from the methyl carbon to the atom it is bonded to.
SIDECHAIN_VECTORS = {
    'ALA': [('CA-CB', 'methyl', 'CA', 'CB')],
    'VAL': [('CB-CG1', 'methyl', 'CB', 'CG1'), ('CB-CG2', 'methyl', 'CB', 'CG2')],
    'LEU': [('CG-CD1', 'methyl', 'CG', 'CD1'), ('CG-CD2', 'methyl', 'CG', 'CD2')],
    'ILE': [('CB-CG2', 'methyl', 'CB', 'CG2'), ('CG1-CD1', 'methyl', 'CG1', 'CD1')],
    'THR': [('CB-CG2', 'methyl', 'CB', 'CG2')],
    'MET': [('SD-CE', 'methyl', 'SD', 'CE')],
    'MSE': [('SE-CE', 'methyl', 'SE', 'CE')],
}

_SOURCES = ('Superposition: per chain, on the CA of residues with S(phi) + S(psi) >= %.1f (PDBStat\'s "well defined" '
            'convention, Tejero et al. 2013 J Biomol NMR 56:337), or on every CA when fewer than %d residues are; '
            'every model fitted on model 1, then %d times on the mean of the fitted models (least-squares rotation, '
            'Kabsch 1976). Coordinates are the deposited heavy atoms (first alternate conformation; before any Reduce '
            'flip).' % (CORE_MIN_ORDER, MIN_CORE, FIT_CYCLES))

TABLES = {
    'ensemble_residues': {
        'description': 'One row per protein residue of an entry with more than one model (NMR ensembles, and the '
                       'rare multi-model X-ray and EM entries: see entries.method) whose CA is in at least two '
                       'models: how much it varies across the models. This is the spread of the deposited models, '
                       'which reflects the restraints and the calculation as much as any motion. ' + _SOURCES +
                       ' Fluctuations are about the mean position over the models; each atom counts the models it '
                       'is in. Per-model side-chain dihedrals are in sidechains (GROUP BY for their spread).',
        'order': 'pdb_id, label_asym_id, label_seq_id',
        'columns': RESIDUE_KEY + [
            ('n_models', I, 'Models the residue\'s CA is in.'),
            ('s_phi', F, 'Dihedral angle order parameter of phi across the models (Hyberts et al. 1992): '
                         '|mean of exp(i phi)|, 1 when every model has the same phi, near 0 for a uniform spread. '
                         'Null where phi is defined in fewer than two models (chain starts and breaks).'),
            ('s_psi', F, 'The same for psi.'),
            ('in_core', B, 'The residue is "well defined", s_phi + s_psi >= 1.8, and its CA was fitted. False for '
                           'every residue of a chain with fewer than 3 such residues (then every CA was fitted).'),
            ('rmsf_ca', F, 'Root mean square fluctuation of CA about its mean position, Å, after the fit on the '
                           'core.'),
            ('rmsf_ca_all', F, 'The same after a fit on every CA in all models instead (no core chosen): larger in '
                               'the core when disordered termini pull the fit.'),
            ('rmsf_backbone', F, 'RMS fluctuation of N, CA and C together, Å, after the fit on the core.'),
            ('rmsf_sidechain', F, 'RMS fluctuation of the side-chain heavy atoms (from CB on), Å, after the fit on '
                                  'the core. Null for Gly and residues with no side-chain atom modeled. Atoms with '
                                  'symmetric partners (Phe/Tyr CD1/CD2, Asp OD1/OD2, ...) count as named, so a '
                                  'relabelled ring adds to it.'),
            ('n_sidechain_atoms', I, 'Side-chain heavy atoms counted in rmsf_sidechain.'),
        ],
    },
    'bond_order': {
        'description': 'One row per bond vector of a protein residue of an entry with more than one model, in at '
                       'least two models: the order parameter S² of its orientation across the superposed models, '
                       'S² = (3/2) sum_ij <u_i u_j>^2 - 1/2 over the components of the unit vector u (Lange et al. '
                       '2008, Science 320:1471, supplement, there in spherical harmonics). This is the spread of the '
                       'deposited models, NOT a measured order parameter (BMRB has those: the order parameter '
                       'saveframes, through query_nmrstar), and with N models it cannot fall much below 1/N (random '
                       'orientations give about 1/N, not 0): s2_distinct leaves out the self-pairs. ' +
                       _SOURCES + ' Vectors with a hydrogen are derived from the heavy atoms in each model: N-H along '
                       'the bisector of C(i-1)-N-CA, pointing away from both (not Pro, not where the previous residue '
                       'is not bonded); Trp NE1-HE1 along the bisector of CD1-NE1-CE2; CA-HA opposite the sum of the '
                       'unit vectors from CA to N, C and CB (not Gly). Methyl symmetry axes: Ala CA-CB, Val CB-CG1 '
                       'and CB-CG2, Leu CG-CD1 and CG-CD2, Ile CB-CG2 and CG1-CD1, Thr CB-CG2, Met SD-CE (MSE SE-CE); '
                       'a methyl C-H S² is commonly taken as the axis S² times 0.111 for ideal tetrahedral geometry, '
                       'which is left to the user.',
        'order': 'pdb_id, label_asym_id, label_seq_id, vector',
        'columns': RESIDUE_KEY + [
            ('vector', S, 'The two atoms, from-to: "N-H", "NE1-HE1", "CA-HA", "CA-CB", "CB-CG1", ...'),
            ('kind', S, '"N-H" (backbone), "sidechain N-H" (Trp NE1-HE1), "CA-HA", "CA-CB" (every residue with a '
                        'CB but Ala, whose CA-CB is its methyl axis), or "methyl" (a methyl symmetry axis).'),
            ('n_models', I, 'Models the vector is defined in (its atoms modeled).'),
            ('s2', F, 'Order parameter S² of the vector\'s orientation across those models, 0 to 1. Over every '
                      'pair of models, each model with itself included, so it cannot fall much below 1/n_models.'),
            ('s2_distinct', F, 'The same over pairs of different models only: (n_models * s2 - 1) / (n_models - 1), '
                               'since a model paired with itself contributes 1. Random orientations give about 0 '
                               'whatever the number of models (it can go slightly negative), so entries with '
                               'different numbers of models compare more fairly.'),
        ],
    },
    'backbone': {
        'description': 'One row per protein residue with a CA, per model: every model of entries with more than one '
                       'model, model 1 of the others. The deposited coordinates of N, CA and C (asymmetric unit '
                       'frame, as the file has them; not superposed), so that structures can be compared across '
                       'entries without the files (structure_pairs does). Superpose before comparing: even the '
                       'models of one NMR entry need not be fitted on each other in the file.',
        'order': 'pdb_id, label_asym_id, model, label_seq_id',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number, from 1, in file order (as ring_protons.model).')]
        + RESIDUE_KEY[1:] + [
            ('n_x', F, 'N x, Å; null if N is not modeled.'), ('n_y', F, 'N y.'), ('n_z', F, 'N z.'),
            ('ca_x', F, 'CA x, Å.'), ('ca_y', F, 'CA y.'), ('ca_z', F, 'CA z.'),
            ('c_x', F, 'C x, Å; null if C is not modeled.'), ('c_y', F, 'C y.'), ('c_z', F, 'C z.'),
        ],
    },
}

PARAMETERS = {'core_min_order': CORE_MIN_ORDER, 'min_core': MIN_CORE, 'fit_cycles': FIT_CYCLES,
              'core_rule': 'S(phi) + S(psi) >= core_min_order (PDBStat, Tejero et al. 2013)'}


# ----------------------------------------------------------------------------------------------------------
# Superposition
# ----------------------------------------------------------------------------------------------------------

def superpose(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ The least-squares rotation of each of a batch of point sets onto a target (Kabsch), proper
    rotations only. mobile: (M, n, 3); target: (n, 3) or (M, n, 3); no NaN. Returns (R, c_mobile,
    c_target), such that (x - c_mobile) @ R + c_target superposes any points x of each mobile set. """

    c_mobile = mobile.mean(axis=-2, keepdims=True)
    c_target = target.mean(axis=-2, keepdims=True)
    p, q = mobile - c_mobile, np.broadcast_to(target - c_target, mobile.shape)
    u, _, vt = np.linalg.svd(np.einsum('mni,mnj->mij', p, q))
    d = np.sign(np.linalg.det(u @ vt))
    u[:, :, 2] *= d[:, None]
    return u @ vt, c_mobile, c_target


def superposed_rmsd(mobile: np.ndarray, target: np.ndarray) -> np.ndarray:
    """ RMSD of each of a batch of point sets (M, n, 3) from the target (n, 3) after superposition. """

    rotation, c_mobile, c_target = superpose(mobile, target)
    moved = (mobile - c_mobile) @ rotation + c_target
    return np.sqrt(((moved - target) ** 2).sum(axis=-1).mean(axis=-1))


def fit_ensemble(coords: np.ndarray, fit: np.ndarray, cycles: int = FIT_CYCLES) -> np.ndarray:
    """ Every model (coords: (M, K, 3), NaN for missing atoms) fitted on model 1 by the atoms `fit`
    (indexes of atoms in every model), then `cycles` times on the mean of the fitted models. """

    reference = coords[0, fit]
    for _ in range(cycles + 1):
        rotation, c_mobile, c_target = superpose(coords[:, fit], reference)
        fitted = (coords - c_mobile) @ rotation + c_target
        reference = fitted[:, fit].mean(axis=0)
    return fitted


def ensemble_s2(vectors: np.ndarray) -> float:
    """ S² of unit vectors (N, 3): (3/2) sum_ij <u_i u_j>^2 - 1/2. """

    second = np.einsum('mi,mj->ij', vectors, vectors) / len(vectors)
    return float(1.5 * (second ** 2).sum() - 0.5)


def distinct_pairs_s2(s2: float, n_models: int) -> float:
    """ S² over pairs of different models, from S² over all pairs (self-pairs included): the
    all-pairs mean of P2(u_m . u_n) is (n + n(n-1) S2') / n^2, P2(1) being 1 for each self-pair. """

    return (n_models * s2 - 1) / (n_models - 1)


def angular_order(angles_deg: np.ndarray) -> np.ndarray:
    """ Dihedral angle order parameter along axis 0 (models), over the models where defined; NaN
    where fewer than two are. """

    radians = np.radians(angles_deg)
    defined = np.isfinite(radians)
    n = defined.sum(axis=0)
    s = np.where(defined, np.sin(radians), 0).sum(axis=0)
    c = np.where(defined, np.cos(radians), 0).sum(axis=0)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(n >= 2, np.sqrt(s ** 2 + c ** 2) / n, np.nan)


def _unit(v: np.ndarray) -> np.ndarray:
    with np.errstate(invalid='ignore', divide='ignore'):
        return v / np.linalg.norm(v, axis=-1, keepdims=True)


def _dihedrals(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """ Dihedral angles in degrees, -180 to 180, over the leading axes; NaN where a point is. """

    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = _unit(b1)
    v = b0 - (b0 * b1).sum(-1, keepdims=True) * b1
    w = b2 - (b2 * b1).sum(-1, keepdims=True) * b1
    x = (v * w).sum(-1)
    y = (np.cross(b1, v) * w).sum(-1)
    return np.degrees(np.arctan2(y, x))


# ----------------------------------------------------------------------------------------------------------
# The entry
# ----------------------------------------------------------------------------------------------------------

class _Chain:
    """ One protein chain across the models: its residues in model 1's order, and an array of the
    heavy atoms of model 1 in every model (NaN where a model lacks one). """

    def __init__(self, residues: list, n_models: int):
        self.residues = residues  # [(key dict, comp_id)]
        self.n_models = n_models
        self.atoms = []  # [(residue index, atom name)]
        self.index = {}  # (residue index, atom name) -> atom index

    def add_atom(self, residue: int, name: str) -> None:
        if (residue, name) not in self.index:
            self.index[(residue, name)] = len(self.atoms)
            self.atoms.append((residue, name))

    def atom(self, residue: int, name: str):
        return self.index.get((residue, name))


def _collect(structure, protein: set) -> dict:
    """ {label_asym_id: _Chain} with coords (M, K, 3) of the deposited heavy atoms. """

    n_models = len(structure)
    chains, positions = {}, {}
    for chain in structure[0]:
        for residue in chain:
            if residue.subchain not in protein:
                continue
            ensemble = chains.get(residue.subchain)
            if ensemble is None:
                ensemble = chains[residue.subchain] = _Chain([], n_models)
                positions[residue.subchain] = {}
            index = len(ensemble.residues)
            ensemble.residues.append(({'label_asym_id': residue.subchain, 'label_seq_id': residue.label_seq,
                                       'auth_asym_id': chain.name, 'auth_seq_id': residue.seqid.num,
                                       'ins_code': residue.seqid.icode.strip(), 'comp_id': residue.name},
                                      residue.name))
            positions[residue.subchain][(residue.label_seq, residue.seqid.num, residue.seqid.icode)] = index
            for atom in residue:
                if not atom.is_hydrogen():
                    ensemble.add_atom(index, atom.name)
    for subchain, ensemble in chains.items():
        ensemble.coords = np.full((n_models, len(ensemble.atoms), 3), np.nan)
    for number, model in enumerate(structure):
        for chain in model:
            for residue in chain:
                ensemble = chains.get(residue.subchain)
                if ensemble is None:
                    continue
                index = positions[residue.subchain].get((residue.label_seq, residue.seqid.num, residue.seqid.icode))
                if index is None:
                    continue
                for atom in residue:
                    k = ensemble.atom(index, atom.name)
                    if k is not None and np.isnan(ensemble.coords[number, k, 0]):
                        ensemble.coords[number, k] = atom.pos.tolist()
    return chains


def _atom_coords(chain: _Chain, coords: np.ndarray, name: str, shift: int = 0) -> np.ndarray:
    """ (M, R, 3): atom `name` of each residue (of residue i + shift), NaN where missing. """

    n_residues = len(chain.residues)
    out = np.full((coords.shape[0], n_residues, 3), np.nan)
    for i in range(n_residues):
        k = chain.atom(i + shift, name) if 0 <= i + shift < n_residues else None
        if k is not None:
            out[:, i] = coords[:, k]
    return out


def _bonded(c_previous: np.ndarray, n: np.ndarray) -> np.ndarray:
    """ (M, R): the previous residue's C is bonded to this residue's N in that model. """

    with np.errstate(invalid='ignore'):
        return np.linalg.norm(n - c_previous, axis=-1) <= PEPTIDE_BOND_MAX


def chain_rows(pdb_id: str, chain: _Chain) -> tuple[list, list]:
    """ The ensemble_residues and bond_order rows of one chain. """

    coords = chain.coords
    n, ca, c = (_atom_coords(chain, coords, name) for name in ('N', 'CA', 'C'))
    c_prev, n_next = _atom_coords(chain, coords, 'C', -1), _atom_coords(chain, coords, 'N', 1)
    linked = _bonded(c_prev, n)  # (M, R): peptide bond to the previous residue
    linked_next = np.zeros_like(linked)
    linked_next[:, :-1] = linked[:, 1:]
    phi = np.where(linked, _dihedrals(c_prev, n, ca, c), np.nan)
    psi = np.where(linked_next, _dihedrals(n, ca, c, n_next), np.nan)
    s_phi, s_psi = angular_order(phi), angular_order(psi)

    ca_atoms = [chain.atom(i, 'CA') for i in range(len(chain.residues))]
    in_all = np.isfinite(coords[:, :, 0]).all(axis=0)
    fit_all = np.array([k for k in ca_atoms if k is not None and in_all[k]], dtype=int)
    if len(fit_all) < 3:
        return [], []
    with np.errstate(invalid='ignore'):
        well_defined = s_phi + s_psi >= CORE_MIN_ORDER
    core = [i for i, k in enumerate(ca_atoms) if k is not None and in_all[k] and well_defined[i]]
    if len(core) >= MIN_CORE:
        fitted = fit_ensemble(coords, np.array([ca_atoms[i] for i in core]))
    else:
        core = []
        fitted = fit_ensemble(coords, fit_all)
    core = set(core)
    fitted_all = fit_ensemble(coords, fit_all) if core else fitted

    def msf(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """ Mean square fluctuation of each atom about its mean over the models it is in, and that count. """
        present = np.isfinite(points[:, :, 0])
        count = present.sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)  # atoms in no model: NaN
            mean = np.nanmean(points, axis=0)
            return np.nanmean(((points - mean) ** 2).sum(axis=-1), axis=0), count

    atom_msf, atom_count = msf(fitted)
    ca_msf_all, _ = msf(fitted_all)
    side_atoms = [[] for _ in chain.residues]
    for k, (i, atom_name) in enumerate(chain.atoms):
        if atom_name not in MAIN_CHAIN and atom_count[k] >= 2:
            side_atoms[i].append(k)
    residue_rows = []
    for i, (key, name) in enumerate(chain.residues):
        k_ca = ca_atoms[i]
        if k_ca is None or atom_count[k_ca] < 2:
            continue
        backbone = [k for k in (chain.atom(i, 'N'), k_ca, chain.atom(i, 'C')) if k is not None and atom_count[k] >= 2]
        side = side_atoms[i]
        residue_rows.append(dict(
            pdb_id=pdb_id, **key, n_models=int(atom_count[k_ca]),
            s_phi=None if np.isnan(s_phi[i]) else float(s_phi[i]),
            s_psi=None if np.isnan(s_psi[i]) else float(s_psi[i]),
            in_core=i in core, rmsf_ca=float(np.sqrt(atom_msf[k_ca])), rmsf_ca_all=float(np.sqrt(ca_msf_all[k_ca])),
            rmsf_backbone=float(np.sqrt(atom_msf[backbone].mean())),
            rmsf_sidechain=float(np.sqrt(atom_msf[side].mean())) if side else None, n_sidechain_atoms=len(side)))

    # Bond vectors, in the fitted frame: (residue index, vector, kind, (M, 3) vectors with NaN)
    n_f, ca_f, c_f, cb_f = (_atom_coords(chain, fitted, name) for name in ('N', 'CA', 'C', 'CB'))
    c_prev_f = _atom_coords(chain, fitted, 'C', -1)
    nh = np.where(linked[:, :, None], _unit(_unit(n_f - c_prev_f) + _unit(n_f - ca_f)), np.nan)
    ha = _unit(-(_unit(n_f - ca_f) + _unit(c_f - ca_f) + _unit(cb_f - ca_f)))
    cb = _unit(cb_f - ca_f)
    vectors = []
    for i, (key, name) in enumerate(chain.residues):
        if name != 'PRO':
            vectors.append((i, 'N-H', 'N-H', nh[:, i]))
        if name != 'GLY':
            vectors.append((i, 'CA-HA', 'CA-HA', ha[:, i]))
            if name != 'ALA':
                vectors.append((i, 'CA-CB', 'CA-CB', cb[:, i]))
        if name == 'TRP':
            ne1, cd1, ce2 = (_atom_coords(chain, fitted, a)[:, i] for a in ('NE1', 'CD1', 'CE2'))
            vectors.append((i, 'NE1-HE1', 'sidechain N-H', _unit(_unit(ne1 - cd1) + _unit(ne1 - ce2))))
        for vector, kind, a, b in SIDECHAIN_VECTORS.get(name, []):
            vectors.append((i, vector, kind, _unit(_atom_coords(chain, fitted, b)[:, i]
                                                   - _atom_coords(chain, fitted, a)[:, i])))
    bond_rows = []
    for i, vector, kind, values in vectors:
        defined = np.isfinite(values).all(axis=-1)
        if defined.sum() < 2:
            continue
        bond_rows.append(dict(pdb_id=pdb_id, **chain.residues[i][0], vector=vector, kind=kind,
                              n_models=int(defined.sum()), s2=ensemble_s2(values[defined])))
        bond_rows[-1]['s2_distinct'] = distinct_pairs_s2(bond_rows[-1]['s2'], bond_rows[-1]['n_models'])
    return residue_rows, bond_rows


def backbone_rows(pdb_id: str, chains: dict) -> list:
    rows = []
    for chain in chains.values():
        n, ca, c = (_atom_coords(chain, chain.coords, name) for name in ('N', 'CA', 'C'))
        for model in range(chain.n_models):
            for i, (key, _) in enumerate(chain.residues):
                if np.isnan(ca[model, i, 0]):
                    continue
                row = dict(pdb_id=pdb_id, model=model + 1, **key)
                for prefix, points in (('n', n), ('ca', ca), ('c', c)):
                    point = points[model, i]
                    finite = not np.isnan(point[0])
                    for axis, value in zip('xyz', point):
                        row['%s_%s' % (prefix, axis)] = float(value) if finite else None
                rows.append(row)
    return rows


def run(data) -> dict:
    """ data: structure.EntryData. """

    from reboxitory.stages.sidechains import deposited_structure

    structure = deposited_structure(data)
    protein = {chain.subchain for chain in data.protein_chains}
    chains = _collect(structure, protein)
    rows = {'ensemble_residues': [], 'bond_order': [], 'backbone': backbone_rows(data.pdb_id, chains)}
    if len(structure) > 1:
        for chain in chains.values():
            residue_rows, bond_rows = chain_rows(data.pdb_id, chain)
            rows['ensemble_residues'].extend(residue_rows)
            rows['bond_order'].extend(bond_rows)
    return rows


STAGE = EntryStage(name='ensembles', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
