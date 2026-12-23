""" Processing one PDB entry into rows of the tables in schema.py.

What is used: the first alternate conformation of each residue, and the polymer chains, of entries
with protein or nucleic acid. The core tables are about the protein chains; stages/nucleic.py has the
nucleic acids. Ligands and water are left out, but kept in EntryFile.hetero for the stages. Hydrogens
in the file are dropped (which ones there were is kept in EntryData.deposited_hydrogens); Reduce
adds hydrogens to every model (hydrogens.py), or without it N-H and aromatic C-H hydrogens are
placed on the heavy atoms. The core tables are for model 1, except ring_protons, which has every
model (NMR ensembles). After the core, the enabled stages (reboxitory/stages/) add their tables.
The full sequence of each protein entity, modeled or not, is kept for mapping BMRB residues.
The context of each protein chain is the first biological assembly in the file that contains it,
built from the assembly's operators; the chain's own copy (the identity operator, if the assembly
has one) is the reference copy that its residues, donors and contacts are reported for.
"""

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import freesasa
import gemmi
import numpy as np
from scipy.spatial import cKDTree

from reboxitory.chemistry import (AMBIGUITY_AMIDE_FLIP, AMBIGUITY_HIS, AROMATIC_CH, CH_BOND_LENGTH, HEAVY_ATOMS,
                                   MAX_ASA, NH_BOND_LENGTH, PEPTIDE_BOND_MAX, RING_CYCLES, RING_NAMES, RINGS,
                                   SIDECHAIN_NH)
from reboxitory.config import CONTACT_CUTOFF, RING_CURRENT_CUTOFF, SASA_CONTEXT, SASA_PROBE
from reboxitory.dssp import DsspError, run_dssp
from reboxitory.geometry import contact_measures, dihedral, place_bisector, place_dihedral, ring_plane
from reboxitory.hydrogens import Flip, add_reduce_hydrogens, fix_linked_nitrogens, haigh_mallion_g, linked_nitrogens
from reboxitory.stages import entry_stages

logger = logging.getLogger(__name__)

# Above this many atoms in an assembly, the asymmetric unit is used instead (very large capsids
#  and filaments would take too long, and their chains' surroundings are already in the asymmetric unit)
MAX_ASSEMBLY_ATOMS = 2_000_000

_CLASSIFIER = None


def _classifier() -> freesasa.Classifier:
    global _CLASSIFIER
    if _CLASSIFIER is None:
        _CLASSIFIER = freesasa.Classifier()
    return _CLASSIFIER


PROTEIN = (gemmi.PolymerType.PeptideL, gemmi.PolymerType.PeptideD)
NUCLEIC = (gemmi.PolymerType.Rna, gemmi.PolymerType.Dna, gemmi.PolymerType.DnaRnaHybrid)


class NothingToProcess(ValueError):
    """ The entry has no protein or nucleic acid chains (only a polysaccharide, for example), or only
    backbone traces: there is nothing to process, and it is skipped rather than failed. """

    def __init__(self, message: str = 'No protein or nucleic acid chains'):
        super().__init__(message)


def _polymer_spans(structure: gemmi.Structure, types: tuple):
    for chain in structure[0]:
        for span in chain.subchains():
            entity = structure.get_entity_of(span)
            if entity is not None and entity.entity_type == gemmi.EntityType.Polymer and entity.polymer_type in types:
                yield span


def check_chains(structure: gemmi.Structure) -> None:
    """ Raises NothingToProcess unless there are protein chains, or nucleic acid chains, with more than a
    backbone trace: Cα-only (protein) or phosphorus-only (nucleic acid) models, from low-resolution EM,
    early X-ray and NMR, give Reduce and every measurement nothing to work on. """

    protein = list(_polymer_spans(structure, PROTEIN))
    if protein:
        if not any(residue.find_atom('N', '*') and residue.find_atom('C', '*') for span in protein for residue in span):
            raise NothingToProcess('Only Cα atoms in the protein chains (a backbone trace)')
        return
    nucleic = list(_polymer_spans(structure, NUCLEIC))
    if not nucleic:
        raise NothingToProcess()
    if not any(residue.find_atom("C1'", '*') for span in nucleic for residue in span):
        raise NothingToProcess('Only phosphorus atoms in the nucleic acid chains (a backbone trace)')


@dataclass
class ReduceSettings:
    reduce: str
    het_dict: Optional[str]
    timeout: float


@dataclass
class Residue:
    subchain: str
    label_seq: int
    auth_chain: str
    auth_seq: int
    ins_code: str
    name: str
    atoms: dict  # atom name -> coordinates (asymmetric unit frame), hydrogens included
    mean_b: float
    previous: Optional['Residue'] = None
    next: Optional['Residue'] = None
    # Atoms in a covalent bond to another residue other than the chain's peptide bonds, of the kind
    #  hydrogens.linked_nitrogens finds (an N bonded to a carbon): the N, and the carbon if it is a polymer
    #  residue's. A cyclic peptide's first N and last C, a Lys NZ in an isopeptide, an N-glycosylated Asn ND2.
    linked: frozenset = frozenset()

    def key(self, prefix: str = '') -> dict:
        return {prefix + 'label_asym_id': self.subchain, prefix + 'label_seq_id': self.label_seq,
                prefix + 'auth_asym_id': self.auth_chain, prefix + 'auth_seq_id': self.auth_seq,
                prefix + 'ins_code': self.ins_code, prefix + 'comp_id': self.name}

    def has(self, *names: str) -> bool:
        return all(name in self.atoms for name in names)


@dataclass
class Copy:
    """ One copy of a polymer chain in an assembly. """
    subchain: str
    operator: str
    rotation: np.ndarray
    translation: np.ndarray

    def apply(self, coords: np.ndarray) -> np.ndarray:
        return coords @ self.rotation.T + self.translation

    @property
    def is_identity(self) -> bool:
        return np.allclose(self.rotation, np.eye(3)) and np.allclose(self.translation, 0.0)


@dataclass
class Context:
    assembly_id: str
    copies: list
    home: dict = field(default_factory=dict)  # subchain -> its reference Copy (protein; build_contexts' `nucleic`)


@dataclass
class Chain:
    subchain: str
    auth_chain: str
    entity_id: str
    is_protein: bool
    residues: list
    # Heavy atoms, for solvent accessibility
    coords: np.ndarray = None
    radii: np.ndarray = None
    atom_residue: np.ndarray = None  # index into residues for each atom
    atom_names: list = None  # the name of each of those atoms
    is_nucleic: bool = False  # RNA, DNA or a hybrid (not protein, and not another polymer such as PNA)


@dataclass
class EntryFile:
    """ An entry as read: the polymer structure (all models, first alternate conformation, no
    hydrogens), its metadata, and what was taken out of it. """
    structure: gemmi.Structure
    meta: dict
    block: gemmi.cif.Block  # the whole mmCIF block, for categories the structure doesn't keep (struct_conn, ...)
    # Everything that is not polymer, all models, first alternate conformation, without hydrogens:
    #  ligands, metal ions and waters, with their entities (EntityType NonPolymer, Branched, Water)
    hetero: gemmi.Structure
    # The hydrogens the file had on polymer residues: (model number, label_asym_id, label_seq_id) ->
    #  sorted atom names. Empty when the file has none (most X-ray entries).
    deposited_hydrogens: dict


@dataclass
class EntryData:
    """ Everything process_entry read and computed for an entry, for the stages (reboxitory/stages/).
    Coordinates are in the asymmetric unit frame; Copy.apply moves them into an assembly. """
    pdb_id: str
    file: EntryFile
    structure: gemmi.Structure  # polymer, all models, with hydrogens (Reduce's, or none if built)
    built: bool  # True: no Reduce; N-H and aromatic C-H hydrogens are placed by residue_donors/ring_hydrogens
    flips: dict  # (auth_asym_id, auth_seq_id, ins_code) -> hydrogens.Flip, Reduce's Asn/Gln/His decisions
    chains: list  # [Chain] of model 1: every polymer chain (protein or not)
    polymer: dict  # label_asym_id -> Chain
    protein_chains: list  # [Chain], the protein ones
    contexts: list  # [Context]: assemblies, each protein chain at home in exactly one
    context_of: dict  # protein label_asym_id -> its Context
    nucleic_contexts: list  # [Context]: the same for the nucleic acid chains
    dssp: dict  # (label_asym_id, label_seq_id) -> DSSP code; empty if DSSP didn't run
    dssp_ok: bool
    # Per heavy atom of each protein chain (aligned with Chain.coords/atom_names/atom_residue), Å²:
    #  the chain alone, and in its assembly context
    atom_sasa_chain: dict
    atom_sasa_assembly: dict
    _models: dict = field(default_factory=dict)
    # Files besides the mmCIF that stages read, {stage name: [Path, ...]} (EntryStage.sources)
    sources: dict = field(default_factory=dict)

    def model_chains(self, model: int) -> list:
        """ The chains of model `model` (1 is the first), as collect_chains gives them; cached. """
        if model == 1:
            return self.chains
        if model not in self._models:
            self._models[model] = collect_chains(self.structure, model - 1, self.file.hetero)
        return self._models[model]

    @property
    def n_models(self) -> int:
        return len(self.structure)


def _first(block: gemmi.cif.Block, tag: str) -> Optional[str]:
    values = [gemmi.cif.as_string(v) for v in block.find_values(tag)]
    values = [v for v in values if v not in ('', '?', '.')]
    return values[0] if values else None


def read_entry(path: Path) -> tuple[gemmi.Structure, dict]:
    """ The structure, reduced to what is used, and the entry metadata. """

    entry = read_entry_file(path)
    return entry.structure, entry.meta


def _deposited_hydrogens(structure: gemmi.Structure) -> dict:
    found = {}
    for number, model in enumerate(structure, start=1):
        for chain in model:
            for residue in chain:
                if residue.entity_type != gemmi.EntityType.Polymer:
                    continue
                names = sorted({atom.name for atom in residue if atom.is_hydrogen()})
                if names:
                    found[(number, residue.subchain, residue.label_seq)] = tuple(names)
    return found


def _hetero(structure: gemmi.Structure) -> gemmi.Structure:
    """ A copy with only the non-polymer residues (ligands, ions, water), without hydrogens. """

    copy = structure.clone()
    copy.remove_hydrogens()
    for model in copy:
        for chain in model:
            for index in reversed(range(len(chain))):
                if chain[index].entity_type == gemmi.EntityType.Polymer:
                    del chain[index]
    copy.remove_empty_chains()
    return copy


def read_entry_file(path: Path) -> EntryFile:
    """ The entry, split into the polymer structure that is used and what was taken out of it. """

    block = gemmi.cif.read(str(path)).sole_block()
    structure = gemmi.make_structure_from_block(block)
    structure.setup_entities()
    methods = [gemmi.cif.as_string(v) for v in block.find_values('_exptl.method')]
    meta = {
        'method': '; '.join(m for m in methods if m) or None,
        'resolution': structure.resolution or None,
        'title': _first(block, '_struct.title'),
        'deposition_date': _first(block, '_pdbx_database_status.recvd_initial_deposition_date'),
        'n_models': len(structure),
        'entity_descriptions': {row.str(0): (row.str(1) or None) if row.has(1) else None
                                for row in block.find('_entity.', ['id', '?pdbx_description'])},
    }
    structure.remove_alternative_conformations()
    deposited = _deposited_hydrogens(structure)
    hetero = _hetero(structure)
    structure.remove_hydrogens()
    structure.remove_ligands_and_waters()
    structure.remove_empty_chains()
    return EntryFile(structure=structure, meta=meta, block=block, hetero=hetero, deposited_hydrogens=deposited)


def _one_letter(name: str) -> str:
    info = gemmi.find_tabulated_residue(name)
    code = info.one_letter_code.upper() if info is not None and info.found() else ''
    return code if code.isalpha() else 'X'


def collect_chains(structure: gemmi.Structure, model: int = 0, hetero: Optional[gemmi.Structure] = None) -> list[Chain]:
    """ The polymer chains of one model (0 is model 1). Residue atoms include hydrogens; the
    coordinates and radii for solvent accessibility are of the heavy atoms only. hetero: the entry's
    ligands, glycans, ions and water (EntryFile.hetero), for the links to them (Residue.linked). """

    classifier = _classifier()
    context = hetero[model] if hetero is not None and len(hetero) == len(structure) else None
    linked = {}
    for link in linked_nitrogens(structure[model], context):
        linked.setdefault(link.key[:3], set()).add(link.key[3])
        if link.partner_in_model:
            linked.setdefault(link.partner[:3], set()).add(link.partner[3])
    chains = []
    for gemmi_chain in structure[model]:
        for span in gemmi_chain.subchains():
            entity = structure.get_entity_of(span)
            if entity is None or entity.entity_type != gemmi.EntityType.Polymer:
                continue
            is_protein = entity.polymer_type in PROTEIN
            residues, coords, radii, owners, names = [], [], [], [], []
            for res in span:
                atoms = {}
                b_values = []
                for atom in res:
                    atoms.setdefault(atom.name, np.array(atom.pos.tolist()))
                    if atom.is_hydrogen():
                        continue
                    b_values.append(atom.b_iso)
                    radius = classifier.radius(res.name, atom.name)
                    if radius <= 0:
                        radius = atom.element.vdw_r
                    coords.append(atom.pos.tolist())
                    radii.append(radius)
                    owners.append(len(residues))
                    names.append(atom.name)
                residues.append(Residue(subchain=res.subchain, label_seq=res.label_seq, auth_chain=gemmi_chain.name,
                                        auth_seq=res.seqid.num, ins_code=res.seqid.icode.strip(), name=res.name,
                                        atoms=atoms, mean_b=float(np.mean(b_values)) if b_values else None,
                                        linked=frozenset(linked.get((gemmi_chain.name, res.seqid.num,
                                                                     res.seqid.icode.strip()), ()))))
            if not residues:
                continue
            for before, after in zip(residues, residues[1:]):
                if before.has('C') and after.has('N') and \
                        np.linalg.norm(before.atoms['C'] - after.atoms['N']) <= PEPTIDE_BOND_MAX:
                    before.next, after.previous = after, before
            chains.append(Chain(subchain=span.subchain_id(), auth_chain=gemmi_chain.name, entity_id=entity.name,
                                is_protein=is_protein, residues=residues,
                                coords=np.array(coords, dtype=float).reshape(-1, 3), radii=np.array(radii, dtype=float),
                                atom_residue=np.array(owners, dtype=int), atom_names=names,
                                is_nucleic=entity.polymer_type in NUCLEIC))
    return chains


# ----------------------------------------------------------------------------------------------------------
# Assemblies
# ----------------------------------------------------------------------------------------------------------

def build_contexts(structure: gemmi.Structure, chains: list[Chain], nucleic: bool = False) -> list[Context]:
    """ The assembly context of every protein chain (nucleic: of every nucleic acid chain instead). A
    chain is placed in the first assembly that contains it, or in the asymmetric unit if none does. """

    polymer = {chain.subchain: chain for chain in chains}
    wanted = [chain.subchain for chain in chains if (chain.is_nucleic if nucleic else chain.is_protein)]
    contexts, placed = [], set()

    for assembly in structure.assemblies:
        copies = []
        for generator in assembly.generators:
            subchains = [s for s in generator.subchains if s in polymer]
            for operator in generator.operators:
                rotation = np.array(operator.transform.mat.tolist())
                translation = np.array(operator.transform.vec.tolist())
                copies.extend(Copy(s, operator.name, rotation, translation) for s in subchains)
        homes = [s for s in wanted if s not in placed and any(c.subchain == s for c in copies)]
        if not homes:
            continue
        if sum(len(polymer[c.subchain].coords) for c in copies) > MAX_ASSEMBLY_ATOMS:
            logger.info('Assembly %s of %s is too large; using the asymmetric unit', assembly.name, structure.name)
            continue
        context = Context(assembly.name, copies)
        for subchain in homes:
            candidates = [c for c in copies if c.subchain == subchain]
            context.home[subchain] = next((c for c in candidates if c.is_identity), candidates[0])
            placed.add(subchain)
        contexts.append(context)

    remaining = [s for s in wanted if s not in placed]
    if remaining:
        identity = [Copy(s, '1', np.eye(3), np.zeros(3)) for s in polymer]
        context = Context('asym', identity)
        context.home = {c.subchain: c for c in identity if c.subchain in remaining}
        contexts.append(context)
    return contexts


# ----------------------------------------------------------------------------------------------------------
# Solvent accessibility
# ----------------------------------------------------------------------------------------------------------

def atom_areas(coords: np.ndarray, radii: np.ndarray) -> np.ndarray:
    if len(coords) == 0:
        return np.zeros(0)
    parameters = freesasa.Parameters({'probe-radius': SASA_PROBE, 'n-threads': 1})
    result = freesasa.calcCoord(coords.ravel().tolist(), radii.tolist(), parameters)
    return np.array([result.atomArea(i) for i in range(len(coords))])


def residue_sums(chain: Chain, areas: np.ndarray) -> np.ndarray:
    return np.bincount(chain.atom_residue, weights=areas, minlength=len(chain.residues))


def assembly_sasa(context: Context, polymer: dict) -> dict[str, np.ndarray]:
    """ Per-residue SASA of each home chain in its assembly context. Only atoms close enough to touch
    a home chain's surface are included. """

    return {subchain: residue_sums(polymer[subchain], areas)
            for subchain, areas in assembly_atom_sasa(context, polymer).items()}


def assembly_atom_sasa(context: Context, polymer: dict) -> dict[str, np.ndarray]:
    """ Per-atom SASA (heavy atoms, as in Chain.coords) of each home chain in its assembly context. """

    home_chains = list(context.home)
    home_coords = [context.home[s].apply(polymer[s].coords) for s in home_chains]
    home_all = np.concatenate(home_coords)
    tree = cKDTree(home_all)
    home_copies = {(c.subchain, c.operator) for c in context.home.values()}

    others, other_radii = [], []
    for copy in context.copies:
        if (copy.subchain, copy.operator) in home_copies:
            continue
        chain = polymer[copy.subchain]
        coords = copy.apply(chain.coords)
        distances, _ = tree.query(coords, distance_upper_bound=SASA_CONTEXT)
        near = np.isfinite(distances)
        if near.any():
            others.append(coords[near])
            other_radii.append(chain.radii[near])

    coords = np.concatenate([home_all] + others)
    radii = np.concatenate([polymer[s].radii for s in home_chains] + other_radii)
    areas = atom_areas(coords, radii)
    result, start = {}, 0
    for subchain, chain_coords in zip(home_chains, home_coords):
        result[subchain] = areas[start:start + len(chain_coords)]
        start += len(chain_coords)
    return result


# ----------------------------------------------------------------------------------------------------------
# Rings and donors
# ----------------------------------------------------------------------------------------------------------

def residue_rings(residue: Residue) -> list[dict]:
    rings = []
    for ring_name, atom_names in RINGS.get(residue.name, {}).items():
        if not residue.has(*atom_names):
            continue
        coords = np.array([residue.atoms[name] for name in atom_names])
        centroid, normal, rmsd = ring_plane(coords)
        padded = np.full((6, 3), np.nan)
        padded[:len(coords)] = coords
        cycle = np.array([residue.atoms[name] for name in RING_CYCLES[ring_name]])
        rings.append({'ring_name': ring_name, 'centroid': centroid, 'normal': normal, 'planarity_rmsd': rmsd,
                      'atoms': padded, 'cycle': cycle})
    return rings


def ring_hydrogens(residue: Residue, built: bool = True) -> list[dict]:
    """ The aromatic C-H hydrogens of a residue: placed on the ring (built), or Reduce's. """

    protons = []
    for carbon, h_name, (a, b), ring_name in AROMATIC_CH.get(residue.name, []):
        if built:
            if not residue.has(carbon, a, b):
                continue
            h = place_bisector(residue.atoms[carbon], residue.atoms[a], residue.atoms[b], CH_BOND_LENGTH)
        elif residue.has(carbon, h_name):
            h = residue.atoms[h_name]
        else:
            continue
        protons.append({'atom': h_name, 'carbon': carbon, 'ring_name': ring_name, 'h': h})
    return protons


def _reduce_ambiguity(name: str, ambiguity: Optional[str], flip: Optional[Flip]) -> Optional[str]:
    """ With Reduce, Asn/Gln/His are ambiguous only where its flip decision was uncertain (X) or both
    orientations clash (C), or it made none; Lys NH3+ stays a rotor. """

    if ambiguity in (AMBIGUITY_AMIDE_FLIP, AMBIGUITY_HIS):
        return ambiguity if flip is None or flip.category in ('X', 'C') else None
    return ambiguity


def residue_donors(residue: Residue, built: bool = True, flip: Optional[Flip] = None) -> list[dict]:
    """ The N-H of a residue. built: place the hydrogens on the heavy atoms; otherwise use the
    hydrogens in the structure (from Reduce), and leave out any N-H it has none for (such as the
    His ring N that Reduce left unprotonated). """

    donors = []
    previous = residue.previous
    # The amide N of a chain, or a first N bonded to another residue (a cyclic or lasso peptide's ring,
    #  whose H hydrogens.fix_linked_nitrogens placed; without Reduce there is no C to place it from)
    if residue.name != 'PRO' and residue.has('N', 'CA') and (previous is not None or 'N' in residue.linked):
        if built:
            h = place_bisector(residue.atoms['N'], previous.atoms['C'], residue.atoms['CA'], NH_BOND_LENGTH) \
                if previous is not None else None
        else:
            h = residue.atoms.get('H')
        if h is not None:
            donors.append({'donor_atom': 'N', 'h_atom': 'H', 'donor_kind': 'backbone', 'ambiguity': None,
                           'n': residue.atoms['N'], 'h': h})
    for donor, h_name, placement, ambiguity in SIDECHAIN_NH.get(residue.name, []):
        if not built:
            if residue.has(donor, h_name):
                donors.append({'donor_atom': donor, 'h_atom': h_name, 'donor_kind': 'sidechain',
                               'ambiguity': _reduce_ambiguity(residue.name, ambiguity, flip),
                               'n': residue.atoms[donor], 'h': residue.atoms[h_name]})
            continue
        if placement[0] == 'bisector':
            a, b = placement[1]
            if not residue.has(donor, a, b):
                continue
            h = place_bisector(residue.atoms[donor], residue.atoms[a], residue.atoms[b], NH_BOND_LENGTH)
        else:
            (a, b), angle, torsion = placement[1], placement[2], placement[3]
            if not residue.has(donor, a, b):
                continue
            h = place_dihedral(residue.atoms[a], residue.atoms[b], residue.atoms[donor], NH_BOND_LENGTH, angle, torsion)
        donors.append({'donor_atom': donor, 'h_atom': h_name, 'donor_kind': 'sidechain', 'ambiguity': ambiguity,
                       'n': residue.atoms[donor], 'h': h})
    return donors


def backbone_dihedrals(residue: Residue) -> tuple[Optional[float], Optional[float]]:
    phi = psi = None
    if residue.has('N', 'CA', 'C'):
        if residue.previous is not None:
            phi = dihedral(residue.previous.atoms['C'], residue.atoms['N'], residue.atoms['CA'], residue.atoms['C'])
        if residue.next is not None:
            psi = dihedral(residue.atoms['N'], residue.atoms['CA'], residue.atoms['C'], residue.next.atoms['N'])
    return phi, psi


def _id(residue: Residue, name: str) -> str:
    return '%s:%d:%s' % (residue.subchain, residue.label_seq, name)


# ----------------------------------------------------------------------------------------------------------
# The entry
# ----------------------------------------------------------------------------------------------------------

def _dssp_structure(structure: gemmi.Structure, protein: set) -> gemmi.Structure:
    """ A copy of model 1 with only the protein chains, without hydrogens, for mkdssp. """

    copy = structure.clone()
    while len(copy) > 1:
        del copy[len(copy) - 1]
    copy.remove_hydrogens()
    for chain in copy[0]:
        for index in reversed(range(len(chain))):
            if chain[index].subchain not in protein:
                del chain[index]
    copy.remove_empty_chains()
    return copy


def entity_rows(pdb_id: str, structure: gemmi.Structure, protein_chains: list[Chain], descriptions: dict) -> list[dict]:
    """ The full sequence of every protein entity with a modeled chain. """

    n_chains = {}
    for chain in protein_chains:
        n_chains[chain.entity_id] = n_chains.get(chain.entity_id, 0) + 1
    rows = []
    for entity in structure.entities:
        if entity.name not in n_chains:
            continue
        # Microheterogeneity: several residues deposited at one position, as "ALA,GLY"
        comp_ids = [name.split(',')[0] for name in entity.full_sequence]
        rows.append({'pdb_id': pdb_id, 'entity_id': entity.name, 'description': descriptions.get(entity.name),
                     'length': len(comp_ids), 'sequence': ''.join(_one_letter(name) for name in comp_ids),
                     'comp_ids': comp_ids, 'n_chains': n_chains[entity.name]})
    return rows


def process_entry(pdb_id: str, path: Path, mkdssp: Optional[str], dssp_data_dir: Optional[Path],
                  reduce: Optional[ReduceSettings] = None, sources: Optional[dict] = None) -> dict:
    """ All the rows for one entry: {'entry': {...}, 'chains': [...], 'residues': [...], ...}.
    With reduce, Reduce adds the hydrogens (an entry it fails on is an error); without, they are
    placed on the heavy atoms. An entry with nucleic acid chains and no protein has no rows in the
    tables about protein chains, only in those of the stages that look at everything. """

    entry_file = read_entry_file(path)
    structure, meta = entry_file.structure, dict(entry_file.meta)
    check_chains(structure)
    flips, built = {}, reduce is None
    if reduce is not None:
        flips = add_reduce_hydrogens(structure, reduce.reduce, reduce.het_dict, reduce.timeout,
                                     context=entry_file.hetero)
        fix_linked_nitrogens(structure, entry_file.hetero)
    chains = collect_chains(structure, 0, entry_file.hetero)
    polymer = {chain.subchain: chain for chain in chains}
    protein_chains = [chain for chain in chains if chain.is_protein]

    dssp, dssp_ok = {}, False
    if mkdssp and protein_chains:
        try:
            dssp = run_dssp(_dssp_structure(structure, {c.subchain for c in protein_chains}), mkdssp, dssp_data_dir)
            dssp_ok = True
        except DsspError as error:
            meta['dssp_error'] = str(error)
            logger.warning('%s: %s', pdb_id, error)

    contexts = build_contexts(structure, chains)
    context_of = {subchain: context for context in contexts for subchain in context.home}

    atom_sasa_chain = {c.subchain: atom_areas(c.coords, c.radii) for c in protein_chains}
    atom_sasa_assembly = {}
    for context in contexts:
        atom_sasa_assembly.update(assembly_atom_sasa(context, polymer))
    sasa_chain = {s: residue_sums(polymer[s], areas) for s, areas in atom_sasa_chain.items()}
    sasa_assembly = {s: residue_sums(polymer[s], areas) for s, areas in atom_sasa_assembly.items()}

    descriptions = meta.pop('entity_descriptions')
    rows = {'entities': entity_rows(pdb_id, structure, protein_chains, descriptions),
            'chains': [], 'residues': [], 'rings': [], 'donors': [], 'contacts': []}
    # Per chain: rings and donors with the residue they belong to, in the asymmetric unit frame
    chain_rings, chain_donors = {}, {}
    for chain in protein_chains:
        context = context_of[chain.subchain]
        rows['chains'].append({
            'pdb_id': pdb_id, 'label_asym_id': chain.subchain, 'auth_asym_id': chain.auth_chain,
            'entity_id': chain.entity_id, 'n_residues': len(chain.residues),
            'sequence': ''.join(_one_letter(r.name) for r in chain.residues),
            'assembly_id': context.assembly_id, 'assembly_copies': len(context.copies)})
        chain_rings[chain.subchain], chain_donors[chain.subchain] = [], []
        for index, residue in enumerate(chain.residues):
            ss = dssp.get((residue.subchain, residue.label_seq)) if dssp_ok else None
            phi, psi = backbone_dihedrals(residue)
            max_asa = MAX_ASA.get(residue.name)
            alone = float(sasa_chain[chain.subchain][index])
            in_assembly = float(sasa_assembly[chain.subchain][index])
            expected = HEAVY_ATOMS.get(residue.name)
            flip = flips.get((residue.auth_chain, residue.auth_seq, residue.ins_code))
            rows['residues'].append(dict(
                pdb_id=pdb_id, **residue.key(),
                reduce_flipped=flip.flipped if flip else None, reduce_flip_category=flip.category if flip else None,
                complete=None if expected is None else all(name in residue.atoms for name in expected),
                dssp=ss, phi=phi, psi=psi, sasa_chain=alone, sasa_assembly=in_assembly,
                rsa_chain=alone / max_asa if max_asa else None, rsa_assembly=in_assembly / max_asa if max_asa else None,
                mean_b=residue.mean_b))
            for ring in residue_rings(residue):
                ring['residue'], ring['dssp'] = residue, ss
                chain_rings[chain.subchain].append(ring)
                rows['rings'].append(dict(
                    pdb_id=pdb_id, **residue.key(), ring_name=ring['ring_name'],
                    ring_id=_id(residue, ring['ring_name']),
                    cx=ring['centroid'][0], cy=ring['centroid'][1], cz=ring['centroid'][2],
                    nx=ring['normal'][0], ny=ring['normal'][1], nz=ring['normal'][2],
                    planarity_rmsd=ring['planarity_rmsd'], dssp=ss))
            for donor in residue_donors(residue, built, flip):
                donor['residue'], donor['dssp'] = residue, ss
                chain_donors[chain.subchain].append(donor)
                rows['donors'].append(dict(
                    pdb_id=pdb_id, **residue.key(), donor_atom=donor['donor_atom'], h_atom=donor['h_atom'],
                    donor_id=_id(residue, donor['h_atom']), donor_kind=donor['donor_kind'],
                    ambiguity=donor['ambiguity'], nx=donor['n'][0], ny=donor['n'][1], nz=donor['n'][2],
                    hx=donor['h'][0], hy=donor['h'][1], hz=donor['h'][2], dssp=ss))

    for context in contexts:
        rows['contacts'].extend(_contacts(pdb_id, context, chain_rings, chain_donors))

    rows['ring_protons'], _ring_models = [], []
    for model in range(len(structure)):
        model_chains = chains if model == 0 else collect_chains(structure, model, entry_file.hetero)
        _ring_models.append(None if model == 0 else model_chains)
        rows['ring_protons'].extend(_ring_protons(pdb_id, model + 1, structure, model_chains, built))

    data = EntryData(pdb_id=pdb_id, file=entry_file, structure=structure, built=built, flips=flips, chains=chains,
                     polymer=polymer, protein_chains=protein_chains, contexts=contexts, context_of=context_of,
                     nucleic_contexts=build_contexts(structure, chains, nucleic=True),
                     dssp=dssp, dssp_ok=dssp_ok, atom_sasa_chain=atom_sasa_chain,
                     atom_sasa_assembly=atom_sasa_assembly, sources=dict(sources or {}))
    data._models.update({model + 1: c for model, c in enumerate(_ring_models) if c is not None})
    for stage in entry_stages():
        stage_rows = stage.run(data)
        missing = set(stage.tables) - set(stage_rows)
        if missing:
            raise ValueError('Stage %s returned no rows for %s' % (stage.name, ', '.join(sorted(missing))))
        rows.update({table: stage_rows[table] for table in stage.tables})

    entry = dict(pdb_id=pdb_id, status='ok', error=meta.pop('dssp_error', None), dssp_ok=dssp_ok,
                 n_protein_chains=len(protein_chains), n_nucleic_chains=sum(c.is_nucleic for c in chains),
                 hydrogens='built' if built else 'reduce',
                 n_models_used=len(structure), **meta)
    return {'entry': entry, **rows}


def _contacts(pdb_id: str, context: Context, chain_rings: dict, chain_donors: dict) -> list[dict]:
    """ Donor-ring pairs within CONTACT_CUTOFF: donors of the context's home chains, in their
    reference copies, against the rings of every protein chain copy in the assembly. """

    ring_copies = [(copy, ring) for copy in context.copies for ring in chain_rings.get(copy.subchain, [])]
    donors = [(context.home[s], donor) for s in context.home for donor in chain_donors.get(s, [])]
    if not ring_copies or not donors:
        return []

    centroids = np.array([copy.apply(ring['centroid'][None])[0] for copy, ring in ring_copies])
    normals = np.array([ring['normal'] @ copy.rotation.T for copy, ring in ring_copies])
    ring_atoms = np.array([copy.apply(ring['atoms']) for copy, ring in ring_copies])
    n_coords = np.array([copy.apply(donor['n'][None])[0] for copy, donor in donors])
    h_coords = np.array([copy.apply(donor['h'][None])[0] for copy, donor in donors])

    pairs = []
    for donor_index, ring_indices in enumerate(cKDTree(centroids).query_ball_point(h_coords, CONTACT_CUTOFF)):
        donor_copy, donor = donors[donor_index]
        for ring_index in ring_indices:
            ring_copy, ring = ring_copies[ring_index]
            same_copy = ring_copy.subchain == donor_copy.subchain and ring_copy.operator == donor_copy.operator
            if same_copy and ring['residue'] is donor['residue']:
                continue
            pairs.append((donor_index, ring_index, same_copy))
    if not pairs:
        return []

    d_index = np.array([p[0] for p in pairs])
    r_index = np.array([p[1] for p in pairs])
    measures = contact_measures(n_coords[d_index], h_coords[d_index], centroids[r_index], normals[r_index],
                                ring_atoms[r_index])
    rows = []
    for row, (donor_index, ring_index, same_copy) in enumerate(pairs):
        donor_copy, donor = donors[donor_index]
        ring_copy, ring = ring_copies[ring_index]
        d_res, r_res = donor['residue'], ring['residue']
        record = dict(pdb_id=pdb_id, assembly_id=context.assembly_id, **d_res.key('donor_'),
                      donor_atom=donor['donor_atom'], h_atom=donor['h_atom'], donor_id=_id(d_res, donor['h_atom']),
                      donor_kind=donor['donor_kind'], donor_ambiguity=donor['ambiguity'], donor_dssp=donor['dssp'],
                      **r_res.key('ring_'), ring_name=ring['ring_name'], ring_id=_id(r_res, ring['ring_name']),
                      ring_dssp=ring['dssp'], ring_operator=ring_copy.operator, interchain=not same_copy,
                      seq_sep=r_res.label_seq - d_res.label_seq if same_copy else None)
        record.update({name: float(values[row]) for name, values in measures.items()})
        rows.append(record)
    return rows


def _ring_protons(pdb_id: str, model: int, structure: gemmi.Structure, chains: list[Chain], built: bool) -> list[dict]:
    """ The aromatic C-H protons of one model's protein chains, each with the Haigh-Mallion factor
    (hydrogens.haigh_mallion_g) summed over the rings of each type within RING_CURRENT_CUTOFF of it:
    the rings of its own chain copy ("chain"), and those of every chain copy of its assembly
    ("assembly"). The proton's own residue's rings are left out. """

    polymer = {chain.subchain: chain for chain in chains}
    rows = []
    for context in build_contexts(structure, chains):
        ring_copies, protons = [], []
        for copy in context.copies:
            for residue in polymer[copy.subchain].residues:
                for ring in residue_rings(residue):
                    ring_copies.append((copy, residue, ring['ring_name'], copy.apply(ring['cycle'])))
        for subchain, home in context.home.items():
            for residue in polymer[subchain].residues:
                for proton in ring_hydrogens(residue, built):
                    protons.append((home, residue, proton, home.apply(proton['h'][None])[0]))
        if not protons:
            continue

        points = np.array([p[3] for p in protons])
        sums = {(kind, scope): np.zeros(len(protons)) for kind in RING_NAMES for scope in ('chain', 'assembly')}
        count = np.zeros(len(protons), dtype=int)
        nearest = np.full(len(protons), np.inf)
        nearest_id = [None] * len(protons)
        tree = cKDTree(points)
        for ring_copy, ring_residue, ring_name, cycle in ring_copies:
            indices = tree.query_ball_point(cycle.mean(axis=0), RING_CURRENT_CUTOFF)
            same_copy = [protons[i][0].subchain == ring_copy.subchain and protons[i][0].operator == ring_copy.operator
                         for i in indices]
            keep = [i for i, same in zip(indices, same_copy) if not (same and protons[i][1] is ring_residue)]
            if not keep:
                continue
            keep = np.array(keep)
            g = haigh_mallion_g(points[keep], cycle)
            distance = np.linalg.norm(points[keep] - cycle.mean(axis=0), axis=-1)
            for i, value, d in zip(keep, g, distance):
                sums[(ring_name, 'assembly')][i] += value
                if protons[i][0].subchain == ring_copy.subchain and protons[i][0].operator == ring_copy.operator:
                    sums[(ring_name, 'chain')][i] += value
                count[i] += 1
                if d < nearest[i]:
                    nearest[i], nearest_id[i] = d, '%s:%s' % (_id(ring_residue, ring_name), ring_copy.operator)

        for i, (home, residue, proton, h) in enumerate(protons):
            row = dict(pdb_id=pdb_id, model=model, **residue.key(), atom=proton['atom'], carbon=proton['carbon'],
                       ring_name=proton['ring_name'], assembly_id=context.assembly_id,
                       hx=float(h[0]), hy=float(h[1]), hz=float(h[2]), n_rings=int(count[i]),
                       nearest_ring=nearest_id[i], d_nearest_ring=float(nearest[i]) if nearest_id[i] else None)
            for (kind, scope), values in sums.items():
                row['g_%s_%s' % (kind.lower(), scope)] = float(values[i])
            rows.append(row)
    return rows
