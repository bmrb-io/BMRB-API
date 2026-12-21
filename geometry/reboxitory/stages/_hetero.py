""" Shared by covalent_links.py and interactions.py: the non-polymer residues of an entry (ligands,
metal ions, waters, glycans), their copies in an assembly, the kind of each subchain, and the
file's _struct_conn records.

The core keeps the non-polymer atoms in EntryData.file.hetero (all models, first alternate
conformation, no hydrogens), read before Reduce runs, so their coordinates are the file's.
Context.copies has only polymer chains; hetero_copies places the non-polymer subchains with the
same assembly generators.
"""

from dataclasses import dataclass
from typing import Optional

import gemmi
import numpy as np

from reboxitory.structure import PROTEIN, Copy

# Kinds of residue (and of the partners in covalent_links and interactions)
PROTEIN_KIND = 'protein'
POLYMER_KIND = 'polymer'  # a polymer that is not protein: nucleic acids
BRANCHED_KIND = 'branched'  # oligosaccharides deposited as branched entities
LIGAND_KIND = 'ligand'
METAL_KIND = 'metal'  # a non-polymer residue of one metal atom (an ion)
WATER_KIND = 'water'


@dataclass
class HetResidue:
    """ A non-polymer residue of model 1. """
    subchain: str
    auth_chain: str
    auth_seq: int
    ins_code: str
    name: str
    kind: str  # ligand, metal, water or branched
    atom_names: list
    elements: list  # element symbols, as gemmi gives them ("Zn", "O", ...)
    coords: np.ndarray  # (n, 3), asymmetric unit frame
    label_seq: Optional[int] = None  # non-polymer residues have none

    def key(self, prefix: str = '') -> dict:
        return {prefix + 'label_asym_id': self.subchain, prefix + 'label_seq_id': None,
                prefix + 'auth_asym_id': self.auth_chain, prefix + 'auth_seq_id': self.auth_seq,
                prefix + 'ins_code': self.ins_code, prefix + 'comp_id': self.name}


def is_metal(element: str) -> bool:
    return gemmi.Element(element).is_metal


def subchain_kinds(structure: gemmi.Structure) -> dict:
    """ label_asym_id -> kind, from the entities (non-polymer subchains are "ligand" here; a
    residue is "metal" by its atoms, see residue_kind). """

    kinds = {}
    for entity in structure.entities:
        if entity.entity_type == gemmi.EntityType.Polymer:
            kind = PROTEIN_KIND if entity.polymer_type in PROTEIN else POLYMER_KIND
        elif entity.entity_type == gemmi.EntityType.Water:
            kind = WATER_KIND
        elif entity.entity_type == gemmi.EntityType.Branched:
            kind = BRANCHED_KIND
        else:
            kind = LIGAND_KIND
        for subchain in entity.subchains:
            kinds[subchain] = kind
    return kinds


def residue_kind(residue: gemmi.Residue) -> str:
    if residue.entity_type == gemmi.EntityType.Water:
        return WATER_KIND
    if residue.entity_type == gemmi.EntityType.Branched:
        return BRANCHED_KIND
    if len(residue) == 1 and residue[0].element.is_metal:
        return METAL_KIND
    return LIGAND_KIND


def hetero_residues(data) -> dict:
    """ {label_asym_id: [HetResidue]} of model 1 of data.file.hetero. """

    found = {}
    hetero = data.file.hetero
    if len(hetero) == 0:
        return found
    for chain in hetero[0]:
        for residue in chain:
            atoms = [atom for atom in residue if not atom.is_hydrogen()]
            if not atoms:
                continue
            found.setdefault(residue.subchain, []).append(HetResidue(
                subchain=residue.subchain, auth_chain=chain.name, auth_seq=residue.seqid.num,
                ins_code=residue.seqid.icode.strip(), name=residue.name, kind=residue_kind(residue),
                atom_names=[atom.name for atom in atoms], elements=[atom.element.name for atom in atoms],
                coords=np.array([atom.pos.tolist() for atom in atoms], dtype=float).reshape(-1, 3)))
    return found


def _assembly(structure: gemmi.Structure, name: str):
    for assembly in structure.assemblies:
        if assembly.name == name:
            return assembly
    return None


def hetero_copies(structure: gemmi.Structure, assembly_id: str, subchains) -> list:
    """ The copies of the non-polymer subchains in an assembly (core Context.assembly_id), by the
    assembly's own generators: [Copy]. The asymmetric unit ("asym", the core's fallback) has one
    identity copy of each. """

    subchains = set(subchains)
    assembly = None if assembly_id == 'asym' else _assembly(structure, assembly_id)
    if assembly is None:
        return [Copy(s, '1', np.eye(3), np.zeros(3)) for s in sorted(subchains)]
    copies, seen = [], set()
    for generator in assembly.generators:
        listed = [s for s in generator.subchains if s in subchains]
        for operator in generator.operators:
            rotation = np.array(operator.transform.mat.tolist())
            translation = np.array(operator.transform.vec.tolist())
            for subchain in listed:
                if (subchain, operator.name) not in seen:
                    seen.add((subchain, operator.name))
                    copies.append(Copy(subchain, operator.name, rotation, translation))
    return copies


def assembly_subchains(structure: gemmi.Structure, assembly_id: str) -> Optional[set]:
    """ Every subchain an assembly lists, or None for the asymmetric unit (everything). """

    assembly = None if assembly_id == 'asym' else _assembly(structure, assembly_id)
    if assembly is None:
        return None
    return {s for generator in assembly.generators for s in generator.subchains}


# ----------------------------------------------------------------------------------------------------------
# _struct_conn
# ----------------------------------------------------------------------------------------------------------

def _value(row, index: int) -> Optional[str]:
    if index < 0 or not row.has(index):
        return None
    text = gemmi.cif.as_string(row[index])
    return None if text in ('', '?', '.') else text


def _int(text: Optional[str]) -> Optional[int]:
    try:
        return int(text) if text is not None else None
    except ValueError:
        return None


def _float(text: Optional[str]) -> Optional[float]:
    try:
        return float(text) if text is not None else None
    except ValueError:
        return None


_PARTNER_TAGS = {
    'label_asym_id': 'ptnr%d_label_asym_id', 'label_comp_id': 'ptnr%d_label_comp_id',
    'label_seq_id': 'ptnr%d_label_seq_id', 'label_atom_id': 'ptnr%d_label_atom_id',
    'alt_id': 'pdbx_ptnr%d_label_alt_id', 'ins_code': 'pdbx_ptnr%d_PDB_ins_code',
    'symmetry': 'ptnr%d_symmetry', 'auth_asym_id': 'ptnr%d_auth_asym_id', 'auth_comp_id': 'ptnr%d_auth_comp_id',
    'auth_seq_id': 'ptnr%d_auth_seq_id',
}
_RECORD_TAGS = ('id', 'conn_type_id', 'pdbx_role', 'pdbx_value_order', 'pdbx_dist_value')


def struct_conn(block: gemmi.cif.Block) -> list[dict]:
    """ The _struct_conn records as dicts: id, conn_type, role, value_order, file_distance, and
    p1/p2: {label_asym_id, label_seq_id, auth_asym_id, auth_seq_id, ins_code, comp_id, atom,
    alt_id, symmetry}. """

    table = block.find_mmcif_category('_struct_conn.')
    if not table:
        return []
    tags = [tag[len('_struct_conn.'):] for tag in table.tags]
    index = {tag: i for i, tag in enumerate(tags)}

    def column(name: str) -> int:
        return index.get(name, -1)

    records = []
    for row in table:
        record = {'id': _value(row, column('id')), 'conn_type': _value(row, column('conn_type_id')),
                  'role': _value(row, column('pdbx_role')), 'value_order': _value(row, column('pdbx_value_order')),
                  'file_distance': _float(_value(row, column('pdbx_dist_value')))}
        for n in (1, 2):
            raw = {name: _value(row, column(tag % n)) for name, tag in _PARTNER_TAGS.items()}
            record['p%d' % n] = {
                'label_asym_id': raw['label_asym_id'], 'label_seq_id': _int(raw['label_seq_id']),
                'auth_asym_id': raw['auth_asym_id'], 'auth_seq_id': _int(raw['auth_seq_id']),
                'ins_code': raw['ins_code'] or '', 'comp_id': raw['label_comp_id'] or raw['auth_comp_id'],
                'atom': raw['label_atom_id'], 'alt_id': raw['alt_id'], 'symmetry': raw['symmetry'] or '1_555'}
        records.append(record)
    return records


def link_key(label_asym_id: str, auth_seq_id: Optional[int], ins_code: str, atom: str) -> tuple:
    """ Identifies an atom across struct_conn and the structure (label_seq_id is missing for
    non-polymer residues, and waters share a label_asym_id, so the author number is used). """

    return (label_asym_id, auth_seq_id, ins_code or '', atom)


def recorded_pairs(records: list[dict]) -> dict:
    """ {frozenset of two link_keys: conn_type} for the records. """

    pairs = {}
    for record in records:
        keys = [link_key(record[p]['label_asym_id'], record[p]['auth_seq_id'], record[p]['ins_code'],
                         record[p]['atom']) for p in ('p1', 'p2')]
        pairs.setdefault(frozenset(keys), record['conn_type'])
    return pairs
