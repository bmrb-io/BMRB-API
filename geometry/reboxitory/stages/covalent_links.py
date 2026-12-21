""" Covalent and coordination links as the file records them (_struct_conn): disulfides, metal
coordination, glycosylation, isopeptide and other crosslinks, covalent ligands, and the links of
non-standard polymer residues. TODO.md: B.

The file's records only; geometry-based detection of the same (a disulfide or crosslink the file
doesn't record, such as the lactam of 6OBW) is in interactions.py, whose rows say whether the file
records them (interactions.recorded). _struct_conn is not per model: distances are model 1's.
"""

import numpy as np

from reboxitory.columns import F, I, S, prefixed
from reboxitory.stages import EntryStage
from reboxitory.stages._hetero import METAL_KIND, hetero_residues, struct_conn, subchain_kinds

ENABLED = True

_PARTNER = [
    ('label_asym_id', S, 'label_asym_id (polymer or not).'),
    ('label_seq_id', I, 'label_seq_id; null for non-polymer residues (ligands, ions, water, glycans).'),
    ('auth_asym_id', S, 'Author chain ID.'),
    ('auth_seq_id', I, 'Author residue number (identifies a non-polymer residue within its label_asym_id).'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue or ligand code.'),
    ('atom', S, 'Atom name.'),
    ('alt_id', S, 'Alternate location the record names, or null. Only the first alternate conformation is '
                  'kept, so an atom of another one is not found (distance null).'),
    ('element', S, 'Element of the atom (such as "S", "Zn"), when it is found in model 1.'),
    ('kind', S, '"protein", "polymer" (another polymer: nucleic acid), "branched" (an oligosaccharide), '
                '"ligand", "metal" (an ion: a non-polymer residue of one metal atom; the iron of a heme is in '
                'a "ligand") or "water".'),
    ('symmetry', S, 'The crystal symmetry operator of this partner, as the file gives it (1_555: none).'),
]

TABLES = {
    'covalent_links': {
        'description': 'One row per _struct_conn record of an entry: the covalent bonds, disulfides, metal '
                       'coordination (and, in some files, hydrogen bonds and mismatched base pairs) that the '
                       'depositors or the PDB recorded, every record kept, protein or not. Both partners are '
                       'resolved to residues: polymer ones by label_asym_id and label_seq_id (join to residues), '
                       'non-polymer ones by label_asym_id and auth_seq_id. The records are not per model: '
                       'distance is measured in model 1 as processed, and file_distance is the file\'s. They '
                       'differ where Reduce flipped a linked Asn, Gln or His (residues.reduce_flipped). Links the '
                       'file does not record are found by geometry in interactions (kind covalent, disulfide, '
                       'metal; interactions.recorded says whether the file records the pair).',
        'order': 'pdb_id, link_id',
        'columns': [('pdb_id', S, 'PDB ID.'),
                    ('link_id', S, '_struct_conn.id, such as "disulf1" or "metalc3".'),
                    ('conn_type', S, '_struct_conn.conn_type_id: covale (covalent), disulf (disulfide), metalc '
                                     '(metal coordination), hydrog, saltbr, mismat, modres, covale_base, '
                                     'covale_sugar, covale_phosphate.'),
                    ('role', S, '_struct_conn.pdbx_role, such as "N-Glycosylation"; often null.'),
                    ('value_order', S, '_struct_conn.pdbx_value_order: bond order ("sing", "doub"); often null.')]
        + prefixed('p1_', _PARTNER, 'First partner') + prefixed('p2_', _PARTNER, 'Second partner')
        + [('distance', F, 'Distance between the two atoms in model 1, Å, as processed (after any Reduce flip). '
                           'Null when an atom is not in model 1, or the partners are in different symmetry copies '
                           '(their symmetry differs; see file_distance).'),
           ('file_distance', F, 'The distance the file gives (_struct_conn.pdbx_dist_value), Å.')],
    },
}


def _polymer_atoms(data) -> dict:
    """ (label_asym_id, label_seq_id) -> (Residue, {atom name: element}) for model 1's polymer chains. """

    elements = {}
    for chain in data.structure[0]:
        for residue in chain:
            names = elements.setdefault((residue.subchain, residue.label_seq), {})
            for atom in residue:
                names.setdefault(atom.name, atom.element.name)
    found = {}
    for chain in data.chains:
        for residue in chain.residues:
            found.setdefault((residue.subchain, residue.label_seq),
                             (residue, elements.get((residue.subchain, residue.label_seq), {})))
    return found


def _resolve(partner: dict, polymer: dict, hetero: dict, kinds: dict) -> tuple:
    """ (coordinates or None, element or None, kind) of a partner. """

    kind = kinds.get(partner['label_asym_id'])
    if partner['label_seq_id'] is not None and (partner['label_asym_id'], partner['label_seq_id']) in polymer:
        residue, elements = polymer[(partner['label_asym_id'], partner['label_seq_id'])]
        position = residue.atoms.get(partner['atom'])
        return position, elements.get(partner['atom']) if position is not None else None, kind
    residue = hetero.get((partner['label_asym_id'], partner['auth_seq_id'], partner['ins_code']))
    if residue is None:
        return None, None, kind
    if residue.kind == METAL_KIND:
        kind = METAL_KIND
    if partner['atom'] in residue.atom_names:
        index = residue.atom_names.index(partner['atom'])
        return residue.coords[index], residue.elements[index], kind
    return None, None, kind


def run(data) -> dict:
    records = struct_conn(data.file.block)
    if not records:
        return {'covalent_links': []}
    kinds = subchain_kinds(data.structure)
    polymer = _polymer_atoms(data)
    hetero = {(r.subchain, r.auth_seq, r.ins_code): r for residues in hetero_residues(data).values() for r in residues}
    rows = []
    for record in records:
        row = {'pdb_id': data.pdb_id, 'link_id': record['id'], 'conn_type': record['conn_type'],
               'role': record['role'], 'value_order': record['value_order'], 'file_distance': record['file_distance']}
        positions = []
        for n in ('p1', 'p2'):
            partner = record[n]
            position, element, kind = _resolve(partner, polymer, hetero, kinds)
            positions.append(position)
            row.update({'%s_%s' % (n, name): partner[name] for name in
                        ('label_asym_id', 'label_seq_id', 'auth_asym_id', 'auth_seq_id', 'ins_code', 'comp_id',
                         'atom', 'alt_id', 'symmetry')})
            row.update({n + '_element': element, n + '_kind': kind or None})
        # Two partners under the same operator are as far apart as in the asymmetric unit
        same_frame = record['p1']['symmetry'] == record['p2']['symmetry']
        row['distance'] = float(np.linalg.norm(positions[0] - positions[1])) \
            if same_frame and positions[0] is not None and positions[1] is not None else None
        rows.append(row)
    return {'covalent_links': rows}


STAGE = EntryStage(name='covalent_links', tables=TABLES, run=run, enabled=ENABLED)
