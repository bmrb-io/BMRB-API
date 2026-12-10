""" Side-chain dihedrals and rotamers: chi1-chi5 of every residue that has them, in every model, and
a rotamer label of chi bins. TODO.md: D.

The angles are of the deposited heavy atoms: Reduce, when it runs, moves the atoms of the Asn, Gln
and His it flips (its decision is in residues.reduce_flipped and here, for model 1), so the
deposited structure is rebuilt from the file's block for this (a few ms per entry).

Atom definitions: IUPAC-IUB Commission on Biochemical Nomenclature (1970), "Abbreviations and
symbols for the description of the conformation of polypeptide chains. Tentative rules (1969)",
Biochemistry 9:3471-3479 (https://iupac.qmul.ac.uk/misc/ppep1.html, ppep4.html, read 2026-12-09):
chi_n is the torsion about the n-th side-chain bond counted from CA, measured to the branch of
highest priority by the sequence rule (Rules 2.2.1, 2.3.1, 4.5.2); identical tetrahedral branches
are numbered clockwise (Rule 2.2.2: Val CG1/CG2, Leu CD1/CD2, taken as the file names them); of
identical planar branches, branch 1 is the one with the smaller absolute torsion (Rule 2.3.2), so
Phe/Tyr chi2, Asp chi2, Glu chi3 and Arg chi5 are in (-90°, 90°]. The atoms agree with
Biopython's Bio/PDB/ic_data.py.

Rotamer labels use the letters of Lovell et al. (2000) Proteins 40:389 for chi angles between two
sp3 atoms: p (plus, near +60°), t (trans, near 180°), m (minus, near -60°), as Hintze et al. (2016)
Proteins 84:1177 describe them (PMC4983197). The bin boundaries are ours: halfway between those
peaks (which Shapovalov & Dunbrack (2011) Structure 19:844 also give, at about 60°, 180° and
300°). Chi angles that end on a planar group (the terminal chi of Asn, Asp, Gln, Glu, His, Phe, Tyr,
Trp; Arg chi4 and chi5) are broad, not rotameric, and are left as numbers. This is not MolProbity's
rotamer evaluation: there are no outliers and no names for the planar chi angles (those come from
its contour data).
"""

import gemmi

from reboxitory.columns import B, F, I, RESIDUE_KEY, S
from reboxitory.stages import EntryStage

ENABLED = True

_CHI1 = ('N', 'CA', 'CB', 'CG')
CHI_ATOMS = {
    'SER': [('N', 'CA', 'CB', 'OG')],
    'THR': [('N', 'CA', 'CB', 'OG1')],
    'CYS': [('N', 'CA', 'CB', 'SG')],
    'VAL': [('N', 'CA', 'CB', 'CG1')],
    'ILE': [('N', 'CA', 'CB', 'CG1'), ('CA', 'CB', 'CG1', 'CD1')],
    'LEU': [_CHI1, ('CA', 'CB', 'CG', 'CD1')],
    'MET': [_CHI1, ('CA', 'CB', 'CG', 'SD'), ('CB', 'CG', 'SD', 'CE')],
    'MSE': [_CHI1, ('CA', 'CB', 'CG', 'SE'), ('CB', 'CG', 'SE', 'CE')],
    'LYS': [_CHI1, ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'CE'), ('CG', 'CD', 'CE', 'NZ')],
    'ARG': [_CHI1, ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'NE'), ('CG', 'CD', 'NE', 'CZ'),
            ('CD', 'NE', 'CZ', 'NH1')],
    'ASP': [_CHI1, ('CA', 'CB', 'CG', 'OD1')],
    'ASN': [_CHI1, ('CA', 'CB', 'CG', 'OD1')],
    'GLU': [_CHI1, ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'OE1')],
    'GLN': [_CHI1, ('CA', 'CB', 'CG', 'CD'), ('CB', 'CG', 'CD', 'OE1')],
    'HIS': [_CHI1, ('CA', 'CB', 'CG', 'ND1')],
    'PHE': [_CHI1, ('CA', 'CB', 'CG', 'CD1')],
    'TYR': [_CHI1, ('CA', 'CB', 'CG', 'CD1')],
    'TRP': [_CHI1, ('CA', 'CB', 'CG', 'CD1')],
    'PRO': [_CHI1, ('CA', 'CB', 'CG', 'CD')],
}
# Chi angles about a bond to two identical planar branches (IUPAC Rule 2.3.2): in (-90°, 90°]
FOLDED = {('PHE', 2), ('TYR', 2), ('ASP', 2), ('GLU', 3), ('ARG', 5)}
# How many chi angles, from chi1, are between two sp3 atoms and get a p/t/m letter. Pro's ring
#  puckers are not named this way, so it has none.
LETTERED = {'SER': 1, 'THR': 1, 'CYS': 1, 'VAL': 1, 'ILE': 2, 'LEU': 2, 'MET': 3, 'MSE': 3, 'LYS': 4, 'ARG': 3,
            'ASP': 1, 'ASN': 1, 'GLU': 2, 'GLN': 2, 'HIS': 1, 'PHE': 1, 'TYR': 1, 'TRP': 1}
FLIPPABLE = ('ASN', 'GLN', 'HIS')

TABLES = {
    'sidechains': {
        'description': 'One row per protein residue with a side-chain dihedral (Ser, Thr, Cys, Val, Ile, Leu, Met, '
                       'MSE, Lys, Arg, Asp, Asn, Glu, Gln, His, Phe, Tyr, Trp, Pro) with at least one of them '
                       'modeled, in every model (NMR ensembles: one row per model, so the spread of rotamers across '
                       'the models is a GROUP BY). The angles are of the deposited coordinates (before any Reduce '
                       'flip of Asn/Gln/His; see reduce_flipped), in degrees, -180 to 180, with the IUPAC-IUB (1970) '
                       'atoms: chi1 N-CA-CB-CG (OG Ser, OG1 Thr, SG Cys, CG1 Val and Ile); chi2 CA-CB-CG-CD1 (Leu, '
                       'Phe, Tyr, Trp), CA-CB-CG1-CD1 (Ile), CA-CB-CG-OD1 (Asp, Asn), CA-CB-CG-ND1 (His), '
                       'CA-CB-CG-SD (Met; SE for MSE), CA-CB-CG-CD (Lys, Arg, Glu, Gln, Pro); chi3 CB-CG-SD-CE (Met), '
                       'CB-CG-CD-CE (Lys), CB-CG-CD-NE (Arg), CB-CG-CD-OE1 (Glu, Gln); chi4 CG-CD-CE-NZ (Lys), '
                       'CG-CD-NE-CZ (Arg); chi5 CD-NE-CZ-NH1 (Arg). Where the last atoms are two identical planar '
                       'branches (Phe/Tyr CD1/CD2, Asp OD1/OD2, Glu OE1/OE2, Arg NH1/NH2), IUPAC takes the one '
                       'giving the smaller absolute angle, so those chi are in (-90, 90] whichever atom the file '
                       'calls CD1 (OD1, ...). Val CG1/CG2 and Leu CD1/CD2 are as the file names them.',
        'order': 'pdb_id, model, label_asym_id, label_seq_id',
        'columns': [RESIDUE_KEY[0], ('model', I, 'Model number, from 1, in file order (as ring_protons.model).')]
        + RESIDUE_KEY[1:] + [
            ('chi1', F, 'Degrees; null if the residue has no chi1 or an atom of it is missing.'),
            ('chi2', F, 'Degrees; null if not defined or atoms missing.'),
            ('chi3', F, 'Degrees; null if not defined or atoms missing.'),
            ('chi4', F, 'Degrees; null if not defined or atoms missing.'),
            ('chi5', F, 'Degrees (Arg); null if not defined or atoms missing.'),
            ('rotamer', S, 'Chi bins, one letter for each chi angle between two sp3 atoms, from chi1: p for [0, 120), '
                           't for [120, 180] and [-180, -120), m for [-120, 0). These are the letters of the '
                           'penultimate rotamer library (Lovell et al. 2000, Proteins 40:389: p near +60°, t near 180°, '
                           'm near -60°); the boundaries, halfway between, are this table\'s. Lettered: chi1 (all but '
                           'Pro), chi2 of Ile, Leu, Met, Lys, Arg, Glu, Gln, chi3 of Met, Lys, Arg, chi4 of Lys; so Leu '
                           'is like "mt", Lys "mttt", Phe "m". Terminal chi angles to planar groups (Asn/Asp/His/Phe/'
                           'Tyr/Trp chi2, Glu/Gln chi3, Arg chi4 and chi5) are not rotameric and not lettered: bin the '
                           'chi columns for those. Null for Pro and if a lettered chi is missing. Not MolProbity\'s '
                           'rotamer names: there are no outliers here.'),
            ('reduce_flipped', B, 'Model 1 of Asn, Gln and His, with Reduce: whether Reduce flipped the side chain '
                                  '(as residues.reduce_flipped); its flip turns the terminal chi (Asn/His chi2, Gln '
                                  'chi3) by 180°. Null otherwise.'),
        ],
    },
}

PARAMETERS = {}


def letter(chi: float) -> str:
    """ The p/t/m bin of an angle in degrees. """

    chi = (chi + 180.0) % 360.0 - 180.0
    if 0.0 <= chi < 120.0:
        return 'p'
    if -120.0 <= chi < 0.0:
        return 'm'
    return 't'


def fold(chi: float) -> float:
    """ An angle to two identical planar branches, as the one in (-90, 90] (IUPAC Rule 2.3.2). """

    if chi > 90.0:
        return chi - 180.0
    if chi <= -90.0:
        return chi + 180.0
    return chi


def residue_chis(name: str, atoms: dict) -> list:
    """ [chi1, ...] in degrees (None where an atom is missing) for a residue's atoms {name: gemmi.Position}. """

    chis = []
    for n, names in enumerate(CHI_ATOMS.get(name, []), start=1):
        if all(a in atoms for a in names):
            chi = gemmi.calculate_dihedral(*(atoms[a] for a in names)) * 180.0 / 3.141592653589793
            chis.append(fold(chi) if (name, n) in FOLDED else chi)
        else:
            chis.append(None)
    return chis


def rotamer(name: str, chis: list):
    n = LETTERED.get(name, 0)
    if n == 0 or any(chi is None for chi in chis[:n]):
        return None
    return ''.join(letter(chi) for chi in chis[:n])


def deposited_structure(data) -> gemmi.Structure:
    """ The polymer structure as the file has it (all models, first alternate conformation, no
    hydrogens): data.structure without Reduce; rebuilt as structure.read_entry_file does with it. """

    if data.built:
        return data.structure
    structure = gemmi.make_structure_from_block(data.file.block)
    structure.setup_entities()
    structure.remove_alternative_conformations()
    structure.remove_hydrogens()
    structure.remove_ligands_and_waters()
    structure.remove_empty_chains()
    return structure


def run(data) -> dict:
    """ data: structure.EntryData. """

    protein = {chain.subchain for chain in data.protein_chains}
    rows = []
    for model_number, model in enumerate(deposited_structure(data), start=1):
        for chain in model:
            for residue in chain:
                if residue.subchain not in protein or residue.name not in CHI_ATOMS:
                    continue
                atoms = {}
                for atom in residue:
                    atoms.setdefault(atom.name, atom.pos)
                chis = residue_chis(residue.name, atoms)
                if all(chi is None for chi in chis):
                    continue
                chis += [None] * (5 - len(chis))
                flip = None
                if model_number == 1 and residue.name in FLIPPABLE:
                    decision = data.flips.get((chain.name, residue.seqid.num, residue.seqid.icode.strip()))
                    flip = decision.flipped if decision is not None else None
                rows.append(dict(
                    pdb_id=data.pdb_id, model=model_number, label_asym_id=residue.subchain,
                    label_seq_id=residue.label_seq, auth_asym_id=chain.name, auth_seq_id=residue.seqid.num,
                    ins_code=residue.seqid.icode.strip(), comp_id=residue.name,
                    chi1=chis[0], chi2=chis[1], chi3=chis[2], chi4=chis[3], chi5=chis[4],
                    rotamer=rotamer(residue.name, chis), reduce_flipped=flip))
    return {'sidechains': rows}


STAGE = EntryStage(name='sidechains', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS)
