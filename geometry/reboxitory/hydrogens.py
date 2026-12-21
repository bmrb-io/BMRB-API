""" Hydrogens from Reduce (Word et al. 1999, J Mol Biol 285:1735), added to every model of an entry.

Reduce is run once per entry on every model: the polymer chains, and with them the entry's
ligands, metal ions and waters (the context), so that it sees what each residue coordinates or
hydrogen-bonds to: a His bound to a zinc or to a heme iron is not protonated on that nitrogen, and
flips and rotations account for waters and ligands. Only the polymer chains' hydrogens are kept;
the context is left out of everything else, as before. Reduce runs with
    -NUClear  hydrogens at their nuclear positions (X-H 1.0-1.1 Å), as NMR sees them, not at the
              shorter electron-cloud positions X-ray refinement uses
    -FLIP     Asn/Gln amides and His rings flipped where that makes better hydrogen bonds and fewer
              clashes, His protonation chosen, OH/NH3+ rotated
Reduce reads and writes PDB format, so chain names are shortened to fit it and mapped back. Every
hydrogen it adds goes into the structure, and the heavy atoms it moves (the flipped side chains)
take their new positions. Its decision about each Asn/Gln/His comes back as a Flip: whether the
side chain was flipped, and Reduce's category for the decision: K (keep), F (flip), X (uncertain:
the two orientations score within 0.5 of each other) or C (both clash).

Reduce does not know about bonds between residues other than the peptide bonds of a chain (it
decides an N terminus by residue number, with or without LINK records), so a nitrogen bonded to a
carbon of another residue gets the hydrogens it would have unbonded: the N-terminal NH3+ of a
head-to-tail cyclic or a lasso peptide, the NH3+ of a Lys in an isopeptide (ubiquitin chains, lactam
staples, pilin crosslinks), the NH2 of an N-glycosylated Asn. They point at the bonded carbon (0.6-0.9
Å from it). fix_linked_nitrogens corrects them after Reduce: such an N keeps 3 minus its number of
bonded heavy atoms (one for all of those), on the bisector of its two bonds, in their plane.

Without Reduce (--no-reduce), the N-H and aromatic C-H hydrogens are placed geometrically instead
(structure.py), and nothing is flipped.
"""

import logging
import re
import subprocess
from dataclasses import dataclass
from typing import Optional

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from reboxitory.chemistry import COVALENT_TOLERANCE, NH_BOND_LENGTH, PEPTIDE_BOND_MAX

logger = logging.getLogger(__name__)

REDUCE_FLAGS = ('-NUClear', '-FLIP', '-Quiet')


class ReduceError(Exception):
    pass


class ReduceLimitError(ReduceError):
    """ The entry is beyond what Reduce can take: it doesn't fit PDB format, or Reduce doesn't finish
    in time. The ingest then places the hydrogens without Reduce (ingest._process). """


@dataclass
class Flip:
    flipped: bool
    category: Optional[str]  # K, F, X or C
    orientation: str  # as Reduce describes it, such as "FLIP  amide" or "     no HD1"


def reduce_version(reduce: str) -> Optional[str]:
    """ Reduce prints its version to standard error, and exits with status 2. """

    try:
        result = subprocess.run([reduce, '-Version'], capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    text = (result.stderr or result.stdout).strip()
    return text.splitlines()[0].strip() if text else None


def _add_context(copy: gemmi.Structure, context: gemmi.Structure) -> None:
    """ Adds the context's residues (ligands, ions, water) to the copy, model by model, in the chains
    of the same name. """

    if len(context) != len(copy):
        logger.warning('%s: the ligands have %d models and the polymer %d; Reduce runs without the ligands',
                       copy.name, len(context), len(copy))
        return
    for model, context_model in zip(copy, context):
        for context_chain in context_model:
            chain = model.find_chain(context_chain.name)
            if chain is None:
                model.add_chain(context_chain)
            else:
                for residue in context_chain:
                    chain.add_residue(residue)


def _pdb_input(structure: gemmi.Structure, context: Optional[gemmi.Structure] = None) -> tuple[str, dict]:
    """ PDB text of every model (with the context's residues, if given), with chain names that fit
    PDB format, and {PDB chain name: original}. """

    copy = structure.clone()
    if context is not None:
        _add_context(copy, context)
    copy.remove_hydrogens()
    originals = [chain.name for chain in copy[0]]
    try:
        # PDB format has two characters for the chain (Reduce reads columns 21-22): gemmi finds 3,906 names
        #  (62 + 62 * 62), slowly (~25 s for that many chains).
        #  Atom serials and residue numbers beyond its fields are written, and read by Reduce, as hybrid-36.
        copy.shorten_chain_names()
    except RuntimeError as error:  # "run out of 1- and 2-letter chain names"
        raise ReduceLimitError('%d chains do not fit PDB format for Reduce (%s)' % (len(originals), error))
    names = dict(zip([chain.name for chain in copy[0]], originals))
    options = gemmi.PdbWriteOptions(minimal=True)
    options.ter_records = True
    return copy.make_pdb_string(options), names


def run_reduce(structure: gemmi.Structure, reduce: str, het_dict: Optional[str], timeout: float,
               context: Optional[gemmi.Structure] = None) -> tuple[str, dict]:
    """ Reduce's output for the structure, and the chain name map. Reduce's exit status reports
    how its optimization went, not whether it worked (MolProbity ignores it too), so the output
    is checked instead. """

    text, names = _pdb_input(structure, context)
    command = [reduce, *REDUCE_FLAGS]
    if het_dict:
        command += ['-DB', het_dict]
    command.append('-')
    try:
        result = subprocess.run(command, input=text, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise ReduceLimitError('Reduce took longer than %g seconds' % timeout)
    except OSError as error:
        raise ReduceError('Reduce (%s) could not be run: %s' % (reduce, error))
    if result.returncode < 0 or not any(line.startswith(('ATOM', 'HETATM')) for line in result.stdout.splitlines()):
        raise ReduceError('Reduce failed (exit status %d): %s'
                          % (result.returncode, (result.stderr.strip().splitlines() or [''])[-1][:300]))
    return result.stdout, names


# USER  MOD Single : B   4 HIS     :FLIP no HD1:sc=   0.634  F(o=-2.1!,f=0.63)
# USER  MOD Set 1.1: A  23 ASN     :FLIP  amide:sc=  -1.12  K(o=-1.1,f=-3.4!)
# USER  MOD Set12.3: A 140 GLN     :      amide:sc=   0.211  K(o=0.21,f=-0.4)
# The set is "Set%2d.%d", so from the tenth set on there is no space after "Set". The residue is
#  "%-2.2s%4s%c%-3.3s%-4.4s%c": chain, number, insertion code, name, atom, alt.
_FLIP_LINE = re.compile(r'^USER  MOD (?:Single |Set[ 0-9]*\.[0-9]+):(.{2})(.{4})(.)(.{3})(.{4}).:([^:]*):sc=[^(]*?([KCXF])\(')


def parse_flips(text: str, names: dict) -> dict:
    """ {(original chain name, residue number, insertion code): Flip} for the Asn, Gln and His that
    Reduce considered. Where it reports a residue more than once (several models), the first
    report, which is model 1's, is kept. """

    flips = {}
    for line in text.splitlines():
        if not line.startswith('USER  MOD'):
            continue
        match = _FLIP_LINE.match(line)
        if match is None:
            continue
        chain, number, icode, resname, _, orientation, category = match.groups()
        if resname.strip() not in ('ASN', 'GLN', 'HIS'):
            continue
        try:
            number = int(number)
        except ValueError:  # hybrid-36 numbers above 9999: not expected in proteins
            continue
        key = (names.get(chain.strip(), chain.strip()), number, icode.strip())
        flips.setdefault(key, Flip(flipped=orientation.strip().startswith('FLIP'), category=category,
                                   orientation=orientation))
    return flips


def _is_hydrogen(atom: gemmi.Atom) -> bool:
    return atom.is_hydrogen() or (atom.element == gemmi.Element('X') and atom.name.startswith('H'))


def merge_reduce_output(structure: gemmi.Structure, text: str, names: dict) -> dict:
    """ Adds Reduce's hydrogens to the structure, model by model, and moves the heavy atoms Reduce
    moved. Returns the flips (parse_flips). """

    reduced = gemmi.read_pdb_string(text)
    if len(reduced) != len(structure):
        raise ReduceError('Reduce returned %d models for %d' % (len(reduced), len(structure)))
    added = 0
    for model, reduced_model in zip(structure, reduced):
        residues = {(chain.name, residue.seqid.num, residue.seqid.icode.strip()): residue
                    for chain in model for residue in chain}
        for reduced_chain in reduced_model:
            chain_name = names.get(reduced_chain.name, reduced_chain.name)
            for reduced_residue in reduced_chain:
                key = (chain_name, reduced_residue.seqid.num, reduced_residue.seqid.icode.strip())
                residue = residues.get(key)
                if residue is None or residue.name != reduced_residue.name:
                    continue
                present = {atom.name: atom for atom in residue}
                for atom in reduced_residue:
                    if _is_hydrogen(atom):
                        if atom.name in present:
                            continue
                        hydrogen = gemmi.Atom()
                        hydrogen.name, hydrogen.element, hydrogen.pos = atom.name, gemmi.Element('H'), atom.pos
                        hydrogen.occ, hydrogen.b_iso = 1.0, 0.0
                        residue.add_atom(hydrogen)
                        added += 1
                    elif atom.name in present:
                        present[atom.name].pos = atom.pos
    if not added:
        raise ReduceError('Reduce added no hydrogens')
    return parse_flips(text, names)


def add_reduce_hydrogens(structure: gemmi.Structure, reduce: str, het_dict: Optional[str],
                         timeout: float, context: Optional[gemmi.Structure] = None) -> dict:
    """ Runs Reduce and adds its hydrogens to every model of the structure (modified in place).
    context: the entry's ligands, ions and water (EntryFile.hetero), which Reduce sees but whose
    hydrogens are not kept. Returns {(chain, residue number, insertion code): Flip}. """

    text, names = run_reduce(structure, reduce, het_dict, timeout, context)
    return merge_reduce_output(structure, text, names)


# ------------------------------------------------------------------------------------------------------------
# Nitrogens bonded to another residue
# ------------------------------------------------------------------------------------------------------------

_BACKBONE = ('N', 'CA', 'C', 'O')
# Elements that make covalent bonds counted as an N's heavy neighbours (metals coordinate; they don't count)
_BONDING = ('C', 'N', 'O', 'S', 'P', 'Se')
# The name of the one hydrogen kept on a bonded N, where the name is not the nearest of Reduce's: the
#  backbone N's is the amide H, and a Lys NZ's three are equivalent (HZ1, as the CCD's first)
_KEPT_NAME = {'N': 'H', ('LYS', 'NZ'): 'HZ1'}
# A hydrogen within this of an N is bonded to it, Å
_NH_MAX = 1.3


@dataclass
class LinkedNitrogen:
    """ An N of an amino acid of a polymer chain covalently bonded to a carbon of another residue
    (polymer, ligand or glycan), other than by the peptide bonds of its chain. Keys are (chain name,
    residue number, insertion code, atom name); partner is the carbon's. """
    key: tuple
    partner: tuple
    partner_in_model: bool  # the partner is a residue of the model (a polymer one), not of the context
    position: np.ndarray
    neighbours: np.ndarray  # every heavy atom bonded to the N: its own residue's, the previous residue's C, the partner


def _heavy_atoms(model: gemmi.Model, context: Optional[gemmi.Model]):
    """ Arrays of the heavy atoms of the model and the context: position, covalent radius, element,
    name, residue index, whether it is an amino acid of a polymer chain; and, for each residue index,
    its key, the indices of the residues peptide-bonded to it, and whether it is the model's. """

    xyz, radius, element, name, owner, amino = [], [], [], [], [], []
    keys, adjacent, in_model = [], [], []
    for source in (model, context):
        if source is None:
            continue
        for chain in source:
            previous = None
            for residue in chain:
                index = len(keys)
                keys.append((chain.name, residue.seqid.num, residue.seqid.icode.strip()))
                adjacent.append(set())
                in_model.append(source is model)
                polymer = residue.entity_type == gemmi.EntityType.Polymer and source is model
                info = gemmi.find_tabulated_residue(residue.name)
                is_amino = polymer and info is not None and info.is_amino_acid()
                c_prev = previous.find_atom('C', '*') if previous is not None else None
                n_here = residue.find_atom('N', '*') if polymer else None
                if c_prev is not None and n_here is not None and c_prev.pos.dist(n_here.pos) <= PEPTIDE_BOND_MAX and \
                        previous.subchain == residue.subchain:
                    adjacent[index].add(index - 1)
                    adjacent[index - 1].add(index)
                previous = residue if polymer else None
                for atom in residue:
                    if atom.is_hydrogen() or atom.element.name not in _BONDING:
                        continue
                    xyz.append(atom.pos.tolist())
                    radius.append(atom.element.covalent_r)
                    element.append(atom.element.name)
                    name.append(atom.name)
                    owner.append(index)
                    amino.append(is_amino)
    return (np.array(xyz, dtype=float).reshape(-1, 3), np.array(radius, dtype=float), element, name,
            np.array(owner, dtype=int), np.array(amino, dtype=bool), keys, adjacent, in_model)


def linked_nitrogens(model: gemmi.Model, context: Optional[gemmi.Model] = None) -> list[LinkedNitrogen]:
    """ The N atoms of amino acids in the model's polymer chains that are covalently bonded to a
    carbon of another residue, of the model or of the context (the entry's ligands, glycans, ions and
    water; EntryFile.hetero): the N terminus of a head-to-tail cyclic or a lasso peptide, a Lys NZ in
    an isopeptide, an N-glycosylated Asn ND2. Bonded is as interactions.py has it: at most the two
    covalent radii plus COVALENT_TOLERANCE apart. A chain's own peptide bonds are left out, and so is
    any pair of a backbone atom with an atom of the residue peptide-bonded to it (poor geometry, as
    interactions._linked_backbone). So is an N that already has a peptide bond: a third bond on a chain's
    amide N is a clash in a poor model, not chemistry. """

    xyz, radius, element, name, owner, amino, keys, adjacent, in_model = _heavy_atoms(model, context)
    if not len(xyz):
        return []
    nitrogens = np.flatnonzero(amino & (np.array(element) == 'N'))
    if not len(nitrogens):
        return []
    tree = cKDTree(xyz)
    reach = radius.max() * 2 + COVALENT_TOLERANCE
    found = []
    for n, hits in zip(nitrogens, tree.query_ball_point(xyz[nitrogens], reach)):
        bonded = [j for j in hits if j != n and
                  np.linalg.norm(xyz[j] - xyz[n]) <= radius[n] + radius[j] + COVALENT_TOLERANCE]
        partners = [j for j in bonded if owner[j] != owner[n] and element[j] == 'C' and
                    not (owner[j] in adjacent[owner[n]] and (name[n] in _BACKBONE or name[j] in _BACKBONE))]
        if not partners:
            continue
        # The ordinary neighbours of a backbone N: its residue's atoms and the previous residue's C
        peptide = [j for j in bonded if owner[j] in adjacent[owner[n]] and name[j] == 'C' and name[n] == 'N']
        if peptide:
            continue  # a third bond on a chain's amide N is a clash of a poor model, not chemistry
        neighbours = [j for j in bonded if owner[j] == owner[n] or j in partners]
        partner = min(partners, key=lambda j: np.linalg.norm(xyz[j] - xyz[n]))
        found.append(LinkedNitrogen(key=keys[owner[n]] + (name[n],), partner=keys[owner[partner]] + (name[partner],),
                                    partner_in_model=in_model[owner[partner]], position=xyz[n],
                                    neighbours=xyz[neighbours]))
    return found


def fix_linked_nitrogens(structure: gemmi.Structure, context: Optional[gemmi.Structure] = None) -> int:
    """ Corrects the hydrogens on the nitrogens of linked_nitrogens, in every model (in place): such an
    N keeps 3 - (number of bonded heavy atoms) hydrogens, so one on an N with two (an amide N) and none
    on one with three; the one is placed on the bisector of the N's two bonds, in their plane,
    NH_BOND_LENGTH from the N. It takes the name of the backbone amide H (backbone N), HZ1 (Lys NZ), or
    else of the nearest of the hydrogens it replaces (Asn HD21 or HD22, as Reduce had it). Returns the
    number of nitrogens changed. """

    if context is not None and len(context) != len(structure):
        context = None
    changed = 0
    for index, model in enumerate(structure):
        links = linked_nitrogens(model, context[index] if context is not None else None)
        if not links:
            continue
        residues = {(chain.name, residue.seqid.num, residue.seqid.icode.strip()): residue
                    for chain in model for residue in chain}
        for link in links:
            residue = residues[link.key[:3]]
            n_name = link.key[3]
            keep = 3 - len(link.neighbours)
            on_n = [i for i, atom in enumerate(residue)
                    if _is_hydrogen(atom) and np.linalg.norm(np.array(atom.pos.tolist()) - link.position) <= _NH_MAX]
            if keep > 1 or (keep < 1 and not on_n):
                continue  # not an N this is meant for, or already right
            position = None
            if keep == 1:
                bisector = sum((link.position - x) / np.linalg.norm(link.position - x) for x in link.neighbours)
                if np.linalg.norm(bisector) < 1e-6:
                    continue
                position = link.position + NH_BOND_LENGTH * bisector / np.linalg.norm(bisector)
                name = _KEPT_NAME.get(n_name if n_name == 'N' else (residue.name, n_name))
                if name is None:
                    if not on_n:
                        continue  # no name to give it
                    name = min((residue[i] for i in on_n),
                               key=lambda atom: np.linalg.norm(np.array(atom.pos.tolist()) - position)).name
            for i in reversed(on_n):
                del residue[i]
            if position is not None:
                hydrogen = gemmi.Atom()
                hydrogen.name, hydrogen.element = name, gemmi.Element('H')
                hydrogen.pos = gemmi.Position(*position)
                hydrogen.occ, hydrogen.b_iso = 1.0, 0.0
                residue.add_atom(hydrogen)
            changed += 1
    return changed


# ------------------------------------------------------------------------------------------------------------
# Haigh-Mallion ring-current geometry
# ------------------------------------------------------------------------------------------------------------

def haigh_mallion_g(points: np.ndarray, ring: np.ndarray) -> np.ndarray:
    """ The Haigh-Mallion geometric factor of each point for one ring, in Å^-1:

        G = sum over ring bonds ij of S_ij * (1/r_i^3 + 1/r_j^3)

    ring: (n, 3) atoms in cyclic order; points: (k, 3). r_i is the distance from the point to ring
    atom i, and S_ij the signed area of the triangle formed by the foot of the perpendicular from
    the point to the ring plane and atoms i and j, measured about the ring normal that the ring
    atoms run counterclockwise around, so that every S_ij is positive when the foot is inside the
    ring. G is therefore positive over either face of the ring (where ring currents shield, moving
    shifts upfield) and negative beside the ring in its plane (where they deshield). The shift is
    proportional: delta = constant * intensity(ring type) * G, with the constant and the sign
    convention of the calibration used (such as Case 1995, J Biomol NMR 6:341). """

    centroid = ring.mean(axis=0)
    _, _, vt = np.linalg.svd(ring - centroid)
    normal = vt[2]
    # Orient the normal so that the ring atoms run counterclockwise around it
    if np.dot(np.cross(ring[0] - centroid, ring[1] - centroid), normal) < 0:
        normal = -normal
    feet = points - ((points - centroid) @ normal)[:, None] * normal
    total = np.zeros(len(points))
    r3 = np.linalg.norm(points[:, None, :] - ring[None, :, :], axis=-1) ** 3
    for i in range(len(ring)):
        j = (i + 1) % len(ring)
        area = 0.5 * (np.cross(ring[i] - feet, ring[j] - feet) @ normal)
        total += area * (1.0 / r3[:, i] + 1.0 / r3[:, j])
    return total
