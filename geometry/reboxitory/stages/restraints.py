""" NMR restraints deposited with NMR entries, mapped onto the structure's atoms and measured in
every model of the deposited coordinates: distance restraints (NOEs, hydrogen bonds, other
distances) with their distances, torsion-angle restraints with their dihedral angles and how far
outside the allowed range each model is, and residual dipolar couplings (RDCs) with the direction
and length of the coupled atoms' vector. TODO.md: H.

Where they come from (two directories of the wwPDB archive, divided like mmCIF, and one of our own;
see TODO.md H for what is in each and how many entries have them):

  nmr_data/<mid>/<id>_nmr-data.str.gz         wwPDB's current NMR data files (NMR-STAR 3), for every
                                               new deposition and a remediated part of the older ones.
                                               Preferred where an entry has one.
  nmr_restraints_v2/<mid>/<id>_mr.str.gz       the older remediated restraint files (NMR Restraints
                                               Grid pipeline; Doreleijers et al. (2009) J Biomol NMR
                                               45:389), for entries up to about 2020.
  mr_converted/<mid>/<id>_mr-converted.str.gz  for about 1,100 entries with neither, or with
                                               one that has no restraints in it, what "reboxitory
                                               convert-mr" (mr_convert.py) made of the original file
                                               in the depositor's program's format, if it was run:
                                               not curated, and only what the models satisfy.

Settings.nmr_data and Settings.nmr_restraints_v2 (REBOXITORY_NMR_DATA, REBOXITORY_NMR_RESTRAINTS_V2)
point at the archive's; by default they are beside the divided mmCIF directory. Settings.mr_converted
is <data_dir>/mr-converted. Each entry reads one file (sources), and that file joins the entry's work cache key (EntryStage.sources).

Mapping. Both formats name residues by entity assembly and Comp_index_ID; the assembly saveframe's
_Entity_assembly loop gives each entity assembly's Asym_ID, which is the mmCIF label_asym_id, and
Comp_index_ID is the label_seq_id (checked on 36 entries, 2026-12-09: TODO.md H). A residue is
mapped only if the structure has it with the same residue name (case aside). Atom_ID is the atom
name of the structure (IUPAC/PDB), except for pseudo-atoms, which nmr_data files have already
expanded into explicit alternatives and nmr_restraints_v2 files keep: M<x> for a methyl, Q<x> for a
group (QD, QE of Phe/Tyr; QH1, QH2 of Arg; ...). These are expanded here by the hydrogen names of
the residue in the deposited structure, following Markley et al. 1998 (IUPAC recommendations,
Table 1; PSEUDO_ATOMS):
  M<x>   the three hydrogens of the residue's one methyl whose names start with H<x> (the names
         grouped by all but their last character, the group of three): Ala MB -> HB1-3, Thr MG ->
         HG21-23 (not HG1), Ile MG -> HG21-23, Ile MD -> HD11-13, Leu MD1 -> HD11-13, T M7 -> H71-73.
  Q<x>, QQ<x>   every hydrogen named H<x> and then digits: Phe QD -> HD1, HD2; Arg QH1 -> HH11,
         HH12; Val QG -> all six; G Q2 -> H21, H22 (not the sugar's H2', H2''). For a primed
         <x>, H<x> and H<x>' : Q5' -> H5', H5''.
  Table 1's exceptions to that, by residue (PSEUDO_ATOMS): Ile QG is the gamma-1 methylene only
         (HG12, HG13, not the methyl), and QR is all ring hydrogens of Phe and Tyr.
Anything else the residue doesn't have is left unmapped (atom null).

A torsion-angle restraint needs four definite atoms: an atom name that stands for several (a
pseudo-atom) leaves it unmapped. Distance and RDC rows are expanded, one row per atom pair.

Not read: the other kinds of list these files can hold (J couplings, chemical shift anisotropy, ...).

Distances and angles are of the deposited coordinates, hydrogens as deposited, first alternate
conformation, every model: the restraints were refined against those, and they don't depend on Reduce. An entry
deposited without hydrogens (some older ones) gets Reduce's hydrogens on its polymer instead, when
Reduce ran (coordinates = "reduce"); without Reduce its hydrogens stay unmapped.
"""

import gzip
import json
import logging
import math
import re
import zlib
from pathlib import Path
from typing import Optional

import gemmi
import numpy as np
import pyarrow as pa
import pynmrstar

from reboxitory.columns import F, I, S
from reboxitory.stages import EntryStage

logger = logging.getLogger(__name__)

ENABLED = True

LF = pa.list_(pa.float32())

# (directory setting, the directory's name beside divided/mmCIF, file name, source label), in order
#  of preference
SOURCES = (
    ('nmr_data', 'nmr_data', '%s_nmr-data.str.gz', 'nmr_data'),
    ('nmr_restraints_v2', 'nmr_restraints_v2', '%s_mr.str.gz', 'nmr_restraints_v2'),
    # Not the archive's: made from its original files by "reboxitory convert-mr" (mr_convert.py), which
    #  only does the entries without the two above, or where those have no restraints
    ('mr_converted', 'mr_converted', '%s_mr-converted.str.gz', 'mr_converted'),
)


def _atom_columns(n: int) -> list:
    what = 'Atom %d' % n
    return [
        ('p%d_label_asym_id' % n, S, '%s: label_asym_id of its residue, as the restraint file gives it (from the file\'s '
                                     'entity assembly; null if the file gives none, or several).' % what),
        ('p%d_label_seq_id' % n, I, '%s: label_seq_id, as the restraint file gives it (Comp_index_ID); null for a '
                                    'non-polymer residue.' % what),
        ('p%d_auth_asym_id' % n, S, '%s: author chain ID of the residue in the structure (null if not mapped).' % what),
        ('p%d_auth_seq_id' % n, I, '%s: author residue number in the structure (null if not mapped).' % what),
        ('p%d_comp_id' % n, S, '%s: residue name, as the restraint file gives it.' % what),
        ('p%d_atom' % n, S, '%s: atom name in the structure, after expanding a pseudo-atom; null if the residue or '
                            'the atom was not found in the deposited structure (residue name differs, atom not '
                            'modeled such as an N-terminal H, a ligand whose entity has several chains).' % what),
        ('p%d_atom_id' % n, S, '%s: atom name in the restraint file (Atom_ID): IUPAC, may be a pseudo-atom (MG, QD) '
                               'in nmr_restraints_v2 files.' % what),
        ('p%d_auth_atom' % n, S, '%s: the depositor\'s own name in their restraint file (Auth_atom_name, such as '
                                 '"HB*", "HD1#", "HN"), or null.' % what),
    ]


TABLES = {
    'distance_restraints': {
        'description': (
            'One row per atom pair of every distance restraint deposited with an NMR entry (NOEs, hydrogen bonds, '
            'other distances; restraint_lists.constraint_type says which), from the wwPDB archive\'s NMR data file '
            '(nmr_data/<id>_nmr-data.str.gz) or, for entries without one, its older remediated restraint file '
            '(nmr_restraints_v2/<id>_mr.str.gz); source says which. A restraint with several rows (same pdb_id, '
            'list_id, restraint_id) is ambiguous: its rows are alternatives (logic_code "OR"), from an ambiguous '
            'assignment or a pseudo-atom (a methyl, HB*, a ring\'s QD) expanded into its atoms; rows from one '
            'expanded pseudo-atom share member_id. Combining them is the query\'s choice: the usual r^-6 sum per '
            'model is pow(sum(pow(d, -6)), -1/6.0) over the restraint\'s rows, or take the minimum. Bounds and '
            'distances in Å. distances lists the distance in every model of the deposited coordinates (hydrogens '
            'as deposited, not Reduce\'s): distances[1] is model 1 (DuckDB lists start at 1; unnest(distances) '
            'with generate_subscripts(distances, 1) gives one row per model); a value is null where a model lacks '
            'an atom, and the list is null if either atom is not mapped. Atoms are mapped to the structure by '
            'label_asym_id and label_seq_id (join residues, sidechains, ... on those); auth_* and atom are from the '
            'structure, the rest as the file gives it. A restraint is satisfied in a model when its combined '
            'distance is within [lower, upper]; either bound can be null (upper- or lower-bound-only lists). '
            'Hydrogen bond restraints are often in lists labelled "NOE" or "general distance", so find them by their '
            'atoms rather than by constraint_type: every row of the restraint pairs a donor or acceptor (N, O, S) '
            'with another or with a hydrogen, and upper is at most about 3.6. Ask it of all the rows (GROUP BY '
            'restraint, HAVING bool_and(...)) and limit their number (count(*) <= 10): ambiguous docking restraints '
            '(HADDOCK) pair every atom of a residue with every atom of an interface, under an upper bound of 2 Å '
            'that says nothing about any one pair. '
            'Entries without either file have no rows.'),
        'order': 'pdb_id, list_id, restraint_id, member_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, 'The file the restraint comes from: "nmr_data" or "nmr_restraints_v2" (wwPDB\'s '
                          'conversions), or "mr_converted" (ours, of the original file: see mr_conversions).'),
            ('list_id', I, 'The restraint list, within the entry (its ID in the file; restraint_lists describes it).'),
            ('restraint_id', I, 'The restraint, within its list (its ID in the file).'),
            ('member_id', I, 'The atom pair as the file lists it, from 1 within the restraint. One file row expanded '
                             'from a pseudo-atom gives several table rows with the same member_id.'),
            ('combination_id', I, 'The file\'s Combination_ID (rarely given; for restraints that combine '
                                  'alternatives in groups), or null.'),
            ('logic_code', S, 'The file\'s Member_logic_code: "OR" for alternatives, or null.'),
            ('coordinates', S, 'Which coordinates the distances are of: "deposited" (the file\'s atoms, hydrogens '
                               'as deposited), or "reduce" (for an entry deposited without hydrogens: the file\'s '
                               'polymer with Reduce\'s hydrogens, and Asn/Gln/His as Reduce flipped them).'),
            *_atom_columns(1),
            *_atom_columns(2),
            ('target', F, 'Target distance, Å (Target_val, or Distance_val in nmr_restraints_v2 files), or null.'),
            ('lower', F, 'Lower bound, Å, or null.'),
            ('upper', F, 'Upper bound, Å, or null.'),
            ('distances', LF, 'The distance between the two atoms in each model, Å: distances[n] is model n. Null if '
                              'either atom is not mapped.'),
            ('d_min', F, 'Smallest distance over the models, Å.'),
            ('d_mean', F, 'Mean distance over the models, Å.'),
            ('d_max', F, 'Largest distance over the models, Å.'),
        ],
    },
    'torsion_restraints': {
        'description': (
            'One row per torsion-angle (dihedral) restraint of an NMR entry, or per alternative range of one, from '
            'the same files as distance_restraints (source says which). Most are backbone phi/psi from chemical '
            'shifts (TALOS and the like: restraint_lists.constraint_type "backbone chemical shifts") or J '
            'couplings, and side-chain chi angles. A restraint with several rows (same pdb_id, list_id, '
            'restraint_id) allows any of its rows\' ranges (CYANA writes up to three, with combination_id 1, 2, '
            '3): it is satisfied in a model when any row is, so its violation is the minimum over its rows. Angles '
            'in degrees. lower and upper are as the file gives them, and may lie outside -180..180 (such as -315 '
            'to -45, a 270° range): the allowed range runs from lower up to upper, around the circle. lower = upper is '
            'a restraint to one angle (XPLOR\'s harmonic dihedral restraints with a range of 0, as in 1D3Z): its '
            'violation is the deviation from that angle. angles lists '
            'the dihedral of the four atoms (IUPAC sign convention, -180..180) in every model of the deposited '
            'coordinates: angles[1] is model 1; violations lists, per model, how far the angle is outside the '
            'allowed range (0 inside it; the shorter way round to the nearer bound). The lists are null if an atom '
            'is not mapped (an atom name standing for several atoms, a pseudo-atom, leaves the row unmapped); '
            'violations is null without both bounds. Atom columns as in distance_restraints, for atoms 1 to 4 in '
            'the order the dihedral is defined. Not every row is a torsion or a measurement: nmr_data files made from '
            'AMBER input also list its automatic chirality restraints (four atoms around one centre, such as N, C, HA, '
            'CB), sometimes with wrong ranges (4BS2), and they can be more than half of an entry\'s rows. To leave them '
            'out: WHERE NOT (p3_atom_id LIKE \'H%\' OR (p4_atom_id LIKE \'H%\' AND p1_atom_id NOT LIKE \'H%\')). '
            'mr_converted files have none.'),
        'order': 'pdb_id, list_id, restraint_id, member_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, 'The file the restraint comes from: "nmr_data" or "nmr_restraints_v2" (wwPDB\'s '
                          'conversions), or "mr_converted" (ours, of the original file: see mr_conversions).'),
            ('list_id', I, 'The torsion-angle restraint list, within the entry (restraint_lists, kind "torsion").'),
            ('restraint_id', I, 'The restraint, within its list (its ID in the file).'),
            ('member_id', I, 'The row within the restraint, from 1: one per alternative range.'),
            ('combination_id', I, 'The file\'s Combination_ID (the alternative ranges of one restraint), or null.'),
            ('coordinates', S, '"deposited" or "reduce", as in distance_restraints.'),
            ('torsion_name', S, 'The angle\'s name as the file gives it (Torsion_angle_name: PHI, PSI, OMEGA, CHI1, '
                                'CHI2, ..., and for nucleic acids ALPHA ... ZETA, NU0-4, CHI), or null.'),
            *_atom_columns(1),
            *_atom_columns(2),
            *_atom_columns(3),
            *_atom_columns(4),
            ('target', F, 'Target angle, degrees (Angle_target_val), or null.'),
            ('weight', F, 'The restraint\'s weight in the depositor\'s refinement (Weight; nmr_data files), or null.'),
            ('lower', F, 'Lower bound, degrees, as the file gives it, or null.'),
            ('upper', F, 'Upper bound, degrees, as the file gives it, or null.'),
            ('angles', LF, 'The dihedral angle in each model, degrees, -180..180: angles[n] is model n. Null if an '
                           'atom is not mapped.'),
            ('violations', LF, 'How far each model\'s angle is outside the range from lower to upper, degrees (0 '
                               'inside it): violations[n] is model n. Null if an atom is not mapped or a bound is '
                               'missing.'),
            ('max_violation', F, 'Largest of violations, degrees.'),
        ],
    },
    'rdc_restraints': {
        'description': (
            'One row per atom pair of every residual dipolar coupling (RDC) restraint of an NMR entry, from the '
            'same files as distance_restraints (source says which); one list per alignment medium or coupling '
            'type, usually (restraint_lists, kind "rdc", says what the file says about it). value is the coupling '
            'in Hz, as deposited: some depositors scale couplings of different types to one (N-H) scale, which '
            'scale_factor gives when the file says. A restraint with several rows (same pdb_id, list_id, '
            'restraint_id) is a coupling to one of several atoms or their sum (a CH2 pair, a methyl pseudo-atom '
            'expanded); rows from one expanded pseudo-atom share member_id. For each model of the deposited '
            'coordinates the table gives the distance between the two atoms and the unit vector from atom 1 to '
            'atom 2 (ux, uy, uz) in that model\'s own frame, as deposited: fitting an alignment tensor and '
            'back-calculating couplings (Q factors) is left to the user; fit each model on its own, or superpose '
            'the models first for one tensor over the ensemble. The lists are null if an atom is not mapped. Atom '
            'columns as in distance_restraints.'),
        'order': 'pdb_id, list_id, restraint_id, member_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, 'The file the restraint comes from: "nmr_data" or "nmr_restraints_v2" (wwPDB\'s '
                          'conversions), or "mr_converted" (ours, of the original file: see mr_conversions).'),
            ('list_id', I, 'The RDC restraint list, within the entry (restraint_lists, kind "rdc").'),
            ('restraint_id', I, 'The restraint, within its list (its ID in the file).'),
            ('member_id', I, 'The atom pair as the file lists it, from 1 within the restraint. One file row expanded '
                             'from a pseudo-atom gives several table rows with the same member_id.'),
            ('combination_id', I, 'The file\'s Combination_ID, or null.'),
            ('coordinates', S, '"deposited" or "reduce", as in distance_restraints.'),
            *_atom_columns(1),
            *_atom_columns(2),
            ('value', F, 'The coupling, Hz (RDC_val, or Target_value in nmr_data files), or null.'),
            ('error', F, 'Its uncertainty, Hz (RDC_val_err, or Target_value_uncertainty), or null.'),
            ('lower', F, 'Lower bound, Hz, or null.'),
            ('upper', F, 'Upper bound, Hz, or null.'),
            ('scale_factor', F, 'RDC_val_scale_factor, as the file gives it, or null.'),
            ('weight', F, 'The restraint\'s weight in the depositor\'s refinement (Weight; nmr_data files), or '
                          'null: different weights for different coupling types often stand for a scaling.'),
            ('bond_length', F, 'The internuclear distance the depositor assumed, Å (RDC_bond_length, '
                               'nmr_restraints_v2 files), or null.'),
            ('distances', LF, 'The distance between the two atoms in each model, Å: distances[n] is model n.'),
            ('ux', LF, 'x component of the unit vector from atom 1 to atom 2, in each model\'s frame.'),
            ('uy', LF, 'y component, likewise.'),
            ('uz', LF, 'z component, likewise.'),
        ],
    },
    'restraint_lists': {
        'description': (
            'One row per restraint list of an entry\'s restraint file: distance, torsion-angle and RDC lists (kind '
            'says which; their rows are in distance_restraints, torsion_restraints and rdc_restraints, joined on '
            'pdb_id and list_id), and one row with a null kind and list_id for a file that has none of them or '
            'could not be read (error says which). list_id is unique within an entry and kind. Entries without a '
            'restraint file have no rows, so this also lists which entries have restraints.'),
        'order': 'pdb_id, kind, list_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, '"nmr_data" or "nmr_restraints_v2" (wwPDB\'s conversions), or "mr_converted" (ours, of the '
                          'original file, without the restraints the models don\'t satisfy: see mr_conversions).'),
            ('coordinates', S, '"deposited" or "reduce", as in distance_restraints.'),
            ('file', S, 'The restraint file, relative to its directory, such as "l2/1l2y_nmr-data.str.gz".'),
            ('kind', S, '"distance", "torsion" or "rdc": the table the list\'s rows are in.'),
            ('list_id', I, 'The list\'s ID in the file, unique within the entry and kind.'),
            ('framecode', S, 'The list\'s saveframe name, such as "XPLOR-NIH/CNS_distance_restraints_1".'),
            ('constraint_type', S, 'Constraint_type, as the file gives it: for distances "NOE", "hydrogen bond", '
                                   '"general distance", "NOE (lower bound)", ...; for torsion angles "backbone '
                                   'chemical shifts", "J-couplings", ...; often null or "unknown".'),
            ('potential_type', S, 'Potential_type, such as "square-well-parabolic", "upper-bound-parabolic" (nmr_data '
                                  'files only).'),
            ('data_file_name', S, 'The depositor\'s file the list came from (Data_file_name), if given.'),
            ('details', S, 'The list\'s Details as the file gives it: for RDC lists in nmr_data files the coupling '
                           'type, such as "RDC_NH", "RDC_CAC"; "Generated by Wattos" in nmr_restraints_v2 files.'),
            ('tensor_magnitude', F, 'RDC lists: the alignment tensor\'s magnitude the depositor gave '
                                    '(Tensor_magnitude, Hz), or null.'),
            ('tensor_rhombicity', F, 'RDC lists: its rhombicity (Tensor_rhombicity), or null.'),
            ('n_restraints', I, 'Restraints in the list.'),
            ('n_rows', I, 'Rows of the list in its table (pseudo-atoms expanded).'),
            ('n_unmapped', I, 'Of those, rows with an atom not found in the structure.'),
            ('error', S, 'For a row with a null list_id: why the file gave no restraints.'),
        ],
    },
}

# "sources" stays as it was before mr_converted was added: these are part of every entry's work cache key,
#  and adding a source changes nothing for the entries that don't have a file there
PARAMETERS = {'sources': ['nmr_data', 'nmr_restraints_v2'], 'pseudo_atoms': 'expanded by hydrogen names (M, Q, QQ) and Markley 1998 Table 1',
              'kinds': ['distance', 'torsion', 'rdc']}


# ------------------------------------------------------------------------------------------------------------
# Finding the files
# ------------------------------------------------------------------------------------------------------------

def restraint_dirs(archive) -> list[tuple[Path, str, str]]:
    """ [(directory, file name pattern, source label)] in order of preference. """

    found = []
    for setting, name, pattern, label in SOURCES:
        configured = getattr(archive.settings, setting, '') or ''
        if configured:
            directory = Path(configured)
            if not directory.is_absolute():
                directory = archive.root / directory
        else:
            directory = archive.mmcif_dir.parent / name
        found.append((directory, pattern, label))
    return found


def original_dir(archive) -> Path:
    """ The archive's directory of original restraint files, which mr_convert.py converts. """

    configured = archive.settings.nmr_restraints
    return archive.root / configured if configured else archive.mmcif_dir.parent / 'nmr_restraints'


def wwpdb_file(archive, pdb_id: str) -> Optional[Path]:
    """ The entry's restraint file converted by wwPDB: nmr_data's, or else nmr_restraints_v2's. """

    lower = pdb_id.lower()
    for directory, pattern, label in restraint_dirs(archive):
        path = directory / lower[1:3] / (pattern % lower)
        if label != 'mr_converted' and path.is_file():
            return path
    return None


# A tag of the loops that hold restraints (KINDS)
_RESTRAINT_TAG = re.compile(rb'^[ \t]*_(?:Gen_dist|Torsion_angle|RDC)_constraint\.', re.M | re.I)


def has_restraints(path: Path) -> bool:
    """ Whether a restraint file has any restraints that restraint_rows could read, without parsing it.
    About 250 of wwPDB's have none: most are nmr_restraints_v2 files whose conversion failed, with only a
    list of errors in them, and some are empty. """

    tail = b''
    try:
        with gzip.open(path) as handle:
            while chunk := handle.read(1 << 18):
                if _RESTRAINT_TAG.search(tail + chunk):
                    return True
                tail = chunk[-100:]
    except (gzip.BadGzipFile, EOFError, zlib.error):  # Any other error is the disk's, not the file's
        pass
    return False


def file_stamp(path: Path) -> list:
    stat = path.stat()
    return [path.name, stat.st_size, int(stat.st_mtime)]


def _replaces(converted: Path, original: Path) -> bool:
    """ Whether our converted file was made because wwPDB's, as it is now, has no restraints: its record
    says which file that was. """

    try:
        record = json.loads((converted.parent / ('%s.json' % converted.name.split('_')[0])).read_text())
        return record['key'].get('replaces') == file_stamp(original)
    except (OSError, ValueError, KeyError):
        return False


def sources(archive, pdb_id: str) -> list[Path]:
    """ The entry's restraint file: wwPDB's, or ours (mr_converted) if there is none, or none with
    restraints. """

    lower = pdb_id.lower()
    original = wwpdb_file(archive, pdb_id)
    directory, pattern = next(found[:2] for found in restraint_dirs(archive) if found[2] == 'mr_converted')
    converted = directory / lower[1:3] / (pattern % lower)
    if converted.is_file() and (original is None or _replaces(converted, original)):
        return [converted]
    return [original] if original else []


def source_label(path: Path) -> str:
    for _, _, pattern, label in SOURCES:
        if path.name.endswith(pattern.replace('%s', '')):
            return label
    return 'nmr_restraints_v2'


# ------------------------------------------------------------------------------------------------------------
# Pseudo-atoms
# ------------------------------------------------------------------------------------------------------------

# Markley et al. 1998, Table 1 ("Pseudoatoms for the common amino acids and nucleotides"): the
#  pseudo-atoms that are not "every hydrogen named H<x> and digits". Checked against the table in both
#  printings (J Mol Biol 280:933-952, p. 939, doi:10.1006/jmbi.1998.1852; Pure Appl Chem 70:117-142,
#  p. 125, doi:10.1351/pac199870010117), 2026-12-10.
PSEUDO_ATOMS = {
    ('ILE', 'QG'): ('HG12', 'HG13'),  # "g1-methylene"
    ('PHE', 'QR'): ('HD1', 'HD2', 'HE1', 'HE2', 'HZ'),  # "all ring"
    ('TYR', 'QR'): ('HD1', 'HD2', 'HE1', 'HE2'),
}
PSEUDO_ATOMS_CITATION = ('Markley JL, Bax A, Arata Y, Hilbers CW, Kaptein R, Sykes BD, Wright PE, Wüthrich K '
                         '(1998) Recommendations for the presentation of NMR structures of proteins and nucleic '
                         'acids. J Mol Biol 280:933-952 (Table 1). doi:10.1006/jmbi.1998.1852')


def expand_atom(name: str, atoms: set, hydrogens: list, comp: Optional[str] = None) -> list[str]:
    """ The structure's atoms that a restraint file's atom name stands for: itself, if the residue has
    it; the hydrogens of a pseudo-atom (module docstring); or none. hydrogens: the residue's
    hydrogen names, in file order; comp: its residue name. """

    if name in atoms:
        return [name]
    if len(name) < 2:
        return []
    special = PSEUDO_ATOMS.get(((comp or '').upper(), name))
    if special:
        members = [h for h in hydrogens if h in special]
        return members if len(members) == len(special) else []
    if name[0] == 'M':
        prefix = 'H' + name[1:]
        groups = {}
        for h in hydrogens:
            if h.startswith(prefix) and len(h) > 1:
                groups.setdefault(h[:-1], []).append(h)
        methyls = [group for group in groups.values() if len(group) == 3]
        return methyls[0] if len(methyls) == 1 else []
    if name[0] == 'Q':
        stem = name[2:] if name.startswith('QQ') else name[1:]
        if not stem or stem == 'R':  # QR (a whole ring): only Phe and Tyr's (PSEUDO_ATOMS)
            return []
        prefix = 'H' + stem
        if stem.endswith("'"):
            return [h for h in hydrogens if h in (prefix, prefix + "'")]
        return [h for h in hydrogens if h.startswith(prefix) and h[len(prefix):].isdigit()]
    return []


# ------------------------------------------------------------------------------------------------------------
# Reading
# ------------------------------------------------------------------------------------------------------------

def _value(text) -> Optional[str]:
    return None if text is None or text in ('.', '?', '') else text


def _int(text) -> Optional[int]:
    text = _value(text)
    try:
        return int(text) if text is not None else None
    except ValueError:
        return None


def _float(text) -> Optional[float]:
    text = _value(text)
    try:
        value = float(text) if text is not None else None
    except ValueError:
        return None
    return value if value is not None and math.isfinite(value) else None


# Some nmr_restraints_v2 files (1AFO, 1AJY, 1AMB, ...) have two _Constraint_file loops in their
#  constraint_statistics saveframe, a summary Wattos wrote, which pynmrstar refuses. Nothing here reads
#  that saveframe, so it is dropped and the file parsed again.
_STATISTICS_SAVEFRAME = re.compile(r'^[ \t]*save_constraint_statistics[ \t]*\n.*?^[ \t]*save_[ \t]*$', re.M | re.S)


def read_star(path: Path) -> pynmrstar.Entry:
    with gzip.open(path, 'rt', encoding='utf-8', errors='replace') as handle:
        text = handle.read()
    try:
        return pynmrstar.Entry.from_string(text)
    except pynmrstar.exceptions.ParsingError as error:
        if 'two loops with the same category' not in str(error):
            raise
        trimmed = _STATISTICS_SAVEFRAME.sub('', text, count=1)
        if trimmed == text:
            raise
        return pynmrstar.Entry.from_string(trimmed)


def entity_assemblies(entry: pynmrstar.Entry) -> dict:
    """ Entity_assembly ID -> its Asym_ID (label_asym_id), or None if it lists several. """

    found = {}
    for frame in entry.get_saveframes_by_category('assembly'):
        for loop in frame.loops:
            if loop.category != '_Entity_assembly':
                continue
            columns = {tag.lower(): i for i, tag in enumerate(loop.tags)}
            if 'id' not in columns or 'asym_id' not in columns:
                continue
            for row in loop.data:
                asym = _value(row[columns['asym_id']])
                found[row[columns['id']]] = asym if asym and ',' not in asym else None
    return found


def _frame_tag(frame, tag: str) -> Optional[str]:
    try:
        values = frame.get_tag(tag)
    except (KeyError, ValueError):
        return None
    return _value(values[0]) if values else None


# kind -> (saveframe category, loop category, table), in the order the lists are read
KINDS = {
    'distance': ('general_distance_constraints', '_Gen_dist_constraint', 'distance_restraints'),
    'torsion': ('torsion_angle_constraints', '_Torsion_angle_constraint', 'torsion_restraints'),
    'rdc': ('RDC_constraints', '_RDC_constraint', 'rdc_restraints'),
}


def constraint_lists(entry: pynmrstar.Entry, kind: str) -> list[dict]:
    """ The restraint lists of one kind (KINDS) in a file: [{kind, list_id, framecode,
    constraint_type, ..., tags, rows}], tags being the loop's tags (lower case) and rows its rows
    (lists of strings). """

    category, loop_category, _ = KINDS[kind]
    lists = []
    for frame in entry.get_saveframes_by_category(category):
        loop = next((loop for loop in frame.loops if loop.category == loop_category), None)
        info = {'kind': kind, 'list_id': _int(_frame_tag(frame, 'ID')), 'framecode': frame.name,
                'constraint_type': _frame_tag(frame, 'Constraint_type'),
                'potential_type': _frame_tag(frame, 'Potential_type'),
                'data_file_name': _frame_tag(frame, 'Data_file_name'), 'details': _frame_tag(frame, 'Details'),
                'tensor_magnitude': _float(_frame_tag(frame, 'Tensor_magnitude')) if kind == 'rdc' else None,
                'tensor_rhombicity': _float(_frame_tag(frame, 'Tensor_rhombicity')) if kind == 'rdc' else None,
                'tags': [], 'rows': []}
        if loop is not None:
            info['tags'], info['rows'] = [tag.lower() for tag in loop.tags], loop.data
        lists.append(info)
    return lists


def distance_lists(entry: pynmrstar.Entry) -> list[dict]:
    return constraint_lists(entry, 'distance')


# ------------------------------------------------------------------------------------------------------------
# The structure
# ------------------------------------------------------------------------------------------------------------

def deposited_structure(block: gemmi.cif.Block) -> gemmi.Structure:
    """ Every model as deposited, hydrogens and non-polymers included, first alternate conformation. """

    structure = gemmi.make_structure_from_block(block)
    structure.setup_entities()
    structure.remove_alternative_conformations()
    return structure


class Residues:
    """ The residues of the deposited structure's first model, by label_asym_id and label_seq_id,
    and each non-polymer subchain's residue if it has just one. """

    def __init__(self, structure: gemmi.Structure):
        self.polymer, self.single, counts = {}, {}, {}
        for chain in structure[0]:
            for residue in chain:
                atoms = [atom.name for atom in residue]
                info = (chain.name, residue.seqid.num, residue.name, set(atoms),
                        [atom.name for atom in residue if atom.is_hydrogen()])
                if residue.entity_type == gemmi.EntityType.Polymer:
                    self.polymer[(residue.subchain, residue.label_seq)] = info
                else:
                    counts[residue.subchain] = counts.get(residue.subchain, 0) + 1
                    self.single[residue.subchain] = info
        self.single = {s: info for s, info in self.single.items() if counts[s] == 1}

    def find(self, asym: Optional[str], seq: Optional[int], comp: Optional[str]):
        if asym is None:
            return None
        info = self.polymer.get((asym, seq)) if seq is not None else None
        if info is None:
            info = self.single.get(asym)
        if info is None or (comp or '').upper() != info[2].upper():
            return None
        return info


def model_coordinates(structure: gemmi.Structure, keys: dict) -> np.ndarray:
    """ (models, atoms, 3) array of the atoms in keys ((label_asym_id, label_seq_id or None,
    atom name) -> index), NaN where a model lacks one. """

    coords = np.full((len(structure), len(keys), 3), np.nan, dtype=np.float64)
    if not keys:
        return coords
    for m, model in enumerate(structure):
        for chain in model:
            for residue in chain:
                seq = residue.label_seq if residue.entity_type == gemmi.EntityType.Polymer else None
                for atom in residue:
                    index = keys.get((residue.subchain, seq, atom.name))
                    if index is not None:
                        coords[m, index] = atom.pos.tolist()
    return coords


# ------------------------------------------------------------------------------------------------------------
# The stage
# ------------------------------------------------------------------------------------------------------------

_SIDE = ('entity_assembly_id_%d', 'comp_index_id_%d', 'comp_id_%d', 'atom_id_%d', 'auth_atom_name_%d',
         'auth_atom_id_%d')


def _side(row: dict, n: int, assemblies: dict, residues: Residues) -> tuple[dict, list]:
    """ One atom of a file row: its columns, and the structure's atoms it stands for, [(key, name)]. """

    assembly, index, comp, atom_id, auth_name, auth_id = (row.get(tag % n) for tag in _SIDE)
    # The depositor's name: Auth_atom_name in nmr_data files (where Auth_atom_ID is already the
    #  structure's name), Auth_atom_ID in nmr_restraints_v2 files (where Auth_atom_name is empty)
    auth_atom = _value(auth_name) or _value(auth_id)
    asym = assemblies.get(assembly)
    seq = _int(index)
    comp, atom_id = _value(comp), _value(atom_id)
    info = residues.find(asym, seq, comp)
    is_polymer = info is not None and (asym, seq) in residues.polymer
    columns = {'label_asym_id': asym, 'label_seq_id': seq if (info is None or is_polymer) else None,
               'auth_asym_id': info[0] if info else None, 'auth_seq_id': info[1] if info else None,
               'comp_id': comp, 'atom_id': atom_id, 'auth_atom': auth_atom}
    if info is None or atom_id is None:
        return columns, []
    key_seq = seq if is_polymer else None
    return columns, [((asym, key_seq, name), name) for name in expand_atom(atom_id, info[3], info[4], comp)]


def _common(pdb_id: str, label: str, coordinates: str, info: dict, row: dict, restraint, member: int) -> dict:
    return {'pdb_id': pdb_id, 'source': label, 'list_id': info['list_id'], 'restraint_id': restraint,
            'member_id': member, 'combination_id': _int(row.get('combination_id')), 'coordinates': coordinates}


def _pair_rows(base: dict, atoms1: list, atoms2: list, keys: dict) -> list:
    """ A file row of two atoms, one table row per pair of the atoms they stand for; each with
    '_atoms' (two key indexes, or None if either atom is not mapped). """

    rows = []
    for key1, name1 in atoms1 or [(None, None)]:
        for key2, name2 in atoms2 or [(None, None)]:
            out = dict(base, p1_atom=name1, p2_atom=name2)
            out['_atoms'] = None
            if key1 is not None and key2 is not None:
                out['_atoms'] = (keys.setdefault(key1, len(keys)), keys.setdefault(key2, len(keys)))
            rows.append(out)
    return rows


def _rows_of_list(pdb_id: str, label: str, coordinates: str, info: dict, assemblies: dict, residues: Residues,
                  keys: dict) -> list:
    """ The table rows of one list, without their measurements; each with '_atoms' (the key indexes
    of its atoms, or None if one is not mapped). """

    kind, rows, member, tags = info['kind'], [], {}, info['tags']
    for raw in info['rows']:
        row = dict(zip(tags, raw))
        restraint = _int(row.get('id'))
        member[restraint] = member.get(restraint, 0) + 1
        base = _common(pdb_id, label, coordinates, info, row, restraint, member[restraint])
        if kind == 'torsion':
            atoms = []
            for n in range(1, 5):
                side, found = _side(row, n, assemblies, residues)
                base.update({'p%d_%s' % (n, k): v for k, v in side.items()})
                # Four definite atoms, or the angle is not measured
                base['p%d_atom' % n] = found[0][1] if len(found) == 1 else None
                atoms.append(found[0][0] if len(found) == 1 else None)
            base.update(torsion_name=_value(row.get('torsion_angle_name')),
                        target=_float(row.get('angle_target_val')), weight=_float(row.get('weight')),
                        lower=_float(row.get('angle_lower_bound_val')),
                        upper=_float(row.get('angle_upper_bound_val')))
            base['_atoms'] = (tuple(keys.setdefault(key, len(keys)) for key in atoms)
                              if all(key is not None for key in atoms) else None)
            rows.append(base)
            continue
        side1, atoms1 = _side(row, 1, assemblies, residues)
        side2, atoms2 = _side(row, 2, assemblies, residues)
        base.update({'p1_' + k: v for k, v in side1.items()})
        base.update({'p2_' + k: v for k, v in side2.items()})
        if kind == 'distance':
            base.update(logic_code=_value(row.get('member_logic_code')),
                        target=_float(row.get('target_val')) if _value(row.get('target_val')) else
                        _float(row.get('distance_val')),
                        lower=_float(row.get('distance_lower_bound_val')),
                        upper=_float(row.get('distance_upper_bound_val')))
        else:  # rdc: RDC_val in nmr_restraints_v2 files, Target_value in nmr_data files
            value = _float(row.get('rdc_val'))
            error = _float(row.get('rdc_val_err'))
            base.update(value=value if value is not None else _float(row.get('target_value')),
                        error=error if error is not None else _float(row.get('target_value_uncertainty')),
                        lower=_float(row.get('rdc_lower_bound')), upper=_float(row.get('rdc_upper_bound')),
                        scale_factor=_float(row.get('rdc_val_scale_factor')), weight=_float(row.get('weight')),
                        bond_length=_float(row.get('rdc_bond_length')))
        rows.extend(_pair_rows(base, atoms1, atoms2, keys))
    return rows


# ------------------------------------------------------------------------------------------------------------
# Measuring
# ------------------------------------------------------------------------------------------------------------

def dihedrals(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> np.ndarray:
    """ The dihedral angles of four points (arrays of shape (..., 3)), degrees, -180..180, IUPAC
    sign (positive clockwise looking from p1 to p2). NaN where a point is. """

    b1, b2, b3 = p1 - p0, p2 - p1, p3 - p2
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    x = np.sum(n1 * n2, axis=-1)
    y = np.linalg.norm(b2, axis=-1) * np.sum(b1 * n2, axis=-1)
    return np.degrees(np.arctan2(y, x))


def arc_violations(angles: np.ndarray, lower: float, upper: float) -> np.ndarray:
    """ How far each angle (degrees) is outside the range from lower up to upper around the circle:
    0 inside, else the shorter way to the nearer bound. lower and upper may lie outside -180..180;
    a range of 360° or more allows everything. """

    width = upper - lower
    if width >= 360:
        return np.where(np.isnan(angles), np.nan, 0.0)
    width %= 360
    past = np.mod(angles - lower, 360)  # from lower, going up
    return np.where(past <= width, 0.0, np.minimum(past - width, 360 - past))


def _floats(values: np.ndarray, ok: np.ndarray, digits: int) -> list:
    return [float(v) if good else None for v, good in zip(np.round(values, digits), ok)]


def _measure(kind: str, rows: list, coords: np.ndarray) -> None:
    """ Adds each row's measurements in every model (coords: model_coordinates). """

    mapped = [row for row in rows if row['_atoms'] is not None]
    if kind == 'torsion':
        for row in rows:
            row.update(angles=None, violations=None, max_violation=None)
        if not mapped:
            return
        index = np.array([row['_atoms'] for row in mapped])  # (rows, 4)
        angles = dihedrals(*(coords[:, index[:, i]] for i in range(4))).T  # (rows, models)
        finite = np.isfinite(angles)
        for n, row in enumerate(mapped):
            row['angles'] = _floats(angles[n], finite[n], 2)
            if row['lower'] is None or row['upper'] is None:
                continue
            violations = arc_violations(angles[n], row['lower'], row['upper'])
            ok = np.isfinite(violations)
            row['violations'] = _floats(violations, ok, 2)
            row['max_violation'] = float(np.round(violations[ok].max(), 2)) if ok.any() else None
        return

    for row in rows:
        row.update(distances=None)
        if kind == 'distance':
            row.update(d_min=None, d_mean=None, d_max=None)
        else:
            row.update(ux=None, uy=None, uz=None)
    if not mapped:
        return
    first = np.array([row['_atoms'][0] for row in mapped])
    second = np.array([row['_atoms'][1] for row in mapped])
    vectors = (coords[:, second] - coords[:, first]).transpose(1, 0, 2)  # (rows, models, 3)
    distances = np.linalg.norm(vectors, axis=2)
    finite = np.isfinite(distances)
    if kind == 'rdc':
        with np.errstate(invalid='ignore', divide='ignore'):
            units = vectors / distances[:, :, None]
        ok = finite & (distances > 0)
        for n, row in enumerate(mapped):
            row['distances'] = _floats(distances[n], finite[n], 3)
            for axis, name in enumerate(('ux', 'uy', 'uz')):
                row[name] = _floats(units[n, :, axis], ok[n], 4)
        return
    with np.errstate(invalid='ignore', all='ignore'):
        d_min = np.where(finite.any(axis=1), np.nanmin(np.where(finite, distances, np.inf), axis=1), np.nan)
        d_max = np.where(finite.any(axis=1), np.nanmax(np.where(finite, distances, -np.inf), axis=1), np.nan)
        d_mean = np.where(finite.any(axis=1), np.nansum(np.where(finite, distances, 0), axis=1) /
                          np.maximum(finite.sum(axis=1), 1), np.nan)
    for n, row in enumerate(mapped):
        row['distances'] = _floats(distances[n], finite[n], 3)
        row['d_min'] = float(d_min[n]) if np.isfinite(d_min[n]) else None
        row['d_mean'] = float(d_mean[n]) if np.isfinite(d_mean[n]) else None
        row['d_max'] = float(d_max[n]) if np.isfinite(d_max[n]) else None


def _empty() -> dict:
    return {table: [] for _, _, table in KINDS.values()} | {'restraint_lists': []}


def restraint_rows(pdb_id: str, path: Path, structure, coordinates: str = 'deposited') -> dict:
    """ {table: [row, ...]} for an entry's restraint file: distance_restraints, torsion_restraints,
    rdc_restraints and restraint_lists. structure: the coordinates to measure (a gemmi.Structure, or
    a function that gives it, called only if the file has restraints), described by `coordinates`. """

    label = source_label(path)
    relative = '%s/%s' % (path.parent.name, path.name)
    file_row = {'pdb_id': pdb_id, 'source': label, 'coordinates': coordinates, 'file': relative, 'kind': None,
                'list_id': None, 'framecode': None, 'constraint_type': None, 'potential_type': None,
                'data_file_name': None, 'details': None, 'tensor_magnitude': None, 'tensor_rhombicity': None, 'n_restraints': None,
                'n_rows': None, 'n_unmapped': None, 'error': None}
    out = _empty()
    try:
        entry = read_star(path)
    except Exception as error:  # A file pynmrstar can't parse gives no restraints, not a failed entry
        logger.warning('%s: cannot read %s: %s', pdb_id, path, error)
        out['restraint_lists'] = [dict(file_row, error='Cannot read the file: %s: %s'
                                       % (type(error).__name__, str(error)[:300]))]
        return out
    lists = [info for kind in KINDS for info in constraint_lists(entry, kind) if info['rows']]
    if not lists:
        out['restraint_lists'] = [dict(file_row, error='No distance, torsion-angle or RDC restraints in the file')]
        return out

    if callable(structure):
        structure = structure()
    residues = Residues(structure)
    assemblies = entity_assemblies(entry)
    keys = {}
    for info in lists:
        these = _rows_of_list(pdb_id, label, coordinates, info, assemblies, residues, keys)
        out[KINDS[info['kind']][2]].extend(these)
        out['restraint_lists'].append(dict(
            file_row, **{name: info[name] for name in ('kind', 'list_id', 'framecode', 'constraint_type',
                                                       'potential_type', 'data_file_name', 'details', 'tensor_magnitude',
                                                       'tensor_rhombicity')},
            n_restraints=len({row['restraint_id'] for row in these}), n_rows=len(these),
            n_unmapped=sum(1 for row in these if row['_atoms'] is None)))

    coords = model_coordinates(structure, keys)
    for kind, (_, _, table) in KINDS.items():
        _measure(kind, out[table], coords)
        for row in out[table]:
            del row['_atoms']
    return out


def run(data) -> dict:
    """ data: structure.EntryData. """

    paths = data.sources.get('restraints') or []
    if not paths:
        return _empty()
    if data.file.deposited_hydrogens or data.built:
        return restraint_rows(data.pdb_id, paths[0], lambda: deposited_structure(data.file.block))
    # Deposited without hydrogens: the polymer with Reduce's
    return restraint_rows(data.pdb_id, paths[0], data.structure, 'reduce')


STAGE = EntryStage(name='restraints', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS,
                   sources=sources)
