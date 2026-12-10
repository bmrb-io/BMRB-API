""" NMR restraints: the distance restraints (NOEs, hydrogen bonds, other distances) deposited with
NMR entries, mapped onto the structure's atoms, with the distance in every model of the deposited
coordinates. TODO.md: H.

Where they come from (two directories of the wwPDB archive, divided like mmCIF; see TODO.md H for
what is in each and how many entries have them):

  nmr_data/<mid>/<id>_nmr-data.str.gz         wwPDB's current NMR data files (NMR-STAR 3), for every
                                               new deposition and a remediated part of the older ones.
                                               Preferred where an entry has one.
  nmr_restraints_v2/<mid>/<id>_mr.str.gz       the older remediated restraint files (NMR Restraints
                                               Grid pipeline; Doreleijers et al. (2009) J Biomol NMR
                                               45:389), for entries up to about 2020.

Settings.nmr_data and Settings.nmr_restraints_v2 (REBOXITORY_NMR_DATA, REBOXITORY_NMR_RESTRAINTS_V2)
point at them; by default they are beside the divided mmCIF directory. Each entry reads one file,
the first found, and that file joins the entry's work cache key (EntryStage.sources).

Mapping. Both formats name residues by entity assembly and Comp_index_ID; the assembly saveframe's
_Entity_assembly loop gives each entity assembly's Asym_ID, which is the mmCIF label_asym_id, and
Comp_index_ID is the label_seq_id (checked on 36 entries, 2026-12-09: TODO.md H). A residue is
mapped only if the structure has it with the same residue name (case aside). Atom_ID is the atom
name of the structure (IUPAC/PDB), except for pseudo-atoms, which nmr_data files have already
expanded into explicit alternatives and nmr_restraints_v2 files keep: M<x> for a methyl, Q<x> for a
group (QD, QE of Phe/Tyr; QH1, QH2 of Arg; ...). These are expanded here by the hydrogen names of
the residue in the deposited structure, with no table of names:
  M<x>   the three hydrogens of the residue's one methyl whose names start with H<x> (the names
         grouped by all but their last character, the group of three): Ala MB -> HB1-3, Thr MG ->
         HG21-23 (not HG1), Ile MG -> HG21-23, Ile MD -> HD11-13, Leu MD1 -> HD11-13.
  Q<x>, QQ<x>   every hydrogen whose name starts with H<x>: Phe QD -> HD1, HD2; Arg QH1 -> HH11, HH12.
Anything else the residue doesn't have is left unmapped (atom null).

Distances are of the deposited coordinates, hydrogens as deposited, first alternate conformation,
every model: the restraints were refined against those, and they don't depend on Reduce. An entry
deposited without hydrogens (some older ones) gets Reduce's hydrogens on its polymer instead, when
Reduce ran (coordinates = "reduce"); without Reduce its hydrogens stay unmapped.
"""

import gzip
import logging
import math
import re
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
            'Entries without either file have no rows.'),
        'order': 'pdb_id, list_id, restraint_id, member_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, 'The file the restraint comes from: "nmr_data" or "nmr_restraints_v2".'),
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
    'restraint_lists': {
        'description': (
            'One row per distance restraint list of an entry\'s restraint file (see distance_restraints), and one '
            'row with a null list_id for a file that has no distance restraints or could not be read (error says '
            'which). Entries without a restraint file have no rows, so this also lists which entries have '
            'restraints.'),
        'order': 'pdb_id, list_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('source', S, '"nmr_data" or "nmr_restraints_v2".'),
            ('coordinates', S, '"deposited" or "reduce", as in distance_restraints.'),
            ('file', S, 'The restraint file, relative to its directory, such as "l2/1l2y_nmr-data.str.gz".'),
            ('list_id', I, 'The list\'s ID in the file (distance_restraints.list_id).'),
            ('framecode', S, 'The list\'s saveframe name, such as "XPLOR-NIH/CNS_distance_restraints_1".'),
            ('constraint_type', S, 'Constraint_type: "NOE", "hydrogen bond", "general distance", "NOE (lower '
                                   'bound)", ... as the file gives it.'),
            ('potential_type', S, 'Potential_type, such as "square-well-parabolic", "upper-bound-parabolic" (nmr_data '
                                  'files only).'),
            ('data_file_name', S, 'The depositor\'s file the list came from (Data_file_name), if given.'),
            ('n_restraints', I, 'Restraints in the list.'),
            ('n_rows', I, 'Rows of the list in distance_restraints (atom pairs, pseudo-atoms expanded).'),
            ('n_unmapped', I, 'Of those, rows with an atom not found in the structure.'),
            ('error', S, 'For a row with a null list_id: why the file gave no restraints.'),
        ],
    },
}

PARAMETERS = {'sources': [label for _, _, _, label in SOURCES], 'pseudo_atoms': 'expanded by hydrogen names (M, Q, QQ)'}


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


def sources(archive, pdb_id: str) -> list[Path]:
    """ The entry's restraint file: the first of nmr_data and nmr_restraints_v2 that has one. """

    lower = pdb_id.lower()
    for directory, pattern, _ in restraint_dirs(archive):
        path = directory / lower[1:3] / (pattern % lower)
        if path.is_file():
            return [path]
    return []


def source_label(path: Path) -> str:
    return 'nmr_data' if path.name.endswith('_nmr-data.str.gz') else 'nmr_restraints_v2'


# ------------------------------------------------------------------------------------------------------------
# Pseudo-atoms
# ------------------------------------------------------------------------------------------------------------

def expand_atom(name: str, atoms: set, hydrogens: list) -> list[str]:
    """ The structure's atoms that a restraint file's atom name stands for: itself, if the residue has
    it; the hydrogens of a pseudo-atom (module docstring); or none. hydrogens: the residue's
    hydrogen names, in file order. """

    if name in atoms:
        return [name]
    if len(name) < 2:
        return []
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
        if not stem or stem == 'R':  # QR (a whole ring) isn't a prefix of hydrogen names
            return []
        return [h for h in hydrogens if h.startswith('H' + stem)]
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


def distance_lists(entry: pynmrstar.Entry) -> list[dict]:
    """ The distance restraint lists of a file: [{list_id, framecode, constraint_type, ..., tags,
    rows}], tags being the loop's tags (lower case) and rows its rows (lists of strings). """

    lists = []
    for frame in entry.get_saveframes_by_category('general_distance_constraints'):
        loop = next((loop for loop in frame.loops if loop.category == '_Gen_dist_constraint'), None)
        info = {'list_id': _int(_frame_tag(frame, 'ID')), 'framecode': frame.name,
                'constraint_type': _frame_tag(frame, 'Constraint_type'),
                'potential_type': _frame_tag(frame, 'Potential_type'),
                'data_file_name': _frame_tag(frame, 'Data_file_name'), 'tags': [], 'rows': []}
        if loop is not None:
            info['tags'], info['rows'] = [tag.lower() for tag in loop.tags], loop.data
        lists.append(info)
    return lists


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
    return columns, [((asym, key_seq, name), name) for name in expand_atom(atom_id, info[3], info[4])]


def _rows_of_list(pdb_id: str, label: str, coordinates: str, info: dict, assemblies: dict, residues: Residues,
                  keys: dict) -> list:
    """ The table rows of one list, without distances; each with '_atoms' (two key indexes, or None). """

    rows, member, tags = [], {}, info['tags']
    for raw in info['rows']:
        row = dict(zip(tags, raw))
        restraint = _int(row.get('id'))
        member[restraint] = member.get(restraint, 0) + 1
        side1, atoms1 = _side(row, 1, assemblies, residues)
        side2, atoms2 = _side(row, 2, assemblies, residues)
        base = {'pdb_id': pdb_id, 'source': label, 'list_id': info['list_id'], 'restraint_id': restraint,
                'member_id': member[restraint], 'combination_id': _int(row.get('combination_id')),
                'logic_code': _value(row.get('member_logic_code')), 'coordinates': coordinates,
                **{'p1_' + k: v for k, v in side1.items()}, **{'p2_' + k: v for k, v in side2.items()},
                'target': _float(row.get('target_val')) if _value(row.get('target_val')) else
                _float(row.get('distance_val')),
                'lower': _float(row.get('distance_lower_bound_val')),
                'upper': _float(row.get('distance_upper_bound_val'))}
        for key1, name1 in atoms1 or [(None, None)]:
            for key2, name2 in atoms2 or [(None, None)]:
                out = dict(base, p1_atom=name1, p2_atom=name2)
                out['_atoms'] = None
                if key1 is not None and key2 is not None:
                    out['_atoms'] = (keys.setdefault(key1, len(keys)), keys.setdefault(key2, len(keys)))
                rows.append(out)
    return rows


def restraint_rows(pdb_id: str, path: Path, structure, coordinates: str = 'deposited') -> dict:
    """ {'distance_restraints': [...], 'restraint_lists': [...]} for an entry's restraint file.
    structure: the coordinates to measure (a gemmi.Structure, or a function that gives it, called
    only if the file has distance restraints), described by `coordinates`. """

    label = source_label(path)
    relative = '%s/%s' % (path.parent.name, path.name)
    file_row = {'pdb_id': pdb_id, 'source': label, 'coordinates': coordinates, 'file': relative, 'list_id': None, 'framecode': None,
                'constraint_type': None, 'potential_type': None, 'data_file_name': None, 'n_restraints': None,
                'n_rows': None, 'n_unmapped': None, 'error': None}
    try:
        entry = read_star(path)
    except Exception as error:  # A file pynmrstar can't parse gives no restraints, not a failed entry
        logger.warning('%s: cannot read %s: %s', pdb_id, path, error)
        return {'distance_restraints': [], 'restraint_lists': [dict(file_row, error='Cannot read the file: %s: %s'
                                                                    % (type(error).__name__, str(error)[:300]))]}
    lists = [info for info in distance_lists(entry) if info['rows']]
    if not lists:
        return {'distance_restraints': [], 'restraint_lists': [dict(file_row, error='No distance restraints in the file')]}

    if callable(structure):
        structure = structure()
    residues = Residues(structure)
    assemblies = entity_assemblies(entry)
    keys, rows, list_rows = {}, [], []
    for info in lists:
        these = _rows_of_list(pdb_id, label, coordinates, info, assemblies, residues, keys)
        rows.extend(these)
        list_rows.append(dict(file_row, list_id=info['list_id'], framecode=info['framecode'],
                              constraint_type=info['constraint_type'], potential_type=info['potential_type'],
                              data_file_name=info['data_file_name'],
                              n_restraints=len({row['restraint_id'] for row in these}), n_rows=len(these),
                              n_unmapped=sum(1 for row in these if row['_atoms'] is None)))

    coords = model_coordinates(structure, keys)
    pairs = [i for i, row in enumerate(rows) if row['_atoms'] is not None]
    if pairs:
        first = np.array([rows[i]['_atoms'][0] for i in pairs])
        second = np.array([rows[i]['_atoms'][1] for i in pairs])
        distances = np.linalg.norm(coords[:, first] - coords[:, second], axis=2).T  # (pairs, models)
        finite = np.isfinite(distances)
        with np.errstate(invalid='ignore', all='ignore'):
            d_min = np.where(finite.any(axis=1), np.nanmin(np.where(finite, distances, np.inf), axis=1), np.nan)
            d_max = np.where(finite.any(axis=1), np.nanmax(np.where(finite, distances, -np.inf), axis=1), np.nan)
            d_mean = np.where(finite.any(axis=1), np.nansum(np.where(finite, distances, 0), axis=1) /
                              np.maximum(finite.sum(axis=1), 1), np.nan)
        rounded = np.round(distances, 3)
        for n, i in enumerate(pairs):
            row = rows[i]
            row['distances'] = [float(v) if ok else None for v, ok in zip(rounded[n], finite[n])]
            row['d_min'] = float(d_min[n]) if np.isfinite(d_min[n]) else None
            row['d_mean'] = float(d_mean[n]) if np.isfinite(d_mean[n]) else None
            row['d_max'] = float(d_max[n]) if np.isfinite(d_max[n]) else None
    for row in rows:
        del row['_atoms']
        row.setdefault('distances', None)
        row.setdefault('d_min', None)
        row.setdefault('d_mean', None)
        row.setdefault('d_max', None)
    return {'distance_restraints': rows, 'restraint_lists': list_rows}


def run(data) -> dict:
    """ data: structure.EntryData. """

    paths = data.sources.get('restraints') or []
    if not paths:
        return {'distance_restraints': [], 'restraint_lists': []}
    if data.file.deposited_hydrogens or data.built:
        return restraint_rows(data.pdb_id, paths[0], lambda: deposited_structure(data.file.block))
    # Deposited without hydrogens: the polymer with Reduce's
    return restraint_rows(data.pdb_id, paths[0], data.structure, 'reduce')


STAGE = EntryStage(name='restraints', tables=TABLES, run=run, enabled=ENABLED, parameters=PARAMETERS,
                   sources=sources)
