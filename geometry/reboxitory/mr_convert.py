""" reboxitory convert-mr: converts the original restraint files of NMR entries that have no other
restraints, so that the restraint tables (stages/restraints.py) can have them. TODO.md: L; MR_CONVERSION.md: how it
was tested, the parser's known problems, and what to do when the parser is updated.

The original files (<id>.mr.gz, in nmr_restraints/ of the archive) are in each program's own format,
often several in one file. wwpdb.utils.nmr, the parser behind wwPDB's OneDep and bmrb-extract, reads
them and matches their atoms to the coordinates; mr_worker.py runs it, in a process of its own. Around
it, this module:

  1. finds the entries with an original file and neither an nmr_data nor an nmr_restraints_v2 file,
     or only one without restraints in it (restraints.has_restraints);
  2. runs the parser; if nothing comes out of an AMBER file, once more with the stray text between
     its &rst blocks commented out (comment_stray_text). The parser's result can depend on the order of
     Python's sets, which is random by default: it runs with a fixed seed, and with others if more of the
     file is lost than kept (SEEDS);
  3. corrects one atom name (correct_atom_names), and drops the restraints that aren't data
     (drop_chirality);
  4. checks the result against the deposited models. The parser can put restraints on the wrong
     residues and report success, or report failure over a detail, so its own verdict isn't used.
     The restraints of each list are taken per set of chains they connect, and a group that the
     models don't satisfy (PARAMETERS) is left out;
  5. writes what is left to Settings.mr_converted, divided like the archive:
     <id>_mr-converted.str.gz, which stages/restraints.py reads like the other two kinds, and
     <id>.json, a record of what happened, for every file tried. stages/mr_conversions.py puts the
     records in the release.

An entry is converted again when its files, the parser's version or the parameters change.
"""

import collections
import concurrent.futures
import datetime
import gzip
import json
import logging
import os
import re
import shutil
import signal
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Optional

import gemmi
import numpy as np
import pynmrstar

from reboxitory.archive import Archive, normalize_pdb_id
from reboxitory.config import Settings
from reboxitory.ingest import run_jobs
from reboxitory.stages import mr_conversions, restraints

logger = logging.getLogger(__name__)

WORKER = Path(__file__).with_name('mr_worker.py')
CONVERTED = '%s_mr-converted.str.gz'
# Raise it when the code here changes what comes out: every file is then converted again
CONVERTER_VERSION = 1
PARAMETERS = {
    # A distance restraint is satisfied in a model if the r^-6 sum over its alternatives is at most this
    #  much over its upper bound (or, with only a lower bound, under that), Å; a torsion-angle
    #  restraint, if the angle is at most this far outside its range, degrees. The mean over a group's
    #  restraints and models is its fit
    'distance_tolerance': 0.5,
    'torsion_tolerance': 10.0,
    # Whether distance restraints are on the right residues is judged with a wider tolerance: the models
    #  miss a right one by little, and a misplaced one by far. The share within it is the group's
    #  placement, and it must be this high. In 54 files (MR_CONVERSION.md) it was at least 0.81 for
    #  right groups of 5 or more restraints, wwPDB's own conversions among them, and at most 0.44 for wrong ones
    'placement_tolerance': 2.0,
    'min_placement': 0.7,
    # Distances within a residue or between neighbours, and omega angles, are satisfied even in the wrong
    #  place, so they are left out of this if a group has at least this many others
    'min_telling': 5,
    # Torsion angles are much the same along a helix or a strand, so misplaced ones can fit well too
    #  (0.52 to 1.0 when shifted by a residue or two; right groups of 10 or more 0.86 to 1.0). So the
    #  limit is high, unless most distances within the chain are kept, which shows that its residue
    #  numbers were understood; and if most of them are not, no torsion angle is kept
    'min_torsion_fit': 0.9,
    'min_torsion_fit_confirmed': 0.7,
}
# PYTHONHASHSEED for the parser. The first is for every file; the others are tried if more restraints were
#  lost than kept, and the best result is used. 2B6G: 2,134 restraints with most seeds, 35 with one in
#  five. Not in PARAMETERS: files converted before this are done again only if they lost that much
SEEDS = (0, 1, 2)
# Å: longer than any bond in a polymer (S-S: 2.05), shorter than between two heavy atoms bonded to the
#  same one (2.2 and more)
MAX_BOND = 2.15
# Reported problems kept as examples in a record
EXAMPLES = 10


# ------------------------------------------------------------------------------------------------------------
# Around the parser
# ------------------------------------------------------------------------------------------------------------

_RST_START = re.compile(r'\s*&(rst|align)\b', re.I)
_RST_END = re.compile(r'&end|/\s*$', re.I)
# The file's header, and coordinates in PDB format, which the parser knows
_KNOWN_LINE = re.compile(r'\*|\s*#|\s*$|(MODEL|ATOM|HETATM|ANISOU|TER|ENDMDL|END|REMARK|CONECT|MASTER)\b')


def comment_stray_text(text: str) -> Optional[str]:
    """ An AMBER restraint file with every line outside its &rst ... &end blocks made a comment: a
    comment wrapped onto a second line, or a paragraph of explanation, makes the parser refuse the
    whole file (2MB0, 2MKI, 2MF0). None if it isn't an AMBER file, or has nothing to change. """

    lines, inside, changed = [], False, False
    if not re.search(r'^\s*&rst\b', text, re.I | re.M):
        return None
    for line in text.split('\n'):
        inside = inside or bool(_RST_START.match(line))
        if inside:
            inside = not _RST_END.search(line)
        elif not _KNOWN_LINE.match(line):
            line, changed = '# ' + line.strip(), True
        lines.append(line)
    return '\n'.join(lines) if changed else None


def _loops(entry: pynmrstar.Entry):
    """ (kind, list ID, loop, {tag: column}) of every list of restraints. """

    for kind, (category, loop_category, _) in restraints.KINDS.items():
        for frame in entry.get_saveframes_by_category(category):
            for loop in frame.loops:
                if loop.category == loop_category:
                    yield kind, restraints._int(frame.get_tag('ID')[0]), loop, \
                        {tag.lower(): n for n, tag in enumerate(loop.tags)}


def correct_atom_names(entry: pynmrstar.Entry) -> dict:
    """ Changes atom names the parser gets wrong, in place. Returns {correction: how often}.

    RNA H2'': the parser takes an RNA residue's H2'' for its hydroxyl, HO2' (a rule meant for the
    modified residue 5MC). In X-PLOR's older names it is the hydrogen on C2', H2'. 102 restraints of
    7T1N: 5 % are satisfied as HO2', 97 % as H2'. Not changed in a file that also names an H2'. """

    found, both = [], False
    for _, _, loop, columns in _loops(entry):
        for n in range(1, 5):
            names = ['comp_id_%d' % n, 'atom_id_%d' % n, 'auth_atom_name_%d' % n]
            if not all(name in columns for name in names):
                continue
            comp, atom, author = (columns[name] for name in names)
            for row in loop.data:
                if row[comp] in ('A', 'C', 'G', 'U'):
                    both = both or row[author] == "H2'"
                    if row[author] == "H2''" and row[atom] == "HO2'":
                        found.append((row, atom, columns.get('auth_atom_id_%d' % n)))
    if both or not found:
        return {}
    for row, *columns in found:
        for column in columns:
            if column is not None:
                row[column] = "H2'"
    return {"RNA H2'': HO2' -> H2'": len(found)}


# ------------------------------------------------------------------------------------------------------------
# Checking against the models
# ------------------------------------------------------------------------------------------------------------

def _satisfied(kind: str, rows: list) -> Optional[tuple]:
    """ The share of the models in which a restraint (its rows, the alternatives) is satisfied, with the
    tolerance and (for distances) with placement_tolerance; None if that can't be told: atoms not in
    the structure, no bounds, or an RDC. """

    if kind == 'distance':
        measured = [row['distances'] for row in rows if row['distances']]
        upper = max((row['upper'] for row in rows if row['upper'] is not None), default=None)
        lower = min((row['lower'] for row in rows if row['lower'] is not None), default=None)
        if not measured or (upper is None and lower is None):
            return None
        distances = np.array(measured, dtype=float)
        with np.errstate(all='ignore'):
            combined = np.nansum(distances ** -6, axis=0) ** (-1 / 6)
        combined = combined[np.isfinite(combined)]
        excess = combined - upper if upper is not None else lower - combined
        tolerances = PARAMETERS['distance_tolerance'], PARAMETERS['placement_tolerance']
    elif kind == 'torsion':
        measured = [row['violations'] for row in rows if row['violations']]
        if not measured:
            return None
        violation = np.array(measured, dtype=float)
        excess = np.where(np.isfinite(violation), violation, np.inf).min(axis=0)
        excess = excess[np.isfinite(excess)]
        tolerances = (PARAMETERS['torsion_tolerance'],) * 2
    else:
        return None
    return tuple(float(np.mean(excess <= tolerance)) for tolerance in tolerances) if len(excess) else None


def _chains_and_telling(kind: str, rows: list) -> tuple[tuple, bool]:
    """ The chains (label_asym_id) a restraint connects, and whether it tells anything about being on the
    right residues: a distance if it reaches past the next residue, a torsion angle if it isn't omega. """

    atoms = range(1, 5 if kind == 'torsion' else 3)
    residues = {(row['p%d_label_asym_id' % n], row['p%d_label_seq_id' % n]) for row in rows for n in atoms}
    chains = tuple(sorted({chain or '?' for chain, _ in residues}))
    if kind == 'torsion':
        return chains, [rows[0]['p%d_atom_id' % n] for n in atoms] != ['CA', 'C', 'N', 'CA']
    numbers = [number for _, number in residues if number is not None]
    return chains, len(chains) > 1 or (bool(numbers) and max(numbers) - min(numbers) > 1)


def drop_chirality(rows: dict, structure: gemmi.Structure) -> int:
    """ Removes the torsion-angle restraints that aren't about a torsion: AMBER files have "chirality"
    restraints for every tetrahedral centre (atoms such as N, C, HA, CB), which keep a centre from
    inverting. They are made by a program (makeCHIR_RST), not measured, are satisfied by any structure,
    and are often more than half of what the parser lists as torsion angles. Told by their atoms: a
    torsion's are bonded in a row. Returns how many restraints were removed. """

    positions = {(residue.subchain, residue.label_seq, atom.name): atom.pos
                 for chain in structure[0] for residue in chain for atom in residue}

    def along_bonds(row: dict) -> bool:
        atoms = [positions.get((row['p%d_label_asym_id' % n], row['p%d_label_seq_id' % n], row['p%d_atom_id' % n]))
                 for n in range(1, 5)]
        return all(a is None or b is None or a.dist(b) <= MAX_BOND for a, b in zip(atoms, atoms[1:]))

    dropped = {(row['list_id'], row['restraint_id']) for row in rows['torsion_restraints'] if not along_bonds(row)}
    rows['torsion_restraints'] = [row for row in rows['torsion_restraints']
                                  if (row['list_id'], row['restraint_id']) not in dropped]
    return len(dropped)


def check(rows: dict) -> tuple[list, dict]:
    """ Compares an entry's restraints (restraints.restraint_rows) with its models. Returns the groups, one
    per list and set of chains, with their fit and whether to keep them, and {(kind, list_id,
    restraint_id): its group's chains}. """

    lists = {(row['kind'], row['list_id']): row for row in rows['restraint_lists'] if row['kind']}
    groups, members = {}, {}
    for kind, (_, _, table) in restraints.KINDS.items():
        found = collections.defaultdict(list)
        for row in rows[table]:
            found[(kind, row['list_id'], row['restraint_id'])].append(row)
        for key, alternatives in found.items():
            chains, telling = _chains_and_telling(kind, alternatives)
            members[key] = chains
            group = groups.setdefault((kind, key[1], chains), {'n': 0, 'telling': [], 'other': []})
            group['n'] += 1
            shares = _satisfied(kind, alternatives)
            if shares is not None:
                group['telling' if telling else 'other'].append(shares)

    out, placed = [], collections.Counter()  # placed: per chain, its distances kept less those not
    for (kind, list_id, chains), group in groups.items():
        checked = group['telling'] + group['other']
        used = group['telling'] if len(group['telling']) >= PARAMETERS['min_telling'] else checked
        if kind == 'torsion':
            checked = used
        fit = float(np.mean([share for share, _ in checked])) if checked else None
        placement = float(np.mean([share for _, share in used])) if used and kind == 'distance' else None
        kept, reason = True, None
        if kind != 'rdc' and fit is None:
            kept, reason = False, 'cannot be checked: atoms not in the deposited structure, or no bounds'
        elif kind == 'distance':
            if placement < PARAMETERS['min_placement']:
                kept, reason = False, 'not satisfied by the models'
            if len(chains) == 1:
                placed[chains[0]] += len(used) if kept else -len(used)
        listed = lists[(kind, list_id)]
        out.append({'kind': kind, 'list_id': list_id, 'framecode': listed['framecode'],
                    'constraint_type': listed['constraint_type'], 'data_file_name': listed['data_file_name'],
                    'chains': list(chains), 'n_restraints': group['n'], 'n_checked': len(checked),
                    'fit': None if fit is None else round(fit, 3),
                    'placement': None if placement is None else round(placement, 3), 'kept': kept, 'reason': reason})
    for group in out:
        # An RDC says nothing by itself (no alignment tensor is fitted), and a torsion angle little, so they
        #  go by their chains' distances too
        if group['kind'] == 'distance' or not group['kept']:
            continue
        chain = min(placed[name] for name in group['chains'])
        confirmed = chain >= PARAMETERS['min_telling']
        if chain <= -PARAMETERS['min_telling']:
            group.update(kept=False, reason='the distance restraints of the chain are not satisfied by the models')
        elif group['kind'] == 'torsion' and group['fit'] < PARAMETERS['min_torsion_fit' + '_confirmed' * confirmed]:
            group.update(kept=False, reason='not satisfied by the models')
    out.sort(key=lambda g: (list(restraints.KINDS).index(g['kind']), g['list_id'], g['chains']))
    return out, members


def keep_groups(entry: pynmrstar.Entry, groups: list, members: dict) -> pynmrstar.Entry:
    """ The part of a converted file that stages/restraints.py reads, without the groups not kept. """

    kept = {(g['kind'], g['list_id'], tuple(g['chains'])) for g in groups if g['kept']}
    out = pynmrstar.Entry.from_scratch(entry.entry_id)
    for frame in entry.get_saveframes_by_category('assembly'):
        out.add_saveframe(frame)
    remaining = set()
    for kind, list_id, loop, columns in _loops(entry):
        loop.data = [row for row in loop.data if (
            kind, list_id, members.get((kind, list_id, restraints._int(row[columns['id']])))) in kept]
        if loop.data:
            remaining.add((kind, list_id))
    for kind, (category, _, _) in restraints.KINDS.items():
        for frame in entry.get_saveframes_by_category(category):
            if (kind, restraints._int(frame.get_tag('ID')[0])) in remaining:
                out.add_saveframe(frame)
    return out


# ------------------------------------------------------------------------------------------------------------
# One entry
# ------------------------------------------------------------------------------------------------------------

def _run_worker(python: str, work: Path, components: Path, name: str, timeout: float, seed: int = SEEDS[0]) -> dict:
    """ Runs mr_worker.py; {'ok', 'error', 'seconds'}. Kills it and whatever it started at the timeout. """

    for file_name in ('out.str', 'log.json', 'worker.json'):
        (work / file_name).unlink(missing_ok=True)
    started = time.time()
    # As isolated as with -I, which would ignore the seed too
    environment = {key: value for key, value in os.environ.items() if not key.startswith('PYTHON')}
    environment['PYTHONHASHSEED'] = str(seed)
    with open(work / 'worker.log', 'ab') as log:
        process = subprocess.Popen([python, '-sP', str(WORKER), str(work), str(components), name], cwd=work,
                                   env=environment, stdin=subprocess.DEVNULL, stdout=log, stderr=log,
                                   start_new_session=True)
        try:
            code = process.wait(timeout)
        except subprocess.TimeoutExpired:
            code = None
        finally:
            try:
                os.killpg(process.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            process.wait()
    seconds = round(time.time() - started, 1)
    if code is None:
        return {'ok': False, 'error': 'Not finished after %.0f s' % timeout, 'seconds': seconds}
    try:
        return json.loads((work / 'worker.json').read_text())
    except (OSError, ValueError):
        return {'ok': False, 'error': 'The parser died (exit status %s)' % code, 'seconds': seconds}


def _problems(work: Path) -> dict:
    """ What the parser's report says went wrong: {'counts': {kind: messages}, 'examples': [...]}. """

    try:
        report = json.loads((work / 'log.json').read_text())
    except (OSError, ValueError):
        return {'counts': {}, 'examples': []}
    counts, examples = collections.Counter(), []
    for level in ('error', 'warning'):
        for kind, items in (report.get(level) or {}).items():
            if not isinstance(items, list):
                continue
            # Several messages in one description, a line each. A few items are only the text
            texts = [str(item.get('description') if isinstance(item, dict) else item) for item in items]
            lines = [line for text in texts for line in text.split('\n') if line.strip()]
            counts[kind] += len(lines)
            examples += ['%s: %s' % (kind, line[:300]) for line in lines[:3]]
    return {'counts': dict(counts), 'examples': examples[:EXAMPLES]}


def _measure(pdb_id: str, star: str, work: Path, structure: gemmi.Structure) -> dict:
    # restraint_rows reads files, and takes the source's label from the name
    path = work / (CONVERTED % pdb_id.lower())
    path.write_bytes(gzip.compress(star.encode(), 1))
    return restraints.restraint_rows(pdb_id, path, structure)


def _convert_once(pdb_id: str, mr_file: Path, cif_file: Path, python: str, components: Path, scratch: Path,
                  timeout: float, keep_work: Optional[Path], seed: int) -> tuple[dict, Optional[str]]:

    name, started = pdb_id.lower(), time.time()
    record = _new_record(pdb_id)
    scratch.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=name + '-', dir=scratch))
    star, entry = None, None
    try:
        text = gzip.decompress(mr_file.read_bytes()).decode('utf-8', errors='replace')
        with gzip.open(cif_file, 'rb') as source, open(work / (name + '.cif'), 'wb') as target:
            shutil.copyfileobj(source, target)
        for changed in (None, 'stray text commented out'):
            content = comment_stray_text(text) if changed else text
            if content is None:
                break
            (work / (name + '.mr')).write_text(content, encoding='utf-8')
            result = _run_worker(python, work, components, name, timeout, seed)
            record['attempts'].append(dict(result, changed=changed, seed=seed))
            record['problems'] = _problems(work)
            if (work / 'out.str').exists():
                entry = pynmrstar.Entry.from_string((work / 'out.str').read_text(encoding='utf-8'))
                if any(loop.data for _, _, loop, _ in _loops(entry)):
                    break
                entry = None
            if result['error'] and not (work / 'log.json').exists():
                break  # It crashed or ran out of time: not something in the text

        if entry is None:
            errors = [a['error'] for a in record['attempts'] if a['error']]
            record['status'] = 'failed' if errors else 'none'
            record['message'] = errors[-1] if errors else 'No restraints found, or the format was not recognised'
        else:
            record['corrections'] = correct_atom_names(entry)
            block = gemmi.cif.read(str(work / (name + '.cif'))).sole_block()
            structure = restraints.deposited_structure(block)
            rows = _measure(pdb_id, str(entry), work, structure)
            record['n_chirality'] = drop_chirality(rows, structure)
            record['groups'], members = check(rows)
            kept = [group['kept'] for group in record['groups']]
            record['status'] = 'converted' if all(kept) else 'partly' if any(kept) else 'rejected'
            if not kept:
                record.update(status='none', message='Only restraints that keep the chirality')
            if any(kept):
                star = str(keep_groups(entry, record['groups'], members))
        if keep_work:
            shutil.copytree(work, keep_work / name, dirs_exist_ok=True)
    except Exception as error:  # One file must not stop the rest
        logger.debug('%s', pdb_id, exc_info=True)
        record.update(status='failed', message='%s: %s' % (type(error).__name__, str(error)[:500]))
        star = None
    finally:
        shutil.rmtree(work, ignore_errors=True)
    record['seconds'] = round(time.time() - started, 1)
    return record, star


def _kept_and_lost(record: dict) -> tuple[int, int]:
    """ Restraints kept, and those left out or not placed (by the parser's messages, so not exactly). """

    kept = sum(group['n_restraints'] for group in record['groups'] if group['kept'])
    left_out = sum(group['n_restraints'] for group in record['groups'] if not group['kept'])
    return kept, left_out + sum(record['problems']['counts'].get(kind, 0) for kind in mr_conversions.NOT_PLACED)


def _mostly_lost(record: dict) -> bool:
    """ Whether other seeds are worth trying. Not after a failure: a time limit would be waited for again. """

    kept, lost = _kept_and_lost(record)
    return record['status'] != 'failed' and lost > kept


def convert_entry(pdb_id: str, mr_file: Path, cif_file: Path, python: str, components: Path, scratch: Path,
                  timeout: float, keep_work: Optional[Path] = None) -> tuple[dict, Optional[str]]:
    """ (record, NMR-STAR text or None) for one entry: the best result of the SEEDS that were tried. """

    best, tried = None, []
    for seed in SEEDS:
        keep = keep_work / ('seed%d' % seed) if keep_work and tried else keep_work
        record, star = _convert_once(pdb_id, mr_file, cif_file, python, components, scratch, timeout, keep, seed)
        kept, lost = _kept_and_lost(record)
        tried.append({'seed': seed, 'status': record['status'], 'kept': kept, 'lost': lost,
                      'seconds': record['seconds']})
        if best is None or (kept, -lost) > best[0]:
            best = (kept, -lost), record, star
        if len(tried) == 1 and not _mostly_lost(record):
            break
    _, record, star = best
    record.update(seeds=tried, seconds=round(sum(one['seconds'] for one in tried), 1))
    return record, star


# ------------------------------------------------------------------------------------------------------------
# All of them
# ------------------------------------------------------------------------------------------------------------

def parser_version(python: str) -> str:
    try:
        result = subprocess.run([python, '-I', str(WORKER), '--version'], capture_output=True, text=True, timeout=120)
        version = result.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        version = ''
    if not version:
        raise RuntimeError('%s has no wwpdb.utils.nmr. Install it there (requirements-mr.txt), or set '
                           'REBOXITORY_MR_PYTHON to a Python that has it.' % python)
    return version


def candidates(archive: Archive) -> dict[str, tuple]:
    """ {PDB ID: (original restraint file, wwPDB's file or None)} of the entries with no other restraints:
    without a file of wwPDB's, or with one that has none in it. """

    found = {}
    directory = restraints.original_dir(archive)
    if not directory.is_dir():
        raise RuntimeError('No %s: mirror it from the archive (README.md), or set REBOXITORY_NMR_RESTRAINTS'
                           % directory)
    for path in sorted(directory.glob('??/*.mr.gz')):
        try:
            pdb_id = normalize_pdb_id(path.name[:-len('.mr.gz')])
        except ValueError:
            continue
        if archive.entry_path(pdb_id):
            found[pdb_id] = (path, restraints.wwpdb_file(archive, pdb_id))
    others = [pdb_id for pdb_id, (_, other) in found.items() if other]
    with concurrent.futures.ProcessPoolExecutor(max_workers=archive.settings.workers) as pool:
        for pdb_id, has in zip(others, pool.map(restraints.has_restraints, [found[pdb_id][1] for pdb_id in others],
                                                chunksize=32)):
            if has:
                del found[pdb_id]
    return found


def output_paths(settings: Settings, pdb_id: str) -> tuple[Path, Path]:
    """ (converted file, record) """

    lower = pdb_id.lower()
    directory = settings.mr_converted / lower[1:3]
    return directory / (CONVERTED % lower), directory / ('%s.json' % lower)


def read_records(directory: Path) -> list[dict]:
    records = []
    for path in sorted(directory.glob('??/*.json')) if directory.is_dir() else []:
        try:
            records.append(json.loads(path.read_text()))
        except ValueError:
            logger.warning('%s is not a readable record', path)
    return records


def _key(version: str, mr_file: Path, cif_file: Path, replaces: Optional[Path] = None) -> dict:
    """ replaces: wwPDB's file, if it has no restraints. restraints.sources looks for it here. """

    stamp = lambda path: [path.stat().st_size, int(path.stat().st_mtime)]
    key = {'parser_version': version, 'converter_version': CONVERTER_VERSION, 'parameters': PARAMETERS,
           'mr_file': stamp(mr_file), 'cif_file': stamp(cif_file)}
    return key | {'replaces': restraints.file_stamp(replaces)} if replaces else key


def _component_ids(cif_file: str) -> set:
    try:
        block = gemmi.cif.read(cif_file).sole_block()
    except (OSError, ValueError, RuntimeError):
        return set()  # convert_entry reports it
    return {gemmi.cif.as_string(value).upper() for value in block.find_values('_chem_comp.id')}


def prepare_components(ccd: Path, wanted: set, directory: Path) -> None:
    """ Writes the wanted components of the CCD (components.cif.gz) as the files the parser looks up. The
    directory is started afresh when the CCD changes. """

    stamp = '%d %d' % (ccd.stat().st_size, int(ccd.stat().st_mtime))
    marker = directory / 'ccd'
    if directory.exists() and (not marker.exists() or marker.read_text() != stamp):
        shutil.rmtree(directory)
    directory.mkdir(parents=True, exist_ok=True)
    path_of = lambda comp: directory / (comp[-2:] if len(comp) > 3 else comp[0]) / comp / ('%s.cif' % comp)
    missing = {comp for comp in wanted if re.fullmatch(r'[A-Z0-9]{1,5}', comp) and not path_of(comp).exists()}
    if missing:
        out = None
        with gzip.open(ccd, 'rt', encoding='utf-8', errors='replace') as lines:
            for line in lines:
                if line.startswith('data_'):
                    if out:
                        out.close()
                        out = None
                        if not missing:
                            break
                    comp = line[5:].strip().upper()
                    if comp in missing:
                        missing.discard(comp)
                        path_of(comp).parent.mkdir(parents=True, exist_ok=True)
                        out = open(path_of(comp), 'w', encoding='utf-8')
                if out:
                    out.write(line)
        if out:
            out.close()
    marker.write_text(stamp)


def _write(path: Path, data: bytes) -> None:
    """ Writes a file, unless it already has this content: its time is part of the entry's cache key. """

    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and path.read_bytes() == data:
        return
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_bytes(data)
    os.replace(temporary, path)


def _new_record(pdb_id: str) -> dict:
    return {'pdb_id': pdb_id, 'status': None, 'message': None, 'attempts': [], 'corrections': {}, 'n_chirality': 0,
            'groups': [], 'problems': {'counts': {}, 'examples': []}}


def _job(job: tuple) -> dict:
    pdb_id, mr_file, cif_file, python, components, scratch, timeout, keep_work = job[:8]
    return _save(job, *convert_entry(pdb_id, mr_file, cif_file, python, components, scratch, timeout, keep_work))


def _died(job: tuple) -> dict:
    """ The record of a file whose worker process died (not the parser's own, which _run_worker reports). """

    return _save(job, dict(_new_record(job[0]), status='failed', message='The worker process died (out of memory?)',
                           seconds=None), None)


def _save(job: tuple, record: dict, star: Optional[str]) -> dict:
    converted, record_file, key = job[8:]
    record.update(key=key, converted_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'))
    if star:
        _write(converted, gzip.compress(star.encode(), 9, mtime=0))
    else:
        converted.unlink(missing_ok=True)
    _write(record_file, json.dumps(record, indent=1).encode())
    return record


def convert_all(settings: Settings, pdb_ids: Optional[list] = None, force: bool = False, limit: Optional[int] = None,
                keep_work: Optional[Path] = None) -> list[dict]:
    """ Converts what is new or changed; returns the records of the entries asked for (every candidate
    without pdb_ids). With pdb_ids, entries that have another restraint file are converted too, for
    comparison: the ingest reads the other file. """

    archive = Archive(settings)
    version = parser_version(settings.mr_python)
    if pdb_ids is None:
        files = candidates(archive)
        if not files:
            # Something is wrong with the archive: not a reason to remove what is converted
            raise RuntimeError('No original restraint file in %s of an entry without other restraints'
                               % restraints.original_dir(archive))
        for record in settings.mr_converted.glob('??/*.json') if settings.mr_converted.is_dir() else []:
            if record.stem.upper() not in files:
                # wwPDB has its restraints now, or it left the archive
                for path in output_paths(settings, record.stem):
                    path.unlink(missing_ok=True)
    else:
        files = {}
        for pdb_id in map(normalize_pdb_id, pdb_ids):
            path = restraints.original_dir(archive) / pdb_id[1:3].lower() / ('%s.mr.gz' % pdb_id.lower())
            if path.exists() and archive.entry_path(pdb_id):
                files[pdb_id] = (path, None)
            else:
                logger.warning('%s: no original restraint file, or no mmCIF file, in the archive', pdb_id)
    files = dict(list(files.items())[:limit])

    records, jobs = [], []
    components, scratch = settings.cache_dir / 'mr-components', settings.cache_dir / 'mr-work'
    for pdb_id, (mr_file, replaces) in files.items():
        cif_file = archive.entry_path(pdb_id)
        converted, record_file = output_paths(settings, pdb_id)
        key = _key(version, mr_file, cif_file, replaces)
        if not force and record_file.exists():
            try:
                record = json.loads(record_file.read_text())
            except ValueError:
                record = {}
            # Without seeds: converted before there were SEEDS
            if (record.get('key') == key and ('seeds' in record or not _mostly_lost(record))
                    and (converted.exists() or record['status'] not in ('converted', 'partly'))):
                records.append(record)
                continue
        jobs.append((pdb_id, mr_file, cif_file, settings.mr_python, components, scratch, settings.mr_timeout,
                     keep_work, converted, record_file, key))
    logger.info('wwpdb.utils.nmr %s: %d original restraint files, %d already converted, %d to do', version, len(files),
                len(records), len(jobs))
    if not jobs:
        return records
    with concurrent.futures.ProcessPoolExecutor(max_workers=settings.workers) as pool:
        wanted = set().union(*pool.map(_component_ids, [str(job[2]) for job in jobs], chunksize=8))
    prepare_components(archive.ccd_path(), wanted, components)
    done = []

    def report(record: dict) -> None:
        done.append(record)
        logger.info('%d/%d %s: %s', len(done), len(jobs), record['pdb_id'], describe(record))

    run_jobs(jobs, settings.workers, report, _job, _died)
    records += done
    return sorted(records, key=lambda record: record['pdb_id'])


# ------------------------------------------------------------------------------------------------------------
# Summaries, to compare versions of the parser
# ------------------------------------------------------------------------------------------------------------

def counts(record: dict) -> dict:
    """ The numbers that say how well a file was converted. """

    out = {'status': record['status']}
    for kind in restraints.KINDS:
        groups = [group for group in record['groups'] if group['kind'] == kind]
        out[kind] = sum(group['n_restraints'] for group in groups if group['kept'])
        out[kind + '_left_out'] = sum(group['n_restraints'] for group in groups if not group['kept'])
    return out


def describe(record: dict) -> str:
    numbers = counts(record)
    parts = ['%d %s' % (numbers[kind], kind) + (' (%d left out)' % numbers[kind + '_left_out']
                                                if numbers[kind + '_left_out'] else '')
             for kind in restraints.KINDS if numbers[kind] or numbers[kind + '_left_out']]
    return ', '.join([record['status']] + parts + ([record['message']] if record['message'] else []))


def summarize(records: list) -> dict:
    """ For a file to keep and compare later conversions with (compare). """

    return {'parser_version': sorted({record['key']['parser_version'] for record in records}),
            'converter_version': CONVERTER_VERSION, 'parameters': PARAMETERS,
            'entries': {record['pdb_id']: counts(record) for record in sorted(records, key=lambda r: r['pdb_id'])}}


def compare(old: dict, new: dict) -> list[str]:
    """ What changed between two summaries, a line per entry, the largest losses first. """

    lines = []
    total = lambda entry: sum(entry[kind] for kind in restraints.KINDS)
    for pdb_id in sorted(set(old['entries']) & set(new['entries'])):
        before, after = old['entries'][pdb_id], new['entries'][pdb_id]
        if before != after:
            changes = ['%s %s -> %s' % (name, before[name], after[name]) for name in before
                       if before[name] != after[name]]
            lines.append((total(after) - total(before), '%s: %s' % (pdb_id, ', '.join(changes))))
    return [line for _, line in sorted(lines)]
