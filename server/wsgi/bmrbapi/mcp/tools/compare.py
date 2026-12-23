""" Comparing the chemical shifts of two entries residue by residue: a protein or a nucleic acid free and
bound, wild type and mutant, or under two sets of conditions. """

import math
import statistics
from collections import defaultdict
from fnmatch import fnmatchcase

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.provenance import provenance
from bmrbapi.mcp.quality import REFERENCING, REFERENCING_NOTE, describe_lists
from bmrbapi.mcp.semantics import shift_list_conditions_sql
from bmrbapi.mcp.tools.common import CONDITION_TABLES, PH_NOTE, column

# Atoms compared by default, by kind of polymer (names a list doesn't have are left out)
PROTEIN_ATOMS = ('H', 'N', 'HA', 'HA2', 'HA3', 'CA', 'CB', 'C')
NUCLEIC_ATOMS = ('H1', 'H2', 'H3', 'H5', 'H6', 'H7', 'H8', "H1'", 'C2', 'C5', 'C6', 'C8', "C1'", 'N1', 'N3')
KINDS = {'polypeptide(L)': 'protein', 'polypeptide(D)': 'protein', 'polyribonucleotide': 'nucleic acid',
         'polydeoxyribonucleotide': 'nucleic acid', 'polydeoxyribonucleotide/polyribonucleotide hybrid': 'nucleic acid'}

# Alignment: identities only, since the two are meant to be the same molecule, perhaps tagged or mutated
MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 5, -4, -12, -1
MAX_CELLS = 4_000_000
# Aligned residues with fewer identical than this are two different molecules
MIN_IDENTITY = 0.7
# ... and so are two that share less than this of the shorter one
MIN_OVERLAP = 0.5
# An offset is reported as a warning when the median difference is at least this (ppm) and larger than the
#  spread around it (the median absolute deviation, scaled to a standard deviation)
OFFSET_WARNING = {'H': 0.03, 'C': 0.3, 'N': 0.3}
MIN_FOR_OFFSET = 10
# Of the atoms compared, this share with exactly the same value looks like one data set deposited twice
IDENTICAL_WARNING = 0.5

SELECTION = {
    'type': 'object',
    'properties': {
        'entry_id': {'type': 'string', 'pattern': '^[0-9]{1,6}$'},
        'assigned_chem_shift_list_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,4}$', 'minimum': 1},
        'entity_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,3}$', 'minimum': 1},
        'entity_assembly_id': {'type': ['integer', 'string'], 'pattern': '^[0-9]{1,3}$', 'minimum': 1},
    },
    'required': ['entry_id'],
    'additionalProperties': False,
}


def align(first: list, second: list) -> list:
    """ The pairs of indexes of a global alignment of two lists of residue codes, in which overhanging
    ends cost nothing (Gotoh's algorithm). """

    n, m = len(first), len(second)
    if first == second:
        return [(i, i) for i in range(n)]
    if n * m > MAX_CELLS:
        raise RequestException('The two molecules are too long to align (%d and %d residues).' % (n, m))
    low = float('-inf')
    # best: ending in a pair; up: in a residue of first alone; left: of second alone. The steps, for the way back
    previous = [(0, low, low)] * (m + 1)
    trace = []
    top, end = 0, None
    for i in range(1, n + 1):
        row, steps = [(0, low, low)], [None]
        for j in range(1, m + 1):
            diagonal = previous[j - 1]
            state = max(range(3), key=lambda k: diagonal[k])
            pair = diagonal[state] + (MATCH if first[i - 1] == second[j - 1] else MISMATCH)
            opened, extended = previous[j][0] + GAP_OPEN, previous[j][1] + GAP_EXTEND
            up, up_from = (opened, 0) if opened >= extended else (extended, 1)
            opened, extended = row[j - 1][0] + GAP_OPEN, row[j - 1][2] + GAP_EXTEND
            left, left_from = (opened, 0) if opened >= extended else (extended, 2)
            row.append((pair, up, left))
            steps.append((state, up_from, left_from))
            if (i == n or j == m) and pair > top:
                top, end = pair, (i, j)
        trace.append(steps)
        previous = row
    if end is None:
        return []
    pairs, state, (i, j) = [], 0, end
    while i > 0 and j > 0:
        came_from = trace[i - 1][j][state]
        if state == 0:
            pairs.append((i - 1, j - 1))
            i, j = i - 1, j - 1
        elif state == 1:
            i -= 1
        else:
            j -= 1
        state = came_from
    return pairs[::-1]


# --------------------------------------------------------------------------------------------------------------
# Reading the two sides
# --------------------------------------------------------------------------------------------------------------

def _entities(cur, entries: list) -> dict:
    """ {entry_id: [the entities, with the residues of the polymers]} """

    cur.execute("""
SELECT "Entry_ID" AS entry_id, "ID" AS entity_id, "Name" AS name, "Polymer_type" AS polymer_type,
       "Nonpolymer_comp_ID" AS nonpolymer_comp_id
FROM macromolecules."Entity" WHERE "Entry_ID" = ANY(%(entries)s)
ORDER BY 1, web.convert_to_numeric("ID")""", {'entries': entries})
    found = defaultdict(list)
    for row in cur.fetchall():
        found[row['entry_id']].append(dict(row, residues=[]))
    cur.execute("""
SELECT "Entry_ID" AS entry_id, "Entity_ID" AS entity_id, web.convert_to_numeric("ID")::integer AS comp_index_id,
       upper("Comp_ID") AS comp_id, web.convert_to_numeric("Auth_seq_ID")::integer AS auth_seq_id
FROM macromolecules."Entity_comp_index" WHERE "Entry_ID" = ANY(%(entries)s)
ORDER BY 1, 2, 3""", {'entries': entries})
    by_key = {(entry, entity['entity_id']): entity for entry, entities in found.items() for entity in entities}
    for row in cur.fetchall():
        entity = by_key.get((row['entry_id'], row['entity_id']))
        if entity is not None and row['comp_id']:
            entity['residues'].append((row['comp_index_id'], row['comp_id'], row['auth_seq_id']))
    return found


def _shifts(cur, entries: list) -> dict:
    """ {(entry_id, entity_id, assembly_id, list_id): {(comp_index_id, atom_id): [(value, ambiguity), ...]}} """

    cur.execute("""
SELECT {entry} AS entry_id, {entity}::text AS entity_id, {assembly}::text AS assembly_id, {shift_list}::text AS list_id,
       {comp_index} AS comp_index_id, {atom} AS atom_id, {value} AS value, {ambiguity} AS ambiguity
FROM web.chem_shifts AS cs WHERE cs.database = 'macromolecules' AND {entry} = ANY(%(entries)s)""".format(
        entry=column('Entry_ID'), entity=column('Entity_ID'), assembly=column('Entity_assembly_ID'),
        shift_list=column('Assigned_chem_shift_list_ID'), comp_index=column('Comp_index_ID'), atom=column('Atom_ID'),
        value=column('Val'), ambiguity=column('Ambiguity_code')), {'entries': entries})
    found = defaultdict(lambda: defaultdict(list))
    for row in cur.fetchall():
        if row['value'] is not None:
            found[(row['entry_id'], row['entity_id'], row['assembly_id'] or '1', row['list_id'])][
                (row['comp_index_id'], row['atom_id'])].append((float(row['value']), row['ambiguity']))
    return found


def _candidates(selection: dict, name: str, entities: dict, shifts: dict) -> list:
    """ The (entity, assembly_id, list_id, shifts) of an entry that fit the selection, most shifts first. """

    entry_id = selection['entry_id']
    if entry_id not in entities:
        raise RequestException('%s: there is no macromolecule entry %s with molecules.' % (name, entry_id))
    polymers = {e['entity_id']: e for e in entities[entry_id] if e['polymer_type'] in KINDS and e['residues']}
    found = []
    for (entry, entity_id, assembly_id, list_id), atoms in shifts.items():
        if entry == entry_id and entity_id in polymers and all(
                str(selection.get(key, value)) == value for key, value in (
                    ('entity_id', entity_id), ('entity_assembly_id', assembly_id), ('assigned_chem_shift_list_id', list_id))):
            found.append((polymers[entity_id], assembly_id, list_id, atoms))
    if not found:
        raise RequestException('%s: entry %s has no assigned chemical shifts of a protein or nucleic acid%s. '
                               'get_entity_sequences and get_experimental_conditions list what it has.'
                               % (name, entry_id, ' with those IDs' if len(selection) > 1 else ''))
    return sorted(found, key=lambda c: (-len(c[3]), int(c[0]['entity_id']), int(c[1]), int(c[2])))


def _choose(first: list, second: list) -> tuple:
    """ The two candidates to compare: the pair of molecules most alike, then the most atoms in common.
    Returns (first, second, aligned pairs, identical residues). """

    alignments = {}
    best = None
    for one in first:
        for two in second:
            if one[3] is two[3] or KINDS[one[0]['polymer_type']] != KINDS[two[0]['polymer_type']]:
                continue
            key = one[0]['entity_id'], two[0]['entity_id']
            if key not in alignments:
                a, b = ([comp_id for _, comp_id, _ in side[0]['residues']] for side in (one, two))
                pairs = align(a, b)
                alignments[key] = pairs, sum(a[i] == b[j] for i, j in pairs)
            pairs, identical = alignments[key]
            shorter = min(len(side[0]['residues']) for side in (one, two))
            if identical < MIN_IDENTITY * len(pairs) or identical < MIN_OVERLAP * shorter:
                continue
            indexes = {one[0]['residues'][i][0]: two[0]['residues'][j][0] for i, j in pairs}
            shared = sum(1 for index, atom in one[3] if (indexes.get(index), atom) in two[3])
            score = (identical, shared)
            if best is None or score > best[0]:
                best = score, one, two, pairs, identical
    if best is None:
        raise RequestException('The two entries have no molecule in common with assigned shifts in both: no pair of '
                               'the same kind (protein or nucleic acid) is at least %d %% identical over its aligned '
                               'residues, and over half of the shorter one. find_related_entries finds entries of the '
                               'same molecule.' % (100 * MIN_IDENTITY))
    return best[1:]


# --------------------------------------------------------------------------------------------------------------
# compare_shifts
# --------------------------------------------------------------------------------------------------------------

def _round(value, digits: int = 4):
    return None if value is None else round(value, digits)


def _nucleus(atom: str) -> str:
    return atom[:1]


def _offsets(differences: dict) -> dict:
    """ Per atom name: how the differences are distributed, and whether they look like an offset. """

    found = {}
    for atom, values in differences.items():
        median = statistics.median(values)
        spread = 1.4826 * statistics.median(abs(v - median) for v in values)
        found[atom] = {'exact_median': median, 'atoms': len(values), 'median': _round(median), 'spread': _round(spread),
                       'rms': _round(math.sqrt(sum(v * v for v in values) / len(values))),
                       'largest': _round(max(values, key=abs)), 'identical_values': sum(v == 0 for v in values),
                       'looks_offset': len(values) >= MIN_FOR_OFFSET and abs(median) > spread
                       and abs(median) >= OFFSET_WARNING.get(_nucleus(atom), math.inf)}
    return found


def _conditions(cur, entries: list) -> dict:
    cur.execute(shift_list_conditions_sql('"Entry_ID" = ANY(%(entries)s)'), {'entries': entries})
    return {(row['entry_id'], row['list_id']): row for row in cur.fetchall()}


def _selected(atoms: dict, patterns: list) -> tuple:
    """ {comp_index_id: {atom: (value, ambiguity)}} of the atoms that match, and how many had conflicting values. """

    kept, conflicting = defaultdict(dict), 0
    for (index, atom), records in atoms.items():
        if any(fnmatchcase(atom, pattern) for pattern in patterns):
            if len({value for value, _ in records}) > 1:
                conflicting += 1
            else:
                kept[index][atom] = records[0]
    return kept, conflicting


def _compare(arguments: dict, first: tuple, second: tuple, pairs: list, patterns: list, proton: str, heavy: str) -> dict:
    """ The rows, and the statistics over them. """

    (values1, conflicting1), (values2, conflicting2) = (_selected(side[3], patterns) for side in (first, second))
    residues, substitutions, differences = [], [], defaultdict(list)
    only = {'reference': [], 'compared': []}
    for i, j in pairs:
        one, two = first[0]['residues'][i], second[0]['residues'][j]
        atoms1, atoms2 = values1.get(one[0], {}), values2.get(two[0], {})
        if one[1] != two[1]:
            substitutions.append({'reference_comp_index_id': one[0], 'reference_comp_id': one[1],
                                  'compared_comp_index_id': two[0], 'compared_comp_id': two[1]})
        delta = {atom: atoms2[atom][0] - atoms1[atom][0] for atom in atoms1 if atom in atoms2}
        for atom, value in delta.items():
            differences[atom].append(value)
        for name, mine, other in (('reference', atoms1, atoms2), ('compared', atoms2, atoms1)):
            if proton in mine and heavy in mine and not (proton in other and heavy in other):
                only[name].append(one[0] if name == 'reference' else two[0])
        if delta:
            residues.append((one, two, delta, atoms1, atoms2))

    offsets = _offsets(differences)
    order = {pattern: k for k, pattern in enumerate(patterns)}
    atoms = sorted(differences, key=lambda a: (min(k for p, k in order.items() if fnmatchcase(a, p)), a))
    weight = arguments['heavy_atom_weight']

    def combined(delta, remove):
        if proton not in delta or heavy not in delta:
            return None
        d_h, d_x = (delta[atom] - (offsets[atom]['exact_median'] if remove else 0) for atom in (proton, heavy))
        return math.sqrt((d_h ** 2 + (weight * d_x) ** 2) / 2)

    rows, csps, shift_rows = [], [], []
    for one, two, delta, atoms1, atoms2 in residues:
        csp, corrected = combined(delta, False), combined(delta, True)
        if csp is not None:
            csps.append((csp, corrected))
        rows.append([one[0], one[1], one[2], two[0], two[1], two[2], _round(csp), _round(corrected)]
                    + [_round(delta.get(atom)) for atom in atoms])
        shift_rows += [[one[0], two[0], atom, atoms1[atom][0], atoms2[atom][0], atoms1[atom][1], atoms2[atom][1]]
                       for atom in atoms if atom in delta]
    result = {
        'columns': ['reference_comp_index_id', 'reference_comp_id', 'reference_auth_seq_id', 'compared_comp_index_id',
                    'compared_comp_id', 'compared_auth_seq_id', 'csp', 'csp_offset_removed'] + ['d_' + a for a in atoms],
        'rows': rows,
        'csp_statistics': {name: {'residues': len(csps), 'mean': _round(statistics.mean(c[k] for c in csps)),
                                  'standard_deviation': _round(statistics.pstdev(c[k] for c in csps)),
                                  'median': _round(statistics.median(c[k] for c in csps)),
                                  'largest': _round(max(c[k] for c in csps))}
                           for k, name in enumerate(('csp', 'csp_offset_removed'))} if csps else None,
        'differences_by_atom': {atom: {k: v for k, v in offsets[atom].items() if k != 'exact_median'} for atom in atoms},
        'assigned_only_in_reference': only['reference'], 'assigned_only_in_compared': only['compared'],
        'conflicting_atoms': conflicting1 + conflicting2, 'substitutions': substitutions,
    }
    if arguments['include_shifts']:
        result['shifts'] = {'columns': ['reference_comp_index_id', 'compared_comp_index_id', 'atom_id', 'reference',
                                        'compared', 'reference_ambiguity_code', 'compared_ambiguity_code'],
                            'rows': shift_rows}
    return result


def _warnings(described: list, result: dict) -> list:
    """ What to know before reading the differences as an effect of binding (or of a mutation). """

    warnings = []
    by_atom = result['differences_by_atom']
    if not by_atom:
        return ['No atom asked for is assigned in both lists.']
    offset = ['%s %+.3f ppm' % (atom, found['median']) for atom, found in by_atom.items() if found['looks_offset']]
    if offset:
        warnings.append('Most atoms differ by about the same amount (median %s), which looks like a different '
                        'referencing, pH or temperature rather than a local effect: use csp_offset_removed.'
                        % ', '.join(offset))
    compared = sum(found['atoms'] for found in by_atom.values())
    same = sum(found['identical_values'] for found in by_atom.values())
    if compared >= MIN_FOR_OFFSET and same >= IDENTICAL_WARNING * compared:
        warnings.append('%d of the %d atoms compared have exactly the same value in both lists, so one of them was '
                        'probably copied from the other: small or no differences here are not a finding.'
                        % (same, compared))
    first, second = described
    for key, label, limit, unit in (('ph', 'pH', 0.3, ''), ('temperature_k', 'temperature', 2, ' K')):
        if first[key] is None or second[key] is None:
            warnings.append('The %s of %s is not given.' % (
                label, ' and '.join(side['entry_id'] for side in described if side[key] is None)))
        elif abs(float(second[key]) - float(first[key])) >= limit:
            warnings.append('The %s differs: %g%s and %g%s. Some of the differences come from that.'
                            % (label, float(first[key]), unit, float(second[key]), unit))
    if first['sample_state'] != second['sample_state']:
        warnings.append('The samples differ in kind: %s and %s.' % (first['sample_state'], second['sample_state']))
    for side in described:
        if any(copy.get('flagged') for copy in side['referencing'] or ()):
            warnings.append('PANAV finds shift list %d of entry %s probably mis-referenced.'
                            % (side['assigned_chem_shift_list_id'], side['entry_id']))
    if result['alignment']['identical_residues'] < result['alignment']['aligned_residues']:
        warnings.append('The sequences differ at %d aligned residues (alignment.substitutions): differences there and '
                        'nearby are of the sequence.' % len(result['alignment']['substitutions']))
    return warnings


@tool(
    name='compare_shifts',
    title='Chemical shift differences between two entries',
    description=(
        'Compares the assigned chemical shifts of one molecule in two entries (or two shift lists), residue by '
        'residue: chemical shift perturbations on binding, for a protein or for RNA/DNA; the effect of a mutation; or '
        'of the conditions. Give reference (such as the free form) and compared (such as the complex), each an '
        'entry_id, and optionally the shift list, entity and copy of it. The sequences are aligned, so tags, '
        'truncations and point mutations are fine and the numbering needn\'t agree. Differences are compared minus '
        'reference, in ppm, one column per atom; csp is the combined 1H,15N difference '
        'sqrt((dH² + (w·dN)²)/2), with w = 0.14 (heavy_atom_weight), and csp_offset_removed the same after taking '
        'the median difference of each nucleus out. Also gives what to check first: an offset between the '
        'lists (referencing, or pH and temperature), values that are identical (one data set deposited twice), '
        'the conditions of both, what else is in each entry, and the residues assigned in only one of the two, which '
        'on binding can be the ones that broaden. find_related_entries finds the entries of the same molecule.'),
    input_schema={
        'type': 'object',
        'properties': {
            'reference': dict(SELECTION, description='The entry to compare from, such as the free form.'),
            'compared': dict(SELECTION, description='The entry to compare to, such as the complex. It can be the same '
                                                    'entry, with another shift list.'),
            'atom_names': {'type': 'array', 'items': {'type': 'string', 'pattern': r'^[A-Za-z0-9\'"*]{1,8}$'},
                           'minItems': 1, 'maxItems': 40,
                           'description': 'Atoms to compare; * is a wildcard. Default: H, N, HA, CA, CB and C for a '
                                          'protein; the base and H1\'/C1\' atoms for a nucleic acid.'},
            'proton_atom': {'type': 'string', 'pattern': r'^[A-Za-z0-9\'"]{1,8}$', 'default': 'H',
                            'description': 'The proton of csp. For a base C-H, such as H6 with heavy_atom C6.'},
            'heavy_atom': {'type': 'string', 'pattern': r'^[A-Za-z0-9\'"]{1,8}$', 'default': 'N',
                           'description': 'The heavy atom of csp.'},
            'heavy_atom_weight': {'type': 'number', 'minimum': 0, 'maximum': 1, 'default': 0.14,
                                  'description': 'w, the weight of the heavy atom\'s difference in csp. 0.14 is for '
                                                 '15N; choose another for 13C.'},
            'include_shifts': {'type': 'boolean', 'default': False,
                               'description': 'Also give the two shifts behind each difference, and their ambiguity '
                                              'codes, as `shifts`.'},
        },
        'required': ['reference', 'compared'],
        'additionalProperties': False,
    })
def compare_shifts(arguments: dict) -> dict:
    if arguments['reference'] == arguments['compared'] and len(arguments['reference']) > 1:
        raise RequestException('reference and compared are the same shifts.')
    entries = list(dict.fromkeys(arguments[side]['entry_id'] for side in ('reference', 'compared')))
    with read_only_cursor() as cur:
        entities, shifts = _entities(cur, entries), _shifts(cur, entries)
        sides = [_candidates(arguments[side], side, entities, shifts) for side in ('reference', 'compared')]
        first, second, pairs, identical = _choose(*sides)
        conditions, kinds = _conditions(cur, entries), describe_lists(cur, entries)
        cur.execute("""SELECT "ID" AS entry_id, regexp_replace("Title", '\\s+', ' ', 'g') AS title
FROM macromolecules."Entry" WHERE "ID" = ANY(%(entries)s)""", {'entries': entries})
        titles = {row['entry_id']: row['title'] for row in cur.fetchall()}

        protein = KINDS[first[0]['polymer_type']] == 'protein'
        proton, heavy = arguments['proton_atom'].upper(), arguments['heavy_atom'].upper()
        if 'atom_names' in arguments:
            patterns = [name.upper() for name in arguments['atom_names']]
        else:
            patterns = list(PROTEIN_ATOMS if protein else NUCLEIC_ATOMS)
        patterns = list(dict.fromkeys(patterns + [proton, heavy]))
        keys = [(arguments[name]['entry_id'], side[2]) for name, side in (('reference', first), ('compared', second))]
        conditions, kinds = [conditions.get(key, {}) for key in keys], [kinds.get(key, {}) for key in keys]
        assessed = any(kind.get('referencing') for kind in kinds)

        result = _compare(arguments, first, second, pairs, patterns, proton, heavy)
        described = []
        for name, side, others, condition, kind in zip(('reference', 'compared'), (first, second), sides, conditions, kinds):
            entry_id = arguments[name]['entry_id']
            entity, assembly_id, list_id, _ = side
            described.append({
                'entry_id': entry_id, 'title': titles.get(entry_id), 'entity_id': int(entity['entity_id']),
                'entity_name': entity['name'], 'entity_assembly_id': int(assembly_id),
                'assigned_chem_shift_list_id': int(list_id), 'residues': len(entity['residues']),
                **{key: condition.get(key) for key in ('ph', 'ph_deposited', 'ph_scale', 'temperature_k',
                                                       'temperature_flag', 'field_strengths_mhz')},
                'sample_state': kind.get('sample_state'), 'referencing': kind.get('referencing'),
                'other_molecules_in_entry': [e['name'] or e['nonpolymer_comp_id'] for e in entities[entry_id]
                                             if e is not entity],
                'other_shifts_of_molecule': [
                    {'assigned_chem_shift_list_id': int(other[2]), 'entity_assembly_id': int(other[1]),
                     'shifts': len(other[3])} for other in others if other[0] is entity and other is not side]})
        result = {'reference': described[0], 'compared': described[1],
                  'alignment': {'aligned_residues': len(pairs), 'identical_residues': identical,
                                'substitutions': result.pop('substitutions')}, **result}
        result['warnings'] = _warnings(described, result)
        result['provenance'] = provenance(
            cur, 'compare_shifts', arguments,
            ['Entry', 'Entity', 'Entity_comp_index', 'web.chem_shifts'] + CONDITION_TABLES
            + ([REFERENCING] if assessed else []),
            counting_unit='one row per aligned residue with an atom assigned in both lists',
            notes=['Differences are compared minus reference, in ppm. csp = sqrt((d%s² + (%g · d%s)²)/2), for residues '
                   'with both; Williamson 2013 (Prog Nucl Magn Reson Spectrosc 73:1) gives about 0.14 as the weight of '
                   '15N, but other weights, and the sum without the factor 1/2, are in use too: state the one used.'
                   % (proton, arguments['heavy_atom_weight'], heavy),
                   'csp_offset_removed uses the differences minus the median difference of that atom over the molecule. '
                   'It is the better one when the two lists differ in referencing, and the wrong one when most '
                   'of the molecule changes on binding.',
                   'The molecules, copies and shift lists compared, where not given, are the pair of molecules most '
                   'alike, then the pair with the most assigned atoms in common; other_shifts_of_molecule lists the rest.',
                   'The alignment counts identities only, with free ends. Residue numbers are comp_index_id in each '
                   'entry; auth_seq_id is the author\'s number, where given.',
                   'Atoms with more than one value in a list are left out (conflicting_atoms). Differences of protons '
                   'or methyls without stereospecific assignments (ambiguity code 2 or 3) can come from the two being '
                   'swapped: include_shifts gives the codes.',
                   'A difference shows that the surroundings changed, not that the residue touches the partner. Many '
                   'entries don\'t list a bound ligand among their molecules, so read the titles too.',
                   PH_NOTE] + ([REFERENCING_NOTE] if assessed else []))
    return result
