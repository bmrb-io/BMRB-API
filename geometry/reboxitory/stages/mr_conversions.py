""" How the original restraint files (.mr) were converted: the records reboxitory.mr_convert leaves beside
the converted files, as tables. TODO.md: L; MR_CONVERSION.md.

The restraints themselves are in the tables of stages/restraints.py (source = 'mr_converted'). These two
say what was tried, what the parser had trouble with, and which restraints were left out because
the deposited models don't satisfy them. A release step rather than columns of restraint_lists, so
that converting files doesn't change what other entries' work caches hold.
"""

import json
import logging

import pyarrow as pa

from reboxitory.columns import B, F, I, LS, S
from reboxitory.stages import ReleaseStep

logger = logging.getLogger(__name__)

ENABLED = True

TABLES = {
    'mr_conversions': {
        'description': 'One row per original restraint file (.mr, in the format of the depositor\'s program) that was '
                       'converted for this database, or tried: those of the entries with no restraints in a '
                       'file of wwPDB\'s own conversion (nmr_data, nmr_restraints_v2). The restraints are in '
                       'distance_restraints, torsion_restraints and rdc_restraints, with source "mr_converted". '
                       'Converted automatically by wwpdb.utils.nmr, the parser behind wwPDB\'s OneDep, and not '
                       'curated: only restraints that the deposited models satisfy are kept '
                       '(mr_conversion_groups), and n_not_placed says how much the parser could not place.',
        'order': 'pdb_id',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('status', S, '"converted"; "partly": some groups of restraints were left out; "rejected": all were; '
                          '"none": no restraints found in the file, or its format was not recognised; "failed": '
                          'the parser crashed or ran out of time.'),
            ('message', S, 'For "none" and "failed": why.'),
            ('n_restraints', I, 'Restraints kept, of all kinds.'),
            ('n_left_out', I, 'Restraints converted but left out, because the models don\'t satisfy their group '
                              'or it could not be checked.'),
            ('n_chirality', I, 'Torsion-angle restraints left out because they are AMBER\'s automatic chirality '
                               'restraints, not data.'),
            ('n_not_placed', I, 'Restraints and atoms the parser reported it could not interpret or find in the '
                                'structure (messages, so one restraint can count twice). These are missing from '
                                'the tables.'),
            ('corrections', LS, 'Atom names changed after the parser, with how often.'),
            ('text_changed', B, 'The file could only be read with stray text between its restraints commented out.'),
            ('problems', LS, 'Examples of what the parser reported.'),
            ('parser_version', S, 'Version of wwpdb.utils.nmr.'),
            ('converted_at', S, 'When (UTC, ISO 8601).'),
        ],
    },
    'mr_conversion_groups': {
        'description': 'The check of the converted restraint files (mr_conversions) against the deposited models: one '
                       'row per restraint list and set of chains its restraints connect, kept or left out. '
                       'Restraints put on the wrong residues are far from satisfied, which is how they are told: a '
                       'group of distances is kept if placement is at least 0.7. Torsion angles say less about their '
                       'place: they are kept if fit is at least 0.9, or 0.7 where most distances within the chain '
                       'were kept, and neither they nor RDCs are where most were not. A '
                       'low fit in a group that was kept can mean wrong atom names, or restraints the models '
                       'don\'t follow. Join restraint_lists on pdb_id, kind and list_id.',
        'order': 'pdb_id, kind, list_id, chains',
        'columns': [
            ('pdb_id', S, 'PDB ID.'),
            ('kind', S, '"distance", "torsion" or "rdc".'),
            ('list_id', I, 'The restraint list (restraint_lists.list_id).'),
            ('constraint_type', S, 'Its type, as the parser judged it: "NOE", "hydrogen bond", ...'),
            ('data_file_name', S, 'The part of the original file it came from, if that is known.'),
            ('chains', LS, 'The label_asym_id of every chain the restraints connect.'),
            ('n_restraints', I, 'Restraints in the group.'),
            ('n_checked', I, 'Of those, the ones that could be compared with the models.'),
            ('fit', F, 'Mean share of the models in which a restraint is satisfied: distances (r^-6 sum over the '
                       'alternatives) within 0.5 Å of the upper bound, angles within 10 degrees of the range. '
                       'Null for RDCs, which are not checked by themselves.'),
            ('placement', F, 'For distances: the same share within 2 Å of the upper bound, of the restraints that '
                             'reach past the neighbouring residue if there are at least 5, else of all. Null for '
                             'the other kinds.'),
            ('kept', B, 'Whether the restraints are in the restraint tables.'),
            ('reason', S, 'Why not.'),
        ],
    },
}

# Kinds of problem in the parser's report that mean a restraint is missing or an atom wasn't found
_NOT_PLACED = ('unsupported_mr_data', 'atom_not_found', 'hydrogen_not_instantiated', 'sequence_mismatch',
               'insufficient_mr_data', 'inconsistent_mr_data')


def rows(records: list) -> dict:
    out = {name: [] for name in TABLES}
    for record in records:
        groups = record['groups']
        count = lambda kept: sum(group['n_restraints'] for group in groups if group['kept'] == kept)
        problems = record['problems']
        out['mr_conversions'].append({
            'pdb_id': record['pdb_id'], 'status': record['status'], 'message': record['message'],
            'n_restraints': count(True), 'n_left_out': count(False),
            'n_chirality': record['n_chirality'],
            'n_not_placed': sum(problems['counts'].get(kind, 0) for kind in _NOT_PLACED),
            'corrections': ['%s (%d)' % item for item in sorted(record['corrections'].items())],
            'text_changed': bool(groups) and bool(record['attempts'][-1]['changed']),
            'problems': problems['examples'], 'parser_version': record['key']['parser_version'],
            'converted_at': record['converted_at']})
        out['mr_conversion_groups'] += [
            {'pdb_id': record['pdb_id'], **{name: group[name] for name, _, _ in
                                            TABLES['mr_conversion_groups']['columns'][1:]}} for group in groups]
    return out


def run(context) -> None:
    """ context: stages.ReleaseContext. Only the records of entries whose converted file is what the
    restraint tables were made from, or that have no restraints at all (of wwPDB's file, only the row
    with a null kind). """

    from reboxitory.mr_convert import read_records

    con = context.con
    other = {pdb_id for pdb_id, in con.execute(
        "SELECT DISTINCT pdb_id FROM restraint_lists WHERE source <> 'mr_converted' AND kind IS NOT NULL").fetchall()}
    records = [record for record in read_records(context.settings.mr_converted)
               if record['pdb_id'] not in other and context.results.get(record['pdb_id'], {}).get('status') == 'ok']
    for name, data in rows(records).items():
        schema = pa.schema([pa.field(column, kind) for column, kind, _ in TABLES[name]['columns']])
        con.register('conversions_arrow', pa.Table.from_pylist(data, schema=schema))
        con.execute('CREATE TABLE %s AS SELECT * FROM conversions_arrow ORDER BY %s' % (name, TABLES[name]['order']))
        con.unregister('conversions_arrow')
    context.info['mr_conversions'] = {
        'files': len(records), 'parser_versions': sorted({record['key']['parser_version'] for record in records})}
    logger.info('mr_conversions: %d original restraint files', len(records))


STEP = ReleaseStep(name='mr_conversions', tables=TABLES, run=run, enabled=ENABLED)
