""" The structure geometry tools, answered by the Reboxitory service (bmrbapi.utils.reboxitory):
secondary structure, solvent exposure, aromatic rings and N-H...ring contacts computed from PDB
structures, for one structure or as statistics over a non-redundant set of the PDB.

They are registered (by bmrbapi.mcp.tools) only when Reboxitory is configured.
"""

import datetime
import re

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import TOOLS, tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.server import server_version
from bmrbapi.mcp.tools.entries import resolve_name
from bmrbapi.views.sql.db_links import PDB_LINKS
from bmrbapi.utils import reboxitory

TOOL_NAMES = ('get_structure_geometry', 'count_nh_pi_contacts', 'residue_exposure_stats', 'query_structure_geometry')

PDB_ID = {'type': 'string', 'pattern': '^[0-9][A-Za-z0-9]{3}$', 'description': 'A PDB ID, such as "1UBQ".'}
RESIDUE_CODES = {'type': 'array', 'minItems': 1, 'maxItems': 30, 'items': {'type': 'string', 'pattern': '^[A-Za-z0-9]{1,5}$'}}
DSSP_CODES = {'type': 'array', 'minItems': 1, 'items': {'type': 'string', 'enum': ['H', 'G', 'I', 'P', 'E', 'B', 'T', 'S', '-']},
              'description': 'DSSP codes: H alpha helix, G 3-10, I pi, P polyproline II, E strand, B bridge, T turn, '
                             'S bend, - none.'}
RING_NAMES = ['PHE', 'TYR', 'TRP5', 'TRP6', 'HIS']
MATCH_TYPES = {'type': 'array', 'minItems': 1, 'uniqueItems': True, 'default': ['exact'],
               'items': {'type': 'string', 'enum': ['exact', 'author']},
               'description': 'Which BMRB-PDB links to follow: "exact" (the structure was deposited with the BMRB '
                              'entry; the default), "author" (named by its depositors, such as a crystal structure '
                              'of the same protein).'}

SCOPE_PROPERTIES = {
    'set_name': {'type': ['string', 'null'], 'default': 'pisces',
                 'description': 'Count only the chains of this set. "pisces" is a non-redundant set of high '
                                'resolution X-ray chains (<=25% sequence identity, <=2.0 Å). "cluster95" and '
                                '"cluster30" are one representative chain per RCSB sequence cluster at 95% or 30% '
                                'identity (X-ray first, then EM, then NMR, then best resolution, then most modelled '
                                'residues); unlike pisces they include NMR and EM structures. "bmrb" is the chains of '
                                'PDB structures linked to BMRB entries (redundant: many entries per protein); '
                                'bmrb_match_types chooses which links. null counts every processed chain, redundant '
                                'ones included.'},
    'max_resolution': {'type': 'number', 'minimum': 0, 'description': 'Only entries at this resolution (Å) or better.'},
    'methods': {'type': 'array', 'minItems': 1, 'maxItems': 5, 'items': {'type': 'string', 'maxLength': 40},
                'description': 'Only entries whose method contains one of these, such as "X-RAY" or "NMR".'},
    'pdb_ids': {'type': 'array', 'minItems': 1, 'maxItems': 2000, 'items': PDB_ID, 'description': 'Only these entries.'},
    'bmrb_match_types': dict(MATCH_TYPES, description='For set_name "bmrb": only chains of the PDB molecules that a '
                                                      'BMRB entity maps to through these kinds of link. ' +
                                                      MATCH_TYPES['description']),
}

METHOD_NOTES = [
    'Computed by Reboxitory from wwPDB mmCIF files: model 1 unless a table has a model column (ring_protons, '
    'sidechains, protonation, proton_terms and the ensemble tables cover every model), first alternate '
    'conformation. Solvent accessibility, secondary structure, rings and shift terms are of the polymer chains '
    'only (ligands, ions and water left out); interactions, metal_coordination and covalent_links do include '
    'them.',
    'Hydrogens come from Reduce (-NUClear -FLIP: nuclear positions; Asn/Gln/His flipped where Reduce chose to, '
    'recorded in residues.reduce_flipped and reduce_flip_category), not from the files; PDB/IUPAC names. '
    'A nitrogen bonded to a carbon of another residue (a cyclic or lasso peptide\'s first N, a Lys NZ in an '
    'isopeptide, an N-glycosylated Asn) keeps one hydrogen, in the plane of its two bonds (Reduce gives it '
    'those of an unbonded N).',
    'Solvent accessibility: FreeSASA, 1.4 Å probe, heavy atoms; relative values use the Tien et al. (2013) maxima. '
    'The "assembly" values include the other chains of the biological assembly. Secondary structure: DSSP 4.',
]


def _iso_now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')


def _provenance(tool_name: str, arguments: dict, release: dict, tables: list, counting_unit: str,
                notes: list = ()) -> dict:
    """ The provenance block, as the other tools give it, with Reboxitory's release as the snapshot. """

    return {
        'source': 'Reboxitory: geometry computed from PDB structures (wwPDB archive), served by BMRB',
        'tool': tool_name,
        'arguments': arguments,
        'snapshot': {'database': 'reboxitory', 'release_id': release.get('release_id'),
                     'built_at': release.get('built_at'), 'pipeline_version': release.get('pipeline_version'),
                     'sets': release.get('sets'), 'queried_at': _iso_now()},
        'tables': tables,
        'counting_unit': counting_unit,
        'notes': list(notes) + METHOD_NOTES,
        'server_version': server_version(),
    }


def _call(method: str, path: str, json: dict = None, params=None) -> dict:
    """ Calls Reboxitory. An outage is reported to the model as a tool error it can explain, rather than
    as a failure of BMRB's own (which would e-mail the admins on every call). The /tools endpoints give
    it status 503. """

    try:
        return reboxitory.call(method, path, json=json, params=params)
    except reboxitory.ReboxitoryUnavailable as error:
        raise RequestException(error.message, status_code=503)


def _scope(arguments: dict) -> dict:
    """ The scope of a statistics request. bmrb_match_types only means something for the "bmrb" set. """

    scope = {k: arguments[k] for k in SCOPE_PROPERTIES if k in arguments}
    if scope.get('set_name') != 'bmrb':
        scope.pop('bmrb_match_types', None)
    return scope


def _columnar(rows: list[dict]) -> dict:
    """ Rows of dicts as columns + rows, which takes far fewer tokens. """

    columns = list(rows[0]) if rows else []
    return {'columns': columns, 'rows': [[row.get(c) for c in columns] for row in rows], 'count': len(rows)}


# --------------------------------------------------------------------------------------------------------------
# get_structure_geometry
# --------------------------------------------------------------------------------------------------------------

def _linked_pdb_ids(entry_id: str, match_types: list, limit: int) -> list[dict]:
    """ PDB structures linked to a BMRB entry by these kinds of link (exact, author): deposited
    with it first, then named by its depositors. """

    with read_only_cursor() as cur:
        cur.execute("""
WITH links AS ({links})
SELECT pdb_id, array_agg(DISTINCT match_type ORDER BY match_type) AS match_types
FROM links WHERE entry_id = %(entry)s AND match_type = ANY(%(types)s)
GROUP BY pdb_id ORDER BY bool_or(match_type = 'exact') DESC, pdb_id LIMIT %(limit)s""".format(links=PDB_LINKS),
                    {'entry': entry_id, 'types': list(match_types), 'limit': limit})
        return cur.fetchall()


def get_structure_geometry(arguments: dict) -> dict:
    if ('pdb_id' in arguments) == ('entry_id' in arguments):
        raise RequestException('Give either pdb_id or entry_id.')

    links = None
    if 'entry_id' in arguments:
        links = _linked_pdb_ids(arguments['entry_id'], arguments['match_types'], arguments['max_structures'])
        if not links:
            raise RequestException('BMRB entry %s has no PDB structure linked to it by %s links. Add "author" to '
                                   'match_types for structures named by the depositors; get_pdb_links also finds '
                                   'structures by sequence similarity.'
                                   % (arguments['entry_id'], ' or '.join(arguments['match_types'])))
        pdb_ids = [link['pdb_id'] for link in links]
    else:
        pdb_ids = [arguments['pdb_id'].upper()]

    params = [('include', table) for table in arguments['include']] + \
             [('max_h_centroid', arguments['max_h_centroid'])]
    if 'chain' in arguments:
        params.append(('chain', arguments['chain']))

    structures, not_available, release = [], [], {}
    for pdb_id in pdb_ids:
        try:
            body = _call('GET', '/v1/entries/%s' % pdb_id, params=params)
        except RequestException as error:
            if error.status_code != 404:
                raise
            not_available.append({'pdb_id': pdb_id, 'reason': str(error.message)})
            continue
        release = body.pop('release', release)
        structure = {'pdb_id': pdb_id, 'entry': body['entry'], 'chains': body['chains']}
        for table in arguments['include']:
            structure[table] = _columnar(body.get(table, []))
        structures.append(structure)

    result = {'structures': structures, 'not_available': not_available}
    if links is not None:
        result['bmrb_entry_id'] = arguments['entry_id']
        result['pdb_links'] = links
    if not release and not_available:
        release = _call('GET', '/v1/status')['release']
    result['provenance'] = _provenance(
        'get_structure_geometry', arguments, release, ['entries', 'chains'] + list(arguments['include']),
        counting_unit='one row per residue, ring, N-H, or N-H/ring pair of each structure',
        notes=['Contacts are N-H/aromatic ring pairs with H within max_h_centroid of the ring centroid, measured in '
               'the biological assembly; apply hydrogen bond criteria to the measures (d_hm, angle_nhm, theta).',
               'Reboxitory holds the structures of its sets (see the release snapshot); others are not_available.'])
    return result


# --------------------------------------------------------------------------------------------------------------
# count_nh_pi_contacts
# --------------------------------------------------------------------------------------------------------------

NH_PI_GROUPS = ['donor_comp_id', 'donor_kind', 'donor_atom', 'donor_dssp', 'method', 'ring_name', 'ring_comp_id',
                'ring_dssp', 'interchain', 'seq_sep']


def count_nh_pi_contacts(arguments: dict) -> dict:
    body = {
        'scope': _scope(arguments),
        'criteria': {k: arguments[k] for k in ('max_h_centroid', 'min_nhm_angle', 'max_theta', 'max_offset',
                                               'min_abs_seq_sep', 'include_interchain') if k in arguments},
        **{k: arguments[k] for k in ('donor_kinds', 'donor_residues', 'donor_dssp', 'exclude_ambiguous', 'ring_names',
                                     'ring_dssp', 'group_by', 'limit') if k in arguments},
    }
    response = _call('POST', '/v1/stats/nh-pi', json=body)
    release = response.pop('release', {})
    response['provenance'] = _provenance(
        'count_nh_pi_contacts', arguments, release, ['donors', 'contacts', 'chain_sets', 'entries'],
        counting_unit=response.pop('counting_unit'),
        notes=['N-H are counted in the chains of the set; the ring can be in any chain of the biological assembly '
               'unless include_interchain is false.',
               'Ambiguous donors (His ring N-H, Lys NH3+, Asn/Gln side chain amides) are left out unless '
               'exclude_ambiguous is false. Asn/Gln/His flips are not corrected.'])
    return response


# --------------------------------------------------------------------------------------------------------------
# residue_exposure_stats
# --------------------------------------------------------------------------------------------------------------

def residue_exposure_stats(arguments: dict) -> dict:
    body = {'scope': _scope(arguments),
            **{k: arguments[k] for k in ('residues', 'basis', 'exposed_threshold', 'complete_only', 'dssp', 'group_by',
                                         'histogram') if k in arguments}}
    response = _call('POST', '/v1/stats/exposure', json=body)
    release = response.pop('release', {})
    response['provenance'] = _provenance(
        'residue_exposure_stats', arguments, release, ['residues', 'chain_sets', 'entries'],
        counting_unit=response.pop('counting_unit'))
    return response


# --------------------------------------------------------------------------------------------------------------
# query_structure_geometry
# --------------------------------------------------------------------------------------------------------------

# The end of a sentence in a table's description: not the full stops of "e.g." or "et al. (2005)"
SENTENCE_END = re.compile(r'(?<=[a-z0-9)\]"%])(?<!e\.g)(?<!i\.e)(?<!et al)[.:;]\s+(?=[A-Z])|\n')
SUMMARY_LENGTH = 240


def _summary(description: str) -> str:
    """ The first sentence of a table's description, cut if it is a long one. """

    sentence = SENTENCE_END.split(description.strip(), maxsplit=1)[0]
    return sentence if len(sentence) <= SUMMARY_LENGTH else sentence[:SUMMARY_LENGTH].rsplit(' ', 1)[0] + ' ...'


def _describe_tables(arguments: dict) -> dict:
    """ Every table in brief, or the tables asked for in full. (In full, all of them are some 170,000
    characters, more than many clients pass on to the model.) """

    response = _call('GET', '/v1/tables')
    release = response.pop('release', {})
    described = response['tables']
    if 'tables' in arguments:
        names = list(dict.fromkeys(resolve_name(name, list(described), 'table') for name in arguments['tables']))
        response['tables'] = {name: described[name] for name in names}
        unit = 'one entry per table asked for'
    else:
        response['tables'] = {name: {'summary': _summary(table['description']), 'rows': table.get('rows'),
                                     'columns': ', '.join(column['name'] for column in table['columns'])}
                              for name, table in described.items()}
        response['next'] = ('These are summaries. Before writing SQL, call again with tables set to the names of '
                            'those you will use, for their full descriptions (what a row is, what is left out, which '
                            'rows to combine or filter) and the meaning and unit of every column.')
        unit = 'one entry per table'
    response['provenance'] = _provenance('query_structure_geometry', arguments, release, list(response['tables']),
                                         counting_unit=unit)
    return response


def query_structure_geometry(arguments: dict) -> dict:
    if 'sql' in arguments and 'tables' in arguments:
        raise RequestException('Give either sql, to run a query, or tables, to have them described.')
    if 'sql' not in arguments:
        return _describe_tables(arguments)
    response = _call('POST', '/v1/sql', json={'sql': arguments['sql'], 'max_rows': arguments['max_rows']})
    release = response.pop('release', {})
    response['provenance'] = _provenance('query_structure_geometry', arguments, release,
                                         response.pop('tables', []), counting_unit='as defined by the query')
    return response


# --------------------------------------------------------------------------------------------------------------
# Registration
# --------------------------------------------------------------------------------------------------------------

def register() -> None:
    """ Registers the tools (once). """

    if TOOL_NAMES[0] in TOOLS:
        return

    tool(
        name='get_structure_geometry',
        title='Geometry of a PDB structure',
        description=(
            'Returns what was computed for a PDB structure: per residue, the DSSP secondary structure, phi/psi and '
            'solvent accessibility (absolute and relative, in the chain alone and in the biological assembly); its '
            'aromatic rings (centroid, normal); its N-H (backbone and side chain, with built hydrogens); and '
            'N-H/aromatic ring contacts with distances and angles. Give a pdb_id, or a BMRB entry_id to use the '
            'structures linked to the entry: by default only those deposited with it (match_types). Residues are '
            'identified by '
            'label_asym_id/label_seq_id and by author chain and number (auth_asym_id/auth_seq_id); match BMRB '
            'residues through the sequence. Only structures in the service\'s sets are available, such as the '
            'PISCES non-redundant set; others come back under not_available. Tables come as columns and rows.'),
        input_schema={
            'type': 'object',
            'properties': {
                'pdb_id': PDB_ID,
                'entry_id': {'type': 'string', 'pattern': '^[0-9]{1,6}$', 'description': 'A BMRB entry ID.'},
                'max_structures': {'type': 'integer', 'minimum': 1, 'maximum': 5, 'default': 3,
                                   'description': 'With entry_id: at most this many linked structures.'},
                'match_types': dict(MATCH_TYPES, description='With entry_id: ' + MATCH_TYPES['description']),
                'include': {'type': 'array', 'minItems': 1, 'default': ['residues', 'rings', 'contacts'],
                            'items': {'type': 'string', 'enum': ['residues', 'rings', 'donors', 'contacts']}},
                'chain': {'type': 'string', 'pattern': '^[A-Za-z0-9]{1,4}$', 'description': 'Only this author chain.'},
                'max_h_centroid': {'type': 'number', 'minimum': 0.5, 'maximum': 6, 'default': 4.0,
                                   'description': 'Contacts: only those with H this close to the ring centroid (Å).'},
            },
            'additionalProperties': False,
        })(get_structure_geometry)

    tool(
        name='count_nh_pi_contacts',
        title='N-H...pi hydrogen bonds across the PDB',
        description=(
            'Counts N-H groups that donate a hydrogen bond to the face of an aromatic ring (Phe, Tyr, His, Trp as '
            'TRP5 and TRP6), over a non-redundant set of PDB chains, under criteria you can change: H to ring '
            'centroid distance, N-H...centroid angle, and theta (angle between centroid->H and the ring normal; 0 = '
            'H over the ring center). Returns totals (N-H considered, N-H with a contact, the fraction) and counts '
            'grouped by donor or ring properties. Defaults: backbone amide N-H, H-centroid <= 3.0 Å, N-H...centroid '
            '>= 120°, theta <= 40°. When grouping only by donor properties, each group has its own denominator.'),
        input_schema={
            'type': 'object',
            'properties': {
                **SCOPE_PROPERTIES,
                'donor_kinds': {'type': 'array', 'minItems': 1, 'default': ['backbone'],
                                'items': {'type': 'string', 'enum': ['backbone', 'sidechain']}},
                'donor_residues': dict(RESIDUE_CODES, description='Only N-H of these residue types.'),
                'donor_dssp': dict(DSSP_CODES),
                'exclude_ambiguous': {'type': 'boolean', 'default': True,
                                      'description': 'Leave out His ring N-H, Lys NH3+ and Asn/Gln side chain amides, '
                                                     'whose H positions are uncertain.'},
                'ring_names': {'type': 'array', 'minItems': 1, 'default': RING_NAMES,
                               'items': {'type': 'string', 'enum': RING_NAMES}},
                'ring_dssp': dict(DSSP_CODES),
                'max_h_centroid': {'type': 'number', 'minimum': 0.5, 'maximum': 6, 'default': 3.0},
                'min_nhm_angle': {'type': 'number', 'minimum': 0, 'maximum': 180, 'default': 120},
                'max_theta': {'type': 'number', 'minimum': 0, 'maximum': 90, 'default': 40},
                'max_offset': {'type': 'number', 'minimum': 0,
                               'description': 'Largest in-plane distance from the centroid to the point under H, Å.'},
                'min_abs_seq_sep': {'type': 'integer', 'minimum': 0, 'default': 0,
                                    'description': 'Leave out pairs fewer than this many residues apart in a chain.'},
                'include_interchain': {'type': 'boolean', 'default': True},
                'group_by': {'type': 'array', 'maxItems': 4, 'default': [],
                             'items': {'type': 'string', 'enum': NH_PI_GROUPS},
                             'description': 'seq_sep groups ring residue minus donor residue (-5..+5, then <-5, >+5, '
                                            'interchain).'},
                'limit': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 500},
            },
            'additionalProperties': False,
        })(count_nh_pi_contacts)

    tool(
        name='residue_exposure_stats',
        title='Solvent exposure of residue types across the PDB',
        description=(
            'How often residues of given types are on the protein surface, over a non-redundant set of PDB chains: '
            'counts of residues and of exposed residues (relative solvent accessibility at or above a threshold, '
            'default 0.25), the fraction exposed, mean and median relative accessibility, and optionally a '
            'histogram. Accessibility is measured in the biological assembly by default (basis "chain" for the '
            'chain alone). Defaults to the aromatic residues PHE, TYR, TRP, HIS, grouped by residue type.'),
        input_schema={
            'type': 'object',
            'properties': {
                **SCOPE_PROPERTIES,
                'residues': dict(RESIDUE_CODES, default=['PHE', 'TYR', 'TRP', 'HIS']),
                'basis': {'type': 'string', 'enum': ['assembly', 'chain'], 'default': 'assembly'},
                'exposed_threshold': {'type': 'number', 'minimum': 0, 'maximum': 2, 'default': 0.25},
                'complete_only': {'type': 'boolean', 'default': True,
                                  'description': 'Only residues with every heavy atom modeled.'},
                'dssp': dict(DSSP_CODES),
                'group_by': {'type': 'array', 'maxItems': 3, 'default': ['comp_id'],
                             'items': {'type': 'string', 'enum': ['comp_id', 'dssp', 'method']}},
                'histogram': {'type': 'boolean', 'default': False,
                              'description': 'Add the distribution of relative accessibility in bins of 0.1.'},
            },
            'additionalProperties': False,
        })(residue_exposure_stats)

    tool(
        name='query_structure_geometry',
        title='SQL over PDB structure geometry',
        description=(
            'Runs one read-only SQL SELECT (DuckDB dialect) over structure geometry computed from the PDB, joined to '
            'BMRB\'s chemical shifts, for questions the other structure tools don\'t cover. Three steps: call it '
            'without arguments for the list of tables, with their columns; with tables for the full description of '
            'the ones you need; then with sql. Aggregate in SQL rather than fetching rows.\n\n'
            'What there is (main tables):\n'
            '- Structures: `entries`, `chains`, `residues` (DSSP, phi/psi, solvent accessibility), `rings`.\n'
            '- Which chains to count: `chain_sets` ("pisces", "cluster95", "cluster30", "bmrb"; join on pdb_id and '
            'auth_asym_id) and `entity_clusters`, for counting proteins rather than PDB entries.\n'
            '- Interactions: `interactions` (H-bonds, salt bridges, metals, disulfides, X-H...pi, C-H...pi, '
            'cation-pi; protein-protein rows are listed from both sides, so use WHERE NOT mirror to count each '
            'once), `contacts` (N-H to ring), `metal_coordination`, `covalent_links`.\n'
            '- RNA and DNA, in every model: `nucleic_chains`, `base_stacking` (bases with other bases, aromatic side '
            'chains and Arg), `nucleic_hbonds` (base pairs, protein-RNA/DNA hydrogen bonds). `chains`, `residues` '
            'and `rings` have the protein chains only.\n'
            '- Side chains: `groups` (exposure and nearest neighbours of each functional group), `sidechains` (chi '
            'angles, rotamers), `protonation`.\n'
            '- BMRB shifts: `bmrb_shifts`, `bmrb_shifts_mapped` (with PDB residue keys, ready to join), '
            '`bmrb_shift_lists` (conditions), `bmrb_shift_referencing` (PANAV offsets), `shift_random_coil` '
            '(secondary shifts; filter on is_default or source), `shift_statistics`, `shift_pairs` (geminal protons, '
            'Val/Leu methyls, ring sides), `rci_residues`, `bmrb_order_parameters` (measured S²). These are of '
            'proteins; RNA and DNA shifts are in `bmrb_nucleic_shifts` and `bmrb_nucleic_shifts_mapped`.\n'
            '- Shift terms per proton: `proton_shift_terms` (ring-current and electric-field shifts in ppm; filter on '
            'calibration or is_default), `proton_terms` (the factors behind them).\n'
            '- NMR ensembles: `ensemble_residues`, `bond_order` (S² across the models, not measured), '
            '`structure_pairs` (RMSD of NMR against X-ray, EM and other NMR structures).\n'
            '- NMR restraints, measured in every model: `distance_restraints`, `torsion_restraints`, '
            '`rdc_restraints`, `restraint_lists`. One restraint can have several rows, to be combined. '
            'Hydrogen bond restraints are best found by their atoms, not the list\'s label: see the description of '
            '`distance_restraints`. Where source is "mr_converted", they were converted automatically and only '
            'those that fit the models were kept: `mr_conversions`.\n\n'
            'Stored cutoffs are loose: apply your own criteria in WHERE, and state them. `release_info` (key, value) '
            'says how the release was built.'),
        input_schema={
            'type': 'object',
            'properties': {
                'sql': {'type': 'string', 'minLength': 1, 'maxLength': 20000, 'description': 'One SELECT statement.'},
                'tables': {'type': 'array', 'minItems': 1, 'maxItems': 10,
                           'items': {'type': 'string', 'pattern': '^[A-Za-z][A-Za-z0-9_]{0,79}$'},
                           'description': 'Instead of sql: tables to describe in full.'},
                'max_rows': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 200},
            },
            'additionalProperties': False,
        })(query_structure_geometry)
