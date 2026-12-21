""" The structure geometry tools, answered by the Reboxitory service (bmrbapi.utils.reboxitory):
secondary structure, solvent exposure, aromatic rings and N-H...ring contacts computed from PDB
structures, for one structure or as statistics over a non-redundant set of the PDB.

They are registered (by bmrbapi.mcp.tools) only when Reboxitory is configured.
"""

import datetime

from bmrbapi.exceptions import RequestException
from bmrbapi.mcp import TOOLS, tool
from bmrbapi.mcp.database import read_only_cursor
from bmrbapi.mcp.server import server_version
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

def query_structure_geometry(arguments: dict) -> dict:
    if 'sql' not in arguments:
        response = _call('GET', '/v1/tables')
        release = response.pop('release', {})
        response['provenance'] = _provenance('query_structure_geometry', arguments, release, list(response['tables']),
                                             counting_unit='one entry per table')
        return response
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
            'Runs one read-only SQL SELECT (DuckDB dialect) over the tables the other structure geometry tools '
            'use, for questions they don\'t cover. Call it without sql first to get every table and column '
            'explained. Aggregate in SQL rather than fetching rows. `release_info` (key, value; values other than '
            'text are JSON) says how the release was built: tool versions, parameters, sets and row counts.\n\n'
            'Structures, and their links to BMRB:\n'
            '- `entries`, `chains`, `residues` (dssp, phi, psi, sasa/rsa in chain and assembly), `rings` '
            '(centroid, normal), `donors` (N and H coordinates).\n'
            '- `chain_sets`: which chains are in the non-redundant sets "pisces", "cluster95" and "cluster30", and '
            'in "bmrb", the redundant set of chains linked to BMRB entries; join on pdb_id and auth_asym_id.\n'
            '- `entity_clusters`: the RCSB sequence cluster of each protein entity at each identity level, for '
            'counting proteins rather than PDB entries.\n'
            '- `contacts`: N-H/ring pairs with H within 6 Å of the ring centroid (d_hm, d_nm, height, offset, '
            'theta, angle_nhm, angle_nh_normal, interchain, seq_sep).\n'
            '- `ring_protons`: every aromatic C-H proton of every model, with Haigh-Mallion ring-current factors '
            'g_<ring>_<chain|assembly> summed by ring type, for computing ring-current shifts.\n'
            '- `bmrb_links` (BMRB entry to PDB entry, match_type exact or author), `bmrb_entity_map` (BMRB entity '
            'to PDB entity by sequence alignment: identity, bmrb_coverage, pdb_coverage, best) and '
            '`bmrb_residue_map` (BMRB comp_index_id to PDB label_seq_id, joined to the other tables through '
            'chains.entity_id).\n\n'
            'Interactions (model 1, in the chain\'s assembly):\n'
            '- `interactions`: one row per H-bond, salt bridge, metal coordination, covalent bond, X-H...pi, '
            'C-H...pi to amide/carboxylate/guanidinium planes (ch_pi; Brandl et al. 2001 criteria in the table '
            'description) and cation-pi, with its geometry and ambiguity flags. Protein-protein rows are listed '
            'from both sides, so filter on side a, or WHERE NOT mirror to count each once; stored cutoffs are '
            'loose, so apply your own.\n'
            '- `covalent_links`: the links the file records (disulfides, metal sites, glycosylation).\n'
            '- `metal_coordination`: each metal and every atom near it, so a coordination number is a GROUP BY at '
            'your cutoff.\n\n'
            'Side chains:\n'
            '- `groups` (model 1): each side-chain functional group (methyls, hydroxyls, thiols, amides, amines, '
            'guanidinium, carboxylates, imidazole, indole N-H) with its solvent accessibility and nearest '
            'hydrogens and heavy atoms of other residues.\n'
            '- `sidechains`: chi1-chi5 per residue and model, p/t/m rotamer bins.\n'
            '- `protonation`: each titratable group\'s deposited and Reduce hydrogens and state, His HID/HIE/HIP, '
            'per model.\n\n'
            'BMRB shifts (every assigned shift of every BMRB protein entry, linked to a PDB entry or not):\n'
            '- `bmrb_shifts`, `bmrb_sequences`, and the view `bmrb_shifts_mapped` (each shift with its PDB '
            'residue key, ready to join to the geometry tables).\n'
            '- `bmrb_shift_lists`: pH as the H2O equivalent (pH* readings in D2O, labelled so or in a D2O-only '
            'sample, converted by Krężel & Bal 2004, 0.929 pH* + 0.42; pD first taken to pH* by Glasoe & Long '
            '1960, pD - 0.40), with the deposited value, its label, ph_scale and the samples\' solvents; '
            'temperature in K, pressure, ionic strength, field strengths. `ph_conversions` has the constants and '
            'citations.\n'
            '- `bmrb_shift_referencing`: PANAV\'s reference offsets for C, CA, CB and N per list and copy, deviant '
            'and suspicious assignments, and a flag; the shifts themselves are as deposited.\n'
            '- `bmrb_order_parameters`: measured order parameters, model-free S², tau and Rex as deposited, with '
            'the bond_order vector each stands for; the view `bmrb_order_parameters_mapped` adds the PDB residue '
            'key.\n'
            '- `rci_residues`: the Random Coil Index of every BMRB protein shift list, per residue and copy (rci, '
            'and the S², NMR RMSD and MD RMSD it predicts; Berjanskii & Wishart 2005, their program; non-standard '
            'residues left out); `rci_lists` says whether RCI ran on each list.\n'
            '- `shift_random_coil`: each backbone shift minus its corrected random-coil value, one row per source '
            '(filter on is_default or source). The sources: `random_coil_shifts` and `random_coil_corrections` '
            '(Kjaergaard & Poulsen 2011, the default; Schwarzinger et al. 2000/2001 in 8 M urea; POTENCI\'s own '
            'tables, for reference), and `potenci_lists` and `potenci_random_coil` (POTENCI, Nielsen & Mulder '
            '2018, run on each shift list\'s sequence at its temperature, pH and ionic strength).\n'
            '- `shift_statistics`: by residue, atom and DSSP class.\n'
            '- `shift_pairs`, with the atom pairs it compares in `shift_pair_atoms`: geminal protons, Val/Leu '
            'methyls, the two sides of Phe/Tyr rings, with their difference.\n\n'
            'Ensembles (entries with several models):\n'
            '- `ensemble_residues`: per residue, dihedral order parameters s_phi/s_psi, in_core, RMSF of CA, '
            'backbone and side chain after superposition.\n'
            '- `bond_order`: S² of N-H, CA-HA, CA-CB and methyl axes across the models (the spread of the '
            'deposited models, not a measured order parameter); s2 over every pair of models, s2_distinct without '
            'each model paired with itself.\n'
            '- `backbone`: N, CA, C coordinates per residue and model.\n'
            '- `structure_pairs`: each NMR chain against the best-resolution X-ray/EM entry of its 95 % sequence '
            'cluster, any entry sharing a BMRB entry, and every other NMR entry (nmr_b, each pair once): aligned '
            'residues, CA and backbone RMSD, full and core, model 1 on model 1 and mean/min/max over every pair of '
            'models; n_partners_method counts all partners.\n\n'
            'Shift terms:\n'
            '- `proton_terms`: every hydrogen of every model, with ring-current factors g_<ring>_<chain|assembly>, '
            'the electric field along the X-H bond from ff14SB charges, and the nearest oxygen acceptor. The '
            'proton\'s own residue is left out of these and stored apart (g_<ring>_own, e_bond_own). DNA/RNA '
            'bases are in g_<base ring>_assembly; flat conjugated ligand rings perceived from coordinates in '
            'g_ligand5/6_assembly, flagged by n_ligand_rings and d_nearest_ligand_ring; porphyrins (hemes) in '
            'g_porphyrin_assembly (macrocycle) and g_pyrrole_assembly.\n'
            '- `ring_current_calibrations`: case1995 (the default), shiftx2003, christensen2010: intensity per '
            'ring type and B, each with its citation and how it was checked.\n'
            '- `electric_field_calibrations`: A for E and b_sq for E^2 per bond: case1995 C-H, the default for '
            'C-H; buckingham1960, an estimate for any X-H bond, the default for N-H, O-H, S-H; musher1962 C-H.\n'
            '- The view `proton_shift_terms`: ring-current shifts in ppm under every ring-current calibration, '
            'and the field shift under the default set for the bond; positive downfield; filter on calibration or '
            'is_default. delta_rc_own and delta_el_own (the own residue), delta_rc_nucleic (Case 1995 base '
            'intensities), delta_rc_ligand ("ring_size": ring size relative to benzene, an approximation) and '
            'delta_rc_porphyrin (hemes: Cross & Wright 1985, macrocycle and pyrroles) are outside the totals '
            '(delta_rc_chain, delta_rc_assembly): add them knowingly.\n'
            '- The view `proton_field_shifts`: the field shift under every set, linear and E^2 parts apart.\n\n'
            'NMR restraints:\n'
            '- `distance_restraints`: one row per atom pair of every deposited distance restraint, NOEs and '
            'H-bonds, mapped to label_asym_id/label_seq_id and atom names, with bounds and the distance in every '
            'model as a list, distances[n] for model n. An ambiguous restraint has several rows, which you '
            'combine (e.g. r^-6 sum).\n'
            '- `torsion_restraints`: one row per dihedral restraint or alternative range, four atoms, bounds in '
            'degrees as deposited, which may run past +-180; angles[n] and violations[n], degrees outside the '
            'range, for model n. A restraint with several rows allows any of them: take the minimum violation.\n'
            '- `rdc_restraints`: one row per atom pair of every residual dipolar coupling, value in Hz as '
            'deposited, and per model distances[n] and the unit vector ux[n], uy[n], uz[n] from atom 1 to atom 2 '
            'in that model\'s frame, for fitting an alignment tensor.\n'
            '- `restraint_lists`: each list\'s kind (distance, torsion or rdc), type, details and file; join the '
            'restraint tables on pdb_id and list_id with that kind.'),
        input_schema={
            'type': 'object',
            'properties': {
                'sql': {'type': 'string', 'minLength': 1, 'maxLength': 20000},
                'max_rows': {'type': 'integer', 'minimum': 1, 'maximum': 2000, 'default': 200},
            },
            'additionalProperties': False,
        })(query_structure_geometry)
