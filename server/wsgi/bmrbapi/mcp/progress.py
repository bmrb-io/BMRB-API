""" What the MCP prototype is meant to do, and how far along it is.

This is the data behind the /v2/mcp/status page. Update it in the same commit as the work it
describes: change a status, add a changelog line, and bump LAST_UPDATED.

Statuses: done, in_progress, planned, blocked, deferred.
Tools are marked done automatically once they are registered in bmrbapi.mcp.TOOLS.
"""

LAST_UPDATED = '2026-12-02'

SOURCE_DOCUMENT = 'Enabling Direct ChatGPT Analysis of BMRB Data (architecture proposal)'

SUMMARY = ('A small, read-only MCP server that lets ChatGPT, Claude and other MCP clients answer '
           'scientific questions about BMRB data directly, without anyone downloading and re-uploading '
           'the relational tables. The database does the large scans and joins; the client gets '
           'compact results that say exactly how they were produced.')

DECISIONS = [
    {'date': '2026-12-02', 'title': 'Served by the API at /v2/mcp',
     'detail': 'A Flask blueprint in this codebase, so it shares the Postgres pools, the Redis client and '
               'the configuration with the rest of the API.'},
    {'date': '2026-12-02', 'title': 'No authentication',
     'detail': 'All of the data is already public. Protection comes from read-only access, timeouts, row '
               'limits and rate limiting instead.'},
    {'date': '2026-12-02', 'title': 'Runs in the existing uWSGI workers',
     'detail': 'No separate service for the prototype. MCP requests are capped so they can never occupy '
               'all ten workers.'},
    {'date': '2026-12-02', 'title': 'Stateless HTTP transport, written by hand',
     'detail': 'JSON responses only: no event streams and no sessions, which suits synchronous WSGI workers. '
               'The official MCP Python SDK is async (ASGI) and does not fit uWSGI cleanly.'},
    {'date': '2026-12-02', 'title': 'Postgres instead of the CSV exports',
     'detail': 'dbloader writes the relational CSV exports out of the same database, so the database has '
               'everything the CSVs do, is at least as fresh, and is indexed.'},
    {'date': '2026-12-02', 'title': 'Queries may run on the production streaming replica',
     'detail': 'A hot standby rejects every write. The risks are load and recovery conflicts, and short '
               'statement timeouts handle both (see "Safety").'},
]

WORKSTREAMS = [
    {'name': 'Endpoint and transport',
     'items': [
         ('done', '/mcp blueprint registered with the API'),
         ('done', 'Status page (this page) at /v2/mcp/status, also as JSON with ?format=json'),
         ('done', 'GET /v2/mcp: browsers are sent here; MCP clients get 405 (no event stream offered)'),
         ('planned', 'POST /v2/mcp JSON-RPC handler: initialize, notifications/initialized, ping, '
                     'tools/list, tools/call'),
         ('planned', 'Protocol version negotiation from a list of supported versions'),
         ('planned', 'Tool errors returned as isError results so the model can correct its call; '
                     'malformed requests get JSON-RPC errors'),
     ]},
    {'name': 'Safety and load',
     'items': [
         ('done', 'Read-only role check (check_web_role.sql); also run live on this page'),
         ('in_progress', 'Confirm the "web" role is SELECT-only on the production replica and the web server'),
         ('planned', 'Each tool call runs in one READ ONLY, REPEATABLE READ transaction with '
                     'SET LOCAL statement_timeout'),
         ('planned', 'Row limits on every tool, with total counts and a truncated flag'),
         ('planned', 'Retry once if the replica cancels a query because of a recovery conflict'),
         ('planned', 'Limit on concurrent MCP calls (Redis counter) so the REST API always has free workers'),
         ('planned', 'nginx: a separate rate limit for /v2/mcp (OpenAI and Anthropic share a few IP addresses)'),
         ('done', 'robots.txt excludes /v2/mcp'),
     ]},
    {'name': 'Semantic layer',
     'items': [
         ('planned', 'Expand atom-name variants: HD1 / MD1 / QD1 pseudo-atoms, individual protons, '
                     'deuterium names (ported from ambiguity_codes.py)'),
         ('planned', 'Convert sample temperatures to K: web.chem_shifts drops temperatures given in °C'),
         ('planned', 'Field strength from Chem_shift_experiment → Experiment → NMR_spectrometer, keeping '
                     'every field when a shift list has several experiments'),
         ('planned', 'Standard counting unit: Entry_ID + Entity_ID + Comp_index_ID + Assigned_chem_shift_list_ID'),
         ('planned', 'Report ambiguity codes and duplicates; documented, selectable duplicate policy'),
         ('planned', 'Safe numeric casts: every macromolecules column is stored as text'),
     ]},
    {'name': 'Provenance and result size',
     'items': [
         ('planned', 'Provenance with every result: snapshot date, replica replay time, tables, normalized '
                     'filters, counting unit, duplicate policy, the SQL that ran'),
         ('planned', 'Results as both text and structuredContent'),
         ('planned', 'Large results saved in Redis for an hour and offered as a CSV download at '
                     '/v2/mcp/export/<token>'),
         ('planned', 'Server instructions in the initialize reply covering the conventions the proposal '
                     'assigns to a "BMRB skill"'),
     ]},
    {'name': 'Testing and rollout',
     'items': [
         ('planned', 'Unit tests for the transport and each tool (utils/test.py)'),
         ('planned', 'PHE/TYR test case end to end against the staging database'),
         ('planned', 'Connect from ChatGPT (developer mode connector)'),
         ('planned', 'Connect from Claude (custom connector)'),
         ('planned', 'Deploy to production'),
     ]},
]

TOOLS = [
    {'name': 'get_shift_records',
     'summary': 'Chemical shifts filtered by residue, atom, entry, pH, temperature and value range, with '
                'shift-list IDs so they can be joined to conditions.',
     'source': 'web.chem_shifts and atom-name expansion', 'test_case': 'PHE/TYR', 'status': 'planned'},
    {'name': 'get_experimental_conditions',
     'summary': 'For each (entry, shift list): sample conditions converted to standard units, the '
                'experiments, and spectrometer field strength and model.',
     'source': 'Assigned_chem_shift_list, Sample_condition_variable, Chem_shift_experiment, Experiment, '
               'NMR_spectrometer',
     'test_case': 'Field / temperature', 'status': 'planned'},
    {'name': 'aggregate_shifts',
     'summary': 'Statistics computed in the database (count, mean, std, min, max, median) grouped by '
                'entry, residue, shift list, field or temperature; compares atom pairs within a residue.',
     'source': 'Postgres GROUP BY over the joins above', 'test_case': 'PHE/TYR', 'status': 'planned'},
    {'name': 'query_nmrstar',
     'summary': 'Selected tags from any NMR-STAR category with typed filters and row limits. Also covers '
                '"download_relational_table".',
     'source': 'querymod.select, made stricter', 'test_case': 'General', 'status': 'planned'},
    {'name': 'get_entry',
     'summary': 'Selected saveframes or loops of one entry, as JSON.',
     'source': 'Redis entries via get_valid_entries_from_redis', 'test_case': 'General', 'status': 'planned'},
    {'name': 'get_entity_sequences',
     'summary': 'Polymer sequences per entity, with UniProt mappings.',
     'source': 'Entity, Entity_poly_seq, UniProt mapping tables', 'test_case': 'Same protein',
     'status': 'planned'},
    {'name': 'get_pdb_links',
     'summary': 'BMRB ↔ PDB mappings in either direction.',
     'source': 'Existing db_links and search functions', 'test_case': 'General', 'status': 'planned'},
    {'name': 'find_related_entries',
     'summary': 'Other entries for the same protein, by identical sequence, UniProt accession or FASTA '
                'similarity.',
     'source': 'fasta36 (already in the container), UniProt mappings', 'test_case': 'Same protein',
     'status': 'planned'},
]

TEST_CASES = [
    {'name': 'PHE/TYR aromatic inequivalence', 'exercises': 'Filtering, joins, ambiguity handling, '
                                                            'residue-level aggregation', 'status': 'planned'},
    {'name': 'Field- and temperature-dependent chemical shifts',
     'exercises': 'Linking shifts to experimental conditions, field semantics', 'status': 'planned'},
    {'name': 'Same protein assigned under several conditions',
     'exercises': 'Sequence and entity matching, comparison across entries', 'status': 'planned'},
]

DEFERRED = [
    ('run_bmrb_sql', 'Arbitrary read-only SQL. Needs its own Postgres role (SELECT only, '
                     'default_transaction_read_only, its own limits) before it can be offered.'),
    ('join_categories', 'A general join tool. The standard joins are built into the tools above instead.'),
    ('NMRbox analysis jobs', 'Second generation: run_bmrb_analysis on NMRbox.'),
    ('RCS / PDB structure integration', 'Second generation: the aromatic ring-exchange workflow.'),
    ('Relaxation, RDCs, coupling constants', 'Same design, once the chemical shift tools work.'),
]

CHANGELOG = [
    ('2026-12-02', 'Plan agreed: /v2/mcp, no authentication, existing workers. Status page, read-only role '
                   'check and live health checks added.'),
]

STATUS_LABELS = {
    'done': 'Done',
    'in_progress': 'In progress',
    'planned': 'Planned',
    'blocked': 'Blocked',
    'deferred': 'Deferred',
}


def get_progress() -> dict:
    """ Returns the progress data, with tool statuses updated from the tool registry. """

    from bmrbapi.mcp import TOOLS as registry

    tools = [dict(tool, status='done' if tool['name'] in registry else tool['status']) for tool in TOOLS]
    workstreams = [{'name': ws['name'],
                    'items': [{'status': status, 'text': text} for status, text in ws['items']]}
                   for ws in WORKSTREAMS]

    statuses = [item['status'] for ws in workstreams for item in ws['items']] + [t['status'] for t in tools]
    counted = [s for s in statuses if s != 'deferred']
    counts = {key: statuses.count(key) for key in STATUS_LABELS}

    return {
        'last_updated': LAST_UPDATED,
        'source_document': SOURCE_DOCUMENT,
        'summary': SUMMARY,
        'percent_done': round(100 * counts['done'] / len(counted)) if counted else 0,
        'counts': counts,
        'total': len(counted),
        'decisions': DECISIONS,
        'workstreams': workstreams,
        'tools': tools,
        'tools_done': sum(1 for t in tools if t['status'] == 'done'),
        'test_cases': TEST_CASES,
        'deferred': [{'name': name, 'detail': detail} for name, detail in DEFERRED],
        'changelog': [{'date': date, 'text': text} for date, text in CHANGELOG],
    }
