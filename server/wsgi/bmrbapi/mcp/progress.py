""" The tools the MCP server offers or will offer: the data behind the /v2/mcp/status page.

The page is a high-level summary for people who want to know what they can do with the server.
Keep it that way: describe what each tool lets someone do, not how it is built. A tool is listed
as available automatically once it is registered in bmrbapi.mcp.TOOLS; when one lands, add a
line to CHANGES and bump LAST_UPDATED.
"""

LAST_UPDATED = '2026-12-21'

# 'development': nothing to connect to yet. 'beta': tools work, but may change without notice.
# 'live': announced, and changes are made with care. Moving to 'live' is a decision, not automatic.
STAGE = 'beta'

SUMMARY = ('The BMRB MCP server lets AI assistants such as ChatGPT and Claude look up and analyze BMRB '
           'data directly. You ask a scientific question in plain language, the assistant calls the '
           'tools below, and BMRB does the searching and number crunching on its own servers. Nothing '
           'has to be downloaded and uploaded again, and every answer records which data it was based on '
           'so it can be reproduced. It is read-only and free to use, with no account needed.')

# Statuses: 'next' (being built now) or 'later' (planned after that). A tool registered in
# bmrbapi.mcp.TOOLS is shown as available whatever its status here.
TOOLS = [
    {'name': 'get_shift_records', 'status': 'next',
     'summary': 'Find assigned chemical shifts by residue type, atom, entry, pH, temperature or value.'},
    {'name': 'get_experimental_conditions', 'status': 'next',
     'summary': 'Get the sample conditions, experiments and spectrometer field strengths behind a set '
                'of chemical shifts.'},
    {'name': 'aggregate_shifts', 'status': 'next',
     'summary': 'Calculate statistics on BMRB\'s servers, grouped by entry, residue, field strength or '
                'temperature, for example how often PHE and TYR ring atoms have distinct shifts.'},
    {'name': 'query_nmrstar', 'status': 'next',
     'summary': 'Fetch selected values from any NMR-STAR category across the archive.'},
    {'name': 'get_entry', 'status': 'next',
     'summary': 'Get selected sections of a single BMRB entry.'},
    {'name': 'get_entity_sequences', 'status': 'next',
     'summary': 'Get the sequences of the molecules in a set of entries.'},
    {'name': 'get_pdb_links', 'status': 'next',
     'summary': 'Find the PDB structures that go with BMRB entries, and the other way around.'},
    {'name': 'find_related_entries', 'status': 'next',
     'summary': 'Find other entries for the same protein, for example studied under different conditions.'},
    {'name': 'aromatic_ring_flip_stats', 'status': 'next',
     'summary': 'Count Phe and Tyr rings whose two sides have different shifts (slow ring flips), with the '
                'criteria you choose, for example split by temperature.'},
    {'name': 'get_structure_geometry', 'status': 'next',
     'summary': 'Get the secondary structure, solvent exposure, aromatic rings and N-H to ring contacts of a PDB '
                'structure, or of the structures that go with a BMRB entry.'},
    {'name': 'count_nh_pi_contacts', 'status': 'next',
     'summary': 'Count hydrogen bonds from N-H groups to aromatic rings across a non-redundant set of PDB '
                'structures, with criteria you choose.'},
    {'name': 'residue_exposure_stats', 'status': 'next',
     'summary': 'Find how often residue types, such as the aromatic ones, are on protein surfaces across the PDB.'},
    {'name': 'query_structure_geometry', 'status': 'next',
     'summary': 'Ask other geometric questions of PDB structures, over precomputed rings, N-H groups, contacts '
                'and solvent exposure.'},
    {'name': 'Relaxation, RDCs and coupling constants', 'status': 'later',
     'summary': 'Tools like the chemical shift ones, for other kinds of NMR data.'},
    {'name': 'Analysis on NMRbox', 'status': 'later',
     'summary': 'Run larger analyses as jobs on NMRbox, which return tables, plots and the scripts used.'},
    {'name': 'Structure-based predictions', 'status': 'later',
     'summary': 'Compare observed shifts with predictions from PDB structures, for example ring-current '
                'shifts.'},
]

CHANGES = [
    ('2026-12-21', 'The tools as plain HTTP endpoints, for scripts and notebooks, move from /v2/beta/<tool> to '
                   '/v2/tools/<tool>. Like the MCP server, they are still in beta.'),
    ('2026-12-08', 'aromatic_ring_flip_stats: how many Phe and Tyr rings flip slowly, under criteria you choose.'),
    ('2026-12-07', 'Four structure geometry tools: get_structure_geometry, count_nh_pi_contacts, '
                   'residue_exposure_stats and query_structure_geometry.'),
    ('2026-12-02', 'All eight planned tools are available: get_entry, query_nmrstar, get_entity_sequences, '
                   'get_pdb_links and find_related_entries join the chemical shift tools.'),
    ('2026-12-02', 'Preview: the first three chemical shift tools, get_shift_records, '
                   'get_experimental_conditions and aggregate_shifts.'),
    ('2026-12-02', 'Status page published.'),
]


def get_progress() -> dict:
    """ Returns the status page data, with tools marked available once they are registered. """

    from bmrbapi.mcp import TOOLS as registry

    tools = [dict(tool, status='available' if tool['name'] in registry else tool['status']) for tool in TOOLS]
    return {
        'last_updated': LAST_UPDATED,
        'stage': STAGE if registry else 'development',
        'summary': SUMMARY,
        'available': [tool for tool in tools if tool['status'] == 'available'],
        'next': [tool for tool in tools if tool['status'] == 'next'],
        'later': [tool for tool in tools if tool['status'] == 'later'],
        'changes': [{'date': date, 'text': text} for date, text in CHANGES],
    }
