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
    {'name': 'search_entries', 'status': 'next',
     'summary': 'Search for entries by protein or compound name, author, title, citation, PubMed ID or DOI.'},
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
    {'name': 'describe_nmrstar', 'status': 'next',
     'summary': 'Find which NMR-STAR category and tags hold a kind of information, with their definitions.'},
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
     'summary': 'Ask any other question of PDB structures and BMRB shifts together, in SQL: hydrogen bonds, '
                'salt bridges, metal sites and other contacts; side-chain rotamers; NMR ensembles and their '
                'deposited restraints (NOEs, dihedral angles, RDCs); and every BMRB shift next to its random-coil '
                'value and to the ring-current and electric-field shifts predicted from the structure.'},
    {'name': 'Relaxation rates and coupling constants', 'status': 'later',
     'summary': 'Tools like the chemical shift ones for relaxation (T1, T2, NOE) and J couplings. Until then, '
                'query_nmrstar reaches them. Order parameters (S²) fitted from relaxation data are already in '
                'query_structure_geometry.'},
]

CHANGES = [
    ('2026-12-21', 'The chemical shift tools can leave out what BMRB\'s filtered statistics leave out, shift lists that '
                   'are probably mis-referenced, and samples by kind: solution or solid state, how folded, and '
                   'paramagnetic. All of it is off unless asked for, and the result says what was left out. '
                   'get_experimental_conditions shows the same for each shift list.'),
    ('2026-12-21', 'Two new tools: search_entries, a text search for entries, and describe_nmrstar, which finds '
                   'the NMR-STAR category and tags to ask query_nmrstar for.'),
    ('2026-12-21', 'Smaller results, so that assistants can read them whole. get_shift_records and '
                   'aggregate_shifts give columns and rows instead of an object per record or group; query_structure_geometry lists its tables in brief, and '
                   'describes those named in the new tables argument in full; query_nmrstar and '
                   'find_related_entries return 50 rows and entries unless asked for more.'),
    ('2026-12-21', 'aggregate_shifts also gives percentiles, and the server speaks the current version of MCP, '
                   '2026-07-28, as well as the older ones.'),
    ('2026-12-21', 'pH is the H2O equivalent in every tool, as it already was in query_structure_geometry: '
                   'readings in D2O (pH*) and pD values are converted, and the value as deposited is given beside '
                   'it. pH* and pD values were left out before.'),
    ('2026-12-21', 'New in query_structure_geometry: measured order parameters (S²) from BMRB entries; two more '
                   'random-coil references (Schwarzinger et al. and POTENCI, which is computed for each shift '
                   'list at its own temperature, pH and ionic strength); ring currents of DNA and RNA bases and '
                   'of hemes; C-H to pi contacts; and flags on shift lists whose referencing looks off.'),
    ('2026-12-11', 'query_structure_geometry covers much more: contacts of every kind, side chains, NMR '
                   'ensembles and restraints, and BMRB shifts joined to structures, with random-coil values and '
                   'ring-current and electric-field shifts predicted from the structure.'),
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
