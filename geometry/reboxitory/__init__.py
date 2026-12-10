""" Reboxitory: geometric surveys of the PDB.

Structures are processed once, at ingest, into tables of residues (secondary structure, solvent
exposure), aromatic rings, N-H donors and donor-ring contacts, and (by the stages in
reboxitory.stages) interactions, side-chain groups and rotamers, protonation states, per-proton
shift terms, ensemble statistics and NMR restraints. BMRB's shifts and reference shifts are added
at each release. Questions then become SQL over those tables, served by an HTTP API.
"""

__version__ = '0.1.0'

# Bump whenever a change to the processing would change the tables. Entries processed by an older
# pipeline version are processed again at the next ingest instead of being reused.
PIPELINE_VERSION = 4
