""" Reboxitory: geometric surveys of the PDB.

Structures are processed once, at ingest, into tables of residues (secondary structure, solvent
exposure), aromatic rings (centroid and normal), N-H donors (with built hydrogens) and donor-ring
contacts (with every distance and angle already measured). Questions then become SQL over those
tables, served by an HTTP API.
"""

__version__ = '0.1.0'

# Bump whenever a change to the processing would change the tables. Entries processed by an older
# pipeline version are processed again at the next ingest instead of being reused.
PIPELINE_VERSION = 3
