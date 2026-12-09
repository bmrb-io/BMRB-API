""" Reading BMRB's own database (PostgreSQL), with the BMRB API's configuration file, so the ingest
needs no HTTP endpoint and no key: the BMRB-PDB links and entity sequences (replacing the API's
/mappings/bmrb/pdb/sequences, which goes once this works), and the assigned shifts and their
conditions (stages/bmrb_shifts.py). TODO.md: F.

Settings.bmrb_api_config is the BMRB API's configuration.json; its "postgres" block says how to
connect. Read-only: never write to BMRB's database.
"""

from reboxitory.bmrb import BmrbLinks
from reboxitory.config import Settings


def connect(settings: Settings):
    """ A read-only connection to BMRB's database (psycopg 3). """
    raise NotImplementedError


def read_links(settings: Settings) -> BmrbLinks:
    """ The BMRB-PDB links (exact and author) and the sequences of the linked BMRB protein entities,
    as parse_bmrb_links would make them from the API's JSON. """
    raise NotImplementedError
