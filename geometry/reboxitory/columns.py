""" Column types and the residue key that every table definition uses (schema.py, and the stage
modules in reboxitory/stages/, which define their own tables). """

import pyarrow as pa

S, I, F, B = pa.string(), pa.int32(), pa.float32(), pa.bool_()
D = pa.float64()
TS = pa.timestamp('s', tz='UTC')
LS = pa.list_(pa.string())
LI = pa.list_(pa.int32())

RESIDUE_KEY = [
    ('pdb_id', S, 'PDB ID, upper case, such as "1UBQ".'),
    ('label_asym_id', S, 'mmCIF label_asym_id of the polymer chain (unique per chain in the entry).'),
    ('label_seq_id', I, 'mmCIF label_seq_id: position in the entity sequence, from 1.'),
    ('auth_asym_id', S, 'Author chain ID, as used by PISCES and most viewers.'),
    ('auth_seq_id', I, 'Author residue number.'),
    ('ins_code', S, 'Insertion code, or empty.'),
    ('comp_id', S, 'Residue (chemical component) code, such as "PHE".'),
]


def prefixed(prefix: str, columns: list, what: str) -> list:
    """ Columns renamed with a prefix, their descriptions saying what they belong to. """

    return [(prefix + name, kind, '%s: %s' % (what, text)) for name, kind, text in columns]
