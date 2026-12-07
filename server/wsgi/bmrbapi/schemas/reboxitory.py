from marshmallow import Schema, fields, validate

__all__ = ['ReboxitoryStatus', 'ReboxitoryTables', 'ReboxitoryEntry', 'ReboxitoryNhPi', 'ReboxitoryExposure',
           'ReboxitorySql']


class ReboxitoryStatus(Schema):
    pass


class ReboxitoryTables(Schema):
    pass


class ReboxitoryEntry(Schema):
    include = fields.String(metadata={'multiple': True},
                            validate=validate.OneOf(['residues', 'rings', 'donors', 'contacts']))
    chain = fields.String(validate=validate.Length(min=1, max=4))
    max_h_centroid = fields.Float(validate=validate.Range(min=0, max=6, min_inclusive=False))


# The POST endpoints take a JSON body, which Reboxitory validates
class ReboxitoryNhPi(Schema):
    pass


class ReboxitoryExposure(Schema):
    pass


class ReboxitorySql(Schema):
    pass
