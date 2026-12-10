from marshmallow import INCLUDE, Schema

__all__ = ['BetaTools', 'BetaCall']


class BetaTools(Schema):
    pass


class BetaCall(Schema):
    """ The query parameters are a tool's arguments, checked against its own input schema
    (bmrbapi.views.beta), not here. """

    class Meta:
        unknown = INCLUDE
