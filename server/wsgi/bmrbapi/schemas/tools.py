from marshmallow import INCLUDE, Schema

__all__ = ['ListTools', 'CallTool']


class ListTools(Schema):
    pass


class CallTool(Schema):
    """ The query parameters are a tool's arguments, checked against its own input schema
    (bmrbapi.views.tools), not here. """

    class Meta:
        unknown = INCLUDE
