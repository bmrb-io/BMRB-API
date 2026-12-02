import enum

from marshmallow import Schema

from bmrbapi.schemas.default import CustomErrorEnum

__all__ = ['McpEndpoint', 'McpStatus']


class McpEndpoint(Schema):
    pass


class McpStatus(Schema):
    class Formats(enum.Enum):
        html = "html"
        json = "json"

    format = CustomErrorEnum(Formats)
