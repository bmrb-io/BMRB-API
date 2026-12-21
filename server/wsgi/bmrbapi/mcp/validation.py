""" Validates tool arguments against the tools' input schemas.

Only the parts of JSON Schema the tools use are supported: type, properties, required,
additionalProperties (false), items, enum, minimum, maximum, minItems, maxItems, minLength,
maxLength, pattern and default. Anything else in a schema is ignored, so keep the schemas to this
subset. (The jsonschema package would do all of it, but depends on a compiled Rust extension.)
"""

import math
import re

_TYPE_CHECKS = {
    'object': lambda v: isinstance(v, dict),
    'array': lambda v: isinstance(v, list),
    'string': lambda v: isinstance(v, str),
    # bool is a subclass of int in Python, but not a number in JSON
    'integer': lambda v: isinstance(v, int) and not isinstance(v, bool),
    'number': lambda v: isinstance(v, (int, float)) and not isinstance(v, bool),
    'boolean': lambda v: isinstance(v, bool),
    'null': lambda v: v is None,
}


def validate(value, schema: dict, path: str = 'arguments') -> list[str]:
    """ Returns a list of problems with `value`; an empty list means it is valid. """

    expected = schema.get('type')
    if expected:
        types = expected if isinstance(expected, list) else [expected]
        if not any(_TYPE_CHECKS[t](value) for t in types):
            return ['%s must be of type %s' % (path, ' or '.join(types))]

    errors = []
    if 'enum' in schema and value not in schema['enum']:
        errors.append('%s must be one of: %s' % (path, ', '.join(str(e) for e in schema['enum'])))

    if _TYPE_CHECKS['number'](value):
        if isinstance(value, float) and not math.isfinite(value):
            return ['%s must be a finite number' % path]
        if 'minimum' in schema and value < schema['minimum']:
            errors.append('%s must be at least %s' % (path, schema['minimum']))
        if 'maximum' in schema and value > schema['maximum']:
            errors.append('%s must be at most %s' % (path, schema['maximum']))

    if isinstance(value, str):
        if 'minLength' in schema and len(value) < schema['minLength']:
            errors.append('%s must be at least %d characters long' % (path, schema['minLength']))
        if 'maxLength' in schema and len(value) > schema['maxLength']:
            errors.append('%s must be at most %d characters long' % (path, schema['maxLength']))
        if 'pattern' in schema and not re.search(schema['pattern'], value):
            errors.append('%s does not match the pattern %s' % (path, schema['pattern']))

    if isinstance(value, list):
        if 'minItems' in schema and len(value) < schema['minItems']:
            errors.append('%s must have at least %d items' % (path, schema['minItems']))
        if 'maxItems' in schema and len(value) > schema['maxItems']:
            errors.append('%s must have at most %d items' % (path, schema['maxItems']))
        if 'items' in schema:
            for position, item in enumerate(value):
                errors.extend(validate(item, schema['items'], '%s[%d]' % (path, position)))

    if isinstance(value, dict):
        properties = schema.get('properties', {})
        for key in schema.get('required', []):
            if key not in value:
                errors.append('%s.%s is required' % (path, key))
        for key, item in value.items():
            if key in properties:
                errors.extend(validate(item, properties[key], '%s.%s' % (path, key)))
            elif schema.get('additionalProperties') is False:
                errors.append('%s.%s is not a recognized argument' % (path, key))

    return errors


def apply_defaults(arguments: dict, schema: dict) -> dict:
    """ Returns a copy of `arguments` with the schema's top-level defaults filled in. """

    filled = dict(arguments)
    for key, property_schema in schema.get('properties', {}).items():
        if key not in filled and 'default' in property_schema:
            filled[key] = property_schema['default']
    return filled
