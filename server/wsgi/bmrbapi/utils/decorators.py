import hmac
from functools import wraps

from flask import request

from bmrbapi.exceptions import RequestException
from bmrbapi.utils.configuration import configuration
from bmrbapi.utils.querymod import check_local_ip

# The header a service sends its key in. Not Authorization: Apache doesn't pass that on to the
#  application unless told to (CGIPassAuth).
API_KEY_HEADER = 'X-BMRB-API-Key'


def require_content_type_json(function):
    @wraps(function)
    def wrapper(*args, **kwargs):
        if not request.is_json:
            raise RequestException("Please submit form data as JSON using Content-Type: application/json", 400)
        return function(*args, **kwargs)

    return wrapper


def require_local(function):
    @wraps(function)
    def wrapper(*args, **kwargs):
        if not check_local_ip():
            raise RequestException('Unauthorized', 401)
        return function(*args, **kwargs)

    return wrapper


def has_service_key(*services: str) -> bool:
    """ Whether the request carries the key of one of these services, from the configuration's
    "internal-api-keys": {"reboxitory": "<a long random string>", ...}. A service without a key
    there gets nothing. """

    given = request.headers.get(API_KEY_HEADER, '')
    if not given:
        return False
    keys = configuration.get('internal-api-keys') or {}
    return any(keys.get(service) and hmac.compare_digest(given.encode(), str(keys[service]).encode())
               for service in services)


def require_local_or_key(*services: str):
    """ Like require_local, but a request from elsewhere carrying the key of one of these services
    (has_service_key) is let in too: for an endpoint that isn't public yet but that another of our
    services, running on another host or in a container, needs. """

    def decorator(function):
        @wraps(function)
        def wrapper(*args, **kwargs):
            if not check_local_ip() and not has_service_key(*services):
                raise RequestException('Unauthorized', 401)
            return function(*args, **kwargs)

        return wrapper

    return decorator
