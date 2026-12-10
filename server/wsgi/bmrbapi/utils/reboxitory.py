""" Client for Reboxitory, the service that answers geometric questions about PDB structures
(aromatic rings, N-H...pi contacts, solvent exposure, secondary structure).

Configured in configuration.json:

    "reboxitory": {"url": "http://hostname:8100", "timeout": 60}

Errors the caller can fix (a bad SQL query, an unknown PDB ID) come back from Reboxitory as 4xx with
{"error": message} and are raised as RequestException with that message and status. When the
service can't be reached or fails, ReboxitoryUnavailable (a ServerException, status 503) is raised.
"""

import logging
import os
from typing import Optional

import requests

from bmrbapi.exceptions import RequestException, ServerException
from bmrbapi.utils.configuration import configuration

# Not under the "bmrbapi" logger: that one e-mails the admins at WARNING, and an outage of the
#  service would send one e-mail per call. These warnings still reach the container's log.
logger = logging.getLogger('reboxitory_client')

DEFAULT_TIMEOUT = 90  # seconds; longer than the geometry service's own query limit (GEOMETRY_QUERY_TIMEOUT, 60 s)


class ReboxitoryUnavailable(ServerException):
    status_code = 503


def settings() -> dict:
    """ The configuration's "reboxitory" block; the GEOMETRY_URL environment variable (which docker
    compose sets to the geometry service on its own network) overrides its url. """

    block = dict(configuration.get('reboxitory') or {})
    if os.environ.get('GEOMETRY_URL'):
        block['url'] = os.environ['GEOMETRY_URL']
    return block


def configured() -> bool:
    return bool(settings().get('url'))


def call(method: str, path: str, json: Optional[dict] = None, params=None) -> dict:
    """ Calls Reboxitory and returns its JSON response. `path` starts with /v1/. """

    if not configured():
        raise ReboxitoryUnavailable('The structure geometry service (Reboxitory) is not configured on this server.')
    url = settings()['url'].rstrip('/') + path
    try:
        response = requests.request(method, url, json=json, params=params,
                                    timeout=float(settings().get('timeout', DEFAULT_TIMEOUT)))
    except requests.RequestException as error:
        logger.warning('Reboxitory unreachable at %s: %s', url, error)
        raise ReboxitoryUnavailable('The structure geometry service (Reboxitory) is not reachable right now. '
                                    'Please try again later.')

    try:
        body = response.json()
    except ValueError:
        body = None
    message = body.get('error') if isinstance(body, dict) else None

    if 400 <= response.status_code < 500:
        raise RequestException(message or 'The structure geometry service rejected the request (HTTP %d).'
                               % response.status_code, status_code=response.status_code)
    if response.status_code >= 500 or not isinstance(body, dict):
        logger.warning('Reboxitory error at %s: HTTP %d %s', url, response.status_code, (message or response.text)[:500])
        raise ReboxitoryUnavailable(message if response.status_code == 503 and message else
                                    'The structure geometry service (Reboxitory) failed to answer (HTTP %d).'
                                    % response.status_code)
    return body
