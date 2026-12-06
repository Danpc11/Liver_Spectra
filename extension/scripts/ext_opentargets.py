"""Minimal client of the Open Targets Platform GraphQL API, used by steps 64a and 64b.

Up to ext-v0.32.0 those steps expected a function open_targets_graphql(query) defined in the session that wrote their tables;
this module provides it, so both scripts run from the command line. The tables in the repository were written on 2026-12-05;
the Platform is updated every few months, so a new query can return more or fewer drugs.
"""
import json, time, urllib.error, urllib.request

API = 'https://api.platform.opentargets.org/api/v4/graphql'


def open_targets_graphql(query, variables=None, retries=3, pause=0.5, timeout=120):
    """POST one GraphQL query and return the decoded answer ({"data": ..., "errors": ...})."""
    body = json.dumps({'query': query, 'variables': variables or {}}).encode()
    for attempt in range(retries):
        try:
            req = urllib.request.Request(API, data=body, headers={'Content-Type': 'application/json'})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                out = json.loads(r.read())
            time.sleep(pause)
            return out
        except (urllib.error.URLError, TimeoutError):
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt * 5)
