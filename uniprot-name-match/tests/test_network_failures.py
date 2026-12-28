#!/usr/bin/env python3
"""Offline tests: a failed UniProt request must never pass for an empty result.

    python3 uniprot-name-match/tests/test_network_failures.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "scripts"))

import requests  # noqa: E402

import fetch_uniprot_candidates as fuc  # noqa: E402
import run_uniprot_name_match as runner  # noqa: E402

waits = []
fuc.time.sleep = waits.append


class Response:
    def __init__(self, status, headers=None):
        self.status_code, self.ok = status, status < 400
        self.headers = headers or {}

    def json(self):
        return {"results": [{"primaryAccession": "P62310"}]}


class Session:
    """Replays the given responses, repeating the last one."""

    def __init__(self, *replies):
        self.replies, self.calls = list(replies), 0

    def get(self, *_args, **_kwargs):
        reply = self.replies[min(self.calls, len(self.replies) - 1)]
        self.calls += 1
        if isinstance(reply, Exception):
            raise reply
        return reply


def fetch(session):
    return fuc.fetch_results(session, "gene:LSM3", 10, 30)


def raises(func):
    try:
        func()
    except fuc.UniProtUnavailable:
        return True
    return False


# Rate limited, then answered: waits as long as the server asks, then succeeds.
session = Session(Response(429, {"Retry-After": "60"}), Response(200))
assert fetch(session)[0]["primaryAccession"] == "P62310"
assert session.calls == 2 and waits == [60.0], waits

# A dropped connection and a server error are retried too.
session = Session(requests.ConnectionError("dropped"), Response(503), Response(200))
assert fetch(session) and session.calls == 3

# Never answered: raises after a bounded number of attempts.
session = Session(Response(429))
assert raises(lambda: fetch(session)) and session.calls == fuc.MAX_ATTEMPTS

# An unparseable query is reported and skipped, not retried.
session = Session(Response(400))
assert fetch(session) == [] and session.calls == 1

# The runner propagates the failure instead of reporting "no candidates".
runner.requests.Session = lambda: type(
    "S", (Session,), {"headers": {}})(Response(429))
record = fuc.infer_record("U6 snRNA-associated Sm-like protein LSm3\tLSM3")
assert raises(lambda: runner.collect_candidates([record], "9606", 10, 5, 30, 0))

print("ok - network failures are retried, then raised")
