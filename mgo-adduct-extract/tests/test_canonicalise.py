#!/usr/bin/env python3
"""Offline tests for accession canonicalisation and UniProt error handling.

    python3 mgo-adduct-extract/tests/test_canonicalise.py
"""
import io
import os
import sys
import urllib.error

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "scripts"))

import merge_final_datasets as merge  # noqa: E402
import uniprot_http  # noqa: E402


def hit(acc, *genes):
    return {"primaryAccession": acc, "genes": [
        {"geneName": {"value": genes[0]},
         "synonyms": [{"value": g} for g in genes[1:]]}]}


def picked(gene, *hits):
    found = merge.pick_reviewed(gene, list(hits))
    return found and found["primaryAccession"]


PCM1, MBD1 = hit("Q15154", "PCM1"), hit("Q9UIS9", "MBD1", "CXXC3", "PCM1")
assert picked("PCM1", MBD1, PCM1) == "Q15154"       # primary symbol beats synonym
assert picked("CXXC3", MBD1) == "Q9UIS9"            # a lone synonym hit counts
assert picked("X", hit("A", "B", "X"), hit("C", "D", "X")) is None
assert picked("X", hit("A", "X"), hit("C", "X")) is None
assert picked("X") is None

# An entry UniProt no longer names falls back to the source table's gene.
merge.api_get = lambda *_a, **_k: [hit("P07910", "HNRNPC", "HNRPC")]
records = {"B4DY08": {"uniProtkbId": "B4DY08_HUMAN"},
           "E9PSI1": {"uniProtkbId": "E9PSI1_HUMAN"}}
mapping, audit, _ = merge.canonicalise(records, {"B4DY08": "HNRNPC"}, delay=0)
assert mapping == {"B4DY08": "P07910"}
assert [a[5] for a in audit] == ["canonicalised (gene from source table)",
                                 "kept: no gene name"]
assert merge.source_genes()["B4DY08"] == "HNRNPC"

# Rate limits are waited out; a lookup that never succeeds raises.
waits, replies = [], []
uniprot_http.time.sleep = waits.append


def urlopen(url, timeout):
    reply = replies.pop(0) if len(replies) > 1 else replies[0]
    if reply == 200:
        return io.BytesIO(b'{"results": []}')
    raise urllib.error.HTTPError(url, reply, "", {"Retry-After": "7"}, None)


uniprot_http.urllib.request.urlopen = urlopen
replies[:] = [429, 200]
assert uniprot_http.get_json("u") == {"results": []} and waits == [7.0]
replies[:] = [429]
try:
    uniprot_http.get_json("u")
    raise SystemExit("FAIL: a permanent rate limit was not raised")
except uniprot_http.UniProtUnavailable:
    pass

print("ok - canonicalisation and error handling")
