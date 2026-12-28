#!/usr/bin/env python3
"""Does the ribosomal module depend on choices made in string_network.py?

    python3 07-analysis-string/string_sensitivity.py            # query STRING
    python3 07-analysis-string/string_sensitivity.py --offline  # from cache

Repeats the clustering with another STRING release, a stricter score, and without
the proteins only Irshad 2019 reported, each over 20 random seeds. Writes
string_sensitivity.tsv; the networks are cached in string_sensitivity.json.
"""
import argparse
import csv
import json
import os
import time
from collections import defaultdict

from string_network import HERE, SRC, fetch, louvain, modularity

CONDITIONS = [("12.0", 700), ("12.0", 900), ("12.5", 700), ("12.5", 900)]
SEEDS = 20
CACHE = os.path.join(HERE, "string_sensitivity.json")


def measure(edges, ribo):
    nodes = sorted({x for e in edges for x in e[:2]})
    runs = []
    for seed in range(SEEDS):
        groups = defaultdict(set)
        comm = louvain(nodes, edges, seed=seed)
        for n, c in comm.items():
            groups[c].add(n)
        mod = max(groups.values(), key=lambda g: len(g & ribo))
        internal = sum(a in mod and b in mod for a, b, _ in edges)
        runs.append([len(groups), modularity(edges, comm), len(mod & ribo), len(mod),
                     2 * internal / len(mod), 100 * internal / len(edges)])
    out = [len(nodes), len(edges), len(ribo & set(nodes))]
    for i, fmt in enumerate(("d", ".2f", "d", "d", ".1f", ".0f")):
        lo, hi = (format(f(r[i] for r in runs), fmt) for f in (min, max))
        out.append(lo if lo == hi else f"{lo}-{hi}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()
    with open(SRC, newline="", encoding="utf-8") as fh:
        rows = {r["Entry"]: r for r in csv.DictReader(fh, delimiter="\t")}
    if args.offline:
        nets = json.load(open(CACHE, encoding="utf-8"))
    else:
        nets = {}
        for version, score in CONDITIONS:
            nets[f"{version}/{score}"] = fetch(list(rows), score, version)
            time.sleep(1)
        with open(CACHE, "w", encoding="utf-8") as fh:
            json.dump(nets, fh)

    table = []
    for version, score in CONDITIONS:
        net = nets[f"{version}/{score}"]
        for subset in ("all", "without Irshad-only"):
            keep = {net["acc2name"][a]: r for a, r in rows.items()
                    if a in net["acc2name"]
                    and not (subset != "all" and r["N studies"] == "1"
                             and "Irshad" in r["Studies"])}
            edges = [(e["a"], e["b"], e["score"]) for e in net["edges"]
                     if e["a"] in keep and e["b"] in keep]
            ribo = {n for n, r in keep.items() if r["Ribosomal"] == "yes"}
            table.append([version, score / 1000, subset, len(keep)] + measure(edges, ribo))
            print(*table[-1], sep="\t", flush=True)
    with open(os.path.join(HERE, "string_sensitivity.tsv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["string_version", "min_score", "proteins", "mapped", "nodes",
                    "edges", "ribosomal_in_network", "modules", "modularity",
                    "ribosomal_in_module", "module_size", "mean_partners",
                    "pct_of_edges"])
        w.writerows(table)


if __name__ == "__main__":
    main()
