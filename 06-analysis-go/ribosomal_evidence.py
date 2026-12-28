#!/usr/bin/env python3
"""Table of the glycated ribosomal proteins and the studies behind each one.

    python3 06-analysis-go/ribosomal_evidence.py

Reads 04-data-merged/mgo-glycated-proteins.tsv and writes
ribosomal_protein_evidence.csv: most widely reported first, then by gene.
"""
import csv
import os

from go_enrichment import HERE, SRC, load_rows


def table(rows):
    ribo = [r for r in rows if r["Ribosomal"] == "yes"]
    ribo.sort(key=lambda r: (-int(r["N studies"]), r["Gene"]))
    return [[r["Gene"], r["RP Subunit"], r["N studies"], r["Evidence"],
             r["Studies"]] for r in ribo]


if __name__ == "__main__":
    out = table(load_rows(SRC))
    path = os.path.join(HERE, "ribosomal_protein_evidence.csv")
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["gene", "subunit", "n_studies", "evidence", "studies"])
        w.writerows(out)
    print(f"wrote ribosomal_protein_evidence.csv ({len(out)} proteins)")
