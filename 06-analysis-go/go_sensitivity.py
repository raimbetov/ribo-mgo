#!/usr/bin/env python3
"""Is the cell-free ribosome signal a SYSTEM effect or a SINGLE-DATASET effect?

    python3 06-analysis-go/go_sensitivity.py            # fetch + analyse + plot
    python3 06-analysis-go/go_sensitivity.py --dark
    python3 06-analysis-go/go_sensitivity.py --offline  # re-plot from cache

Companion to go_enrichment.py. That script's analysis 3 controls for
detectability by testing the cell-free-only subset against the glycated list
itself, and ribosome terms survive. The README reads that as a property of
cell-free systems.

But "cell-free-only" is not a system — it is two datasets:

    irshad-2019-hmec1     219 proteins,  32 ribosomal  (14.6%)
    ashour-2020-cellfree  172 proteins,   3 ribosomal   (1.7%)

Those two differ from each other far more than cell-free differs from in-cell
(whole list: 45/1160 = 3.9% ribosomal). So the controlled test cannot separate
"MG reaches ribosomes freely in lysate" from "Irshad 2019 is a ribosome-rich
dataset". This script runs the leave-one-dataset-out test that separates them:
repeat analysis 3 with each cell-free dataset removed in turn.

Result: remove Irshad and NO translation or ribosome term remains significant.
The entire controlled signal rests on one dataset.
"""
import argparse
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from go_enrichment import (THEME, TRANSLATION_RE, gprofiler,      # noqa: E402
                           load_rows, neglog, save, style, SRC, ROOT)

CACHE = os.path.join(HERE, "gprofiler_sensitivity.json")
CELL_FREE_DATASETS = ["irshad-2019-hmec1", "ashour-2020-cellfree"]


def datasets_of(row):
    return {d.strip() for d in (row["Datasets"] or "").split(";") if d.strip()}


def dataset_table(rows):
    """Per-dataset protein count and ribosomal-protein share."""
    systems = {}
    for r in rows:
        ds = [d.strip() for d in (r["Datasets"] or "").split(";") if d.strip()]
        sy = [s.strip() for s in (r["Systems"] or "").split(";") if s.strip()]
        for d, s in zip(ds, sy):
            systems.setdefault(d, {}).setdefault(s, 0)
            systems[d][s] += 1
    out = {}
    for d, lab_counts in systems.items():
        members = [r for r in rows if d in datasets_of(r)]
        rp = sum(1 for r in members if r["Ribosomal"].strip())
        label = max(lab_counts, key=lab_counts.get)
        out[d] = {
            "n": len(members), "rp": rp, "pct": 100 * rp / len(members),
            "system": label,
            "kind": "cell-free" if ("cell-free" in label or "lysate" in label)
                    else "in-cell",
        }
    return out


def run_sensitivity(rows):
    """Analysis 3, recomputed while dropping each cell-free dataset in turn."""
    all_acc = [r["Entry"] for r in rows]
    cf = [r for r in rows if r["Evidence"] == "cell-free"]

    subsets = {"all cell-free-only": cf}
    for drop in CELL_FREE_DATASETS:
        subsets[f"without {drop.split('-')[0].capitalize()}"] = [
            r for r in cf if datasets_of(r) - {drop}]

    out = {}
    for name, sub in subsets.items():
        acc = [r["Entry"] for r in sub]
        print(f"  {name}: n={len(acc)} ...")
        res = gprofiler(acc, background=all_acc)["result"]
        tr = sorted((t for t in res if TRANSLATION_RE.search(t["name"])),
                    key=lambda t: t["p_value"])
        out[name] = {
            "n": len(acc),
            "n_ribosomal": sum(1 for r in sub if r["Ribosomal"].strip()),
            "n_significant": len(res),
            "n_translation": len(tr),
            "top_translation": [{"name": t["name"], "p_value": t["p_value"],
                                 "intersection_size": t["intersection_size"]}
                                for t in tr[:12]],
        }
        print(f"    {len(res)} significant, {len(tr)} translation-related")
    out["_datasets"] = dataset_table(rows)
    out["_list_pct_rp"] = 100 * sum(1 for r in rows if r["Ribosomal"].strip()) / len(rows)
    return out


def write_tsv(res, path):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["subset", "n_query", "n_ribosomal", "n_significant_terms",
                    "n_translation_terms", "top_translation_term",
                    "top_translation_p"])
        for k, v in res.items():
            if k.startswith("_"):
                continue
            top = v["top_translation"][0] if v["top_translation"] else None
            w.writerow([k, v["n"], v["n_ribosomal"], v["n_significant"],
                        v["n_translation"],
                        top["name"] if top else "none significant",
                        f"{top['p_value']:.3e}" if top else ""])
    print("  wrote", os.path.relpath(path, ROOT))


def figure(res, t, stem):
    ds = res["_datasets"]
    order = sorted(ds, key=lambda d: ds[d]["pct"])
    cf_col, ic_col = t["cat"][1], t["cat"][0]

    fig, axes = plt.subplots(1, 2, figsize=(14.6, 7.6), facecolor=t["surface"],
                             gridspec_kw={"width_ratios": [1.25, 1],
                                          "wspace": 0.30})
    fig.subplots_adjust(left=0.215, right=0.975, top=0.755, bottom=0.105)
    ax, ax2 = axes
    for a in axes:
        a.set_facecolor(t["surface"])

    # -- left: ribosomal share per dataset -------------------------------
    for i, d in enumerate(order):
        s = ds[d]
        c = cf_col if s["kind"] == "cell-free" else ic_col
        ax.barh(i, s["pct"], height=0.62, color=c, lw=0, zorder=3)
        ax.text(s["pct"] + 0.35, i, f"{s['rp']}/{s['n']}", va="center",
                fontsize=8.5, color=t["muted"], zorder=6,
                bbox=dict(facecolor=t["surface"], edgecolor="none",
                          pad=0.8, alpha=0.85))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=9.5, color=t["secondary"])
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.axvline(res["_list_pct_rp"], color=t["primary"], lw=1.0, ls=(0, (4, 3)),
               zorder=4)
    # anchored low, where the 0%-ribosomal datasets leave the panel empty
    ax.text(res["_list_pct_rp"] + 0.3, 1.15,
            f"whole list {res['_list_pct_rp']:.1f}%", fontsize=8.5,
            color=t["primary"], va="center", ha="left")
    ax.set_xlabel("ribosomal proteins (% of dataset)", fontsize=9.5,
                  color=t["secondary"])
    ax.set_xlim(0, max(s["pct"] for s in ds.values()) * 1.26)
    ax.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    style(ax, t)
    handles = [plt.Rectangle((0, 0), 1, 1, color=cf_col),
               plt.Rectangle((0, 0), 1, 1, color=ic_col)]
    leg = ax.legend(handles, ["cell-free lysate", "in-cell"],
                    loc="lower right", frameon=False, fontsize=9.5,
                    borderpad=0, handlelength=1.1, handleheight=1.1)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])
    ax.set_title("Ribosome content is a dataset property, not a system property",
                 fontsize=10.5, color=t["primary"], pad=9, loc="left")

    # -- right: leave-one-out --------------------------------------------
    keys = [k for k in res if not k.startswith("_")][::-1]
    for i, k in enumerate(keys):
        v = res[k]
        n_tr = v["n_translation"]
        c = cf_col if n_tr else t["muted"]
        ax2.barh(i, n_tr, height=0.52, color=c, lw=0, zorder=3)
        if n_tr:
            ax2.text(n_tr + 0.45, i, f"top p = {v['top_translation'][0]['p_value']:.0e}",
                     va="center", fontsize=8.5, color=t["muted"])
        else:
            ax2.text(0.45, i, "no translation or ribosome term significant",
                     va="center", fontsize=9, color=t["primary"], style="italic")
    ax2.set_yticks(range(len(keys)))
    ax2.set_yticklabels([f"{k}\n(n={res[k]['n']}, {res[k]['n_ribosomal']} ribosomal)"
                         for k in keys], fontsize=9.5, color=t["secondary"],
                        linespacing=1.5)
    ax2.set_ylim(-0.7, len(keys) - 0.3)
    ax2.set_xlabel("translation / ribosome terms significant\n"
                   "vs the glycated list as background", fontsize=9.5,
                   color=t["secondary"], linespacing=1.6)
    ax2.set_xlim(0, max(res[k]["n_translation"] for k in keys) * 1.5 + 1)
    ax2.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax2.set_axisbelow(True)
    style(ax2, t)
    ax2.set_title("Drop one dataset and the controlled signal is gone",
                  fontsize=10.5, color=t["primary"], pad=9, loc="left")

    fig.text(0.008, 0.962,
             "The cell-free ribosome signal comes from one dataset, not from the cell-free system",
             fontsize=16, color=t["primary"], weight="bold", ha="left",
             va="top")
    fig.text(0.008, 0.908,
             "\"Cell-free-only\" pools just two datasets, and they disagree: Irshad 2019 is 14.6% ribosomal, Ashour 2020 is 1.7% — a wider gap than\n"
             "cell-free vs in-cell (whole list 3.9%). LEFT: ribosomal share of every contributing dataset. RIGHT: analysis 3 of go_enrichment.py repeated\n"
             "with each cell-free dataset dropped in turn. Removing Irshad 2019 leaves no translation or ribosome term significant at all, so the\n"
             "controlled result is a single-dataset effect and cannot be attributed to cell-free systems in general.",
             fontsize=9.6, color=t["secondary"], ha="left", linespacing=1.55,
             va="top")
    save(fig, stem)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--offline", action="store_true")
    args = ap.parse_args()

    if args.offline:
        if not os.path.exists(CACHE):
            print(f"No cache at {CACHE}; run once without --offline")
            return 1
        res = json.load(open(CACHE, encoding="utf-8"))
        print(f"Loaded cached results from {os.path.relpath(CACHE, ROOT)}")
    else:
        rows = load_rows(SRC)
        print(f"{len(rows)} proteins from {os.path.relpath(SRC, ROOT)}")
        res = run_sensitivity(rows)
        with open(CACHE, "w", encoding="utf-8") as fh:
            json.dump(res, fh)
        write_tsv(res, os.path.join(HERE, "go_sensitivity.tsv"))

    t = THEME["dark" if args.dark else "light"]
    sfx = "-dark" if args.dark else ""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    figure(res, t, os.path.join(HERE, f"go_dataset_sensitivity{sfx}"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
