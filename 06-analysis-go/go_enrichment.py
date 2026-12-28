#!/usr/bin/env python3
"""GO over-representation analysis of the MGO-glycated protein list.

    python3 06-analysis-go/go_enrichment.py            # fetch + analyse + plot
    python3 06-analysis-go/go_enrichment.py --dark     # dark-mode figures
    python3 06-analysis-go/go_enrichment.py --offline  # re-plot from cached results

Reads 04-data-merged/mgo-glycated-proteins.tsv and queries g:Profiler
(g:SCS-corrected over-representation) for GO:BP / GO:CC / GO:MF and Reactome.

THE BACKGROUND IS THE WHOLE ANALYSIS. Mass-spectrometry proteomics is
abundance-biased: the most abundant proteins in a cell are the easiest to
detect, and ribosomal proteins are among the most abundant there is. Testing
the glycated list against the whole genome therefore measures *detectability*
as much as glycation, and "cytosolic ribosome" will come out enriched in almost
any MS-derived protein list. So three analyses are run, and only the third
controls for it:

  1. FULL     all glycated proteins vs the annotated genome.
              Descriptive. Reports what the list looks like; NOT evidence that
              glycation targets these processes.
  2. SPLIT    in-cell-supported vs cell-free-only, each vs the genome. Same
              bias applies to both, so the *difference* between them is
              informative even though neither column is alone.
  3. WITHIN   cell-free-only vs a CUSTOM BACKGROUND of all glycated
              proteins. This asks the sharp question: among proteins that
              carry an MGO adduct, is the cell-free-only subset specifically
              enriched for ribosome terms? Abundance bias is shared by query
              and background here, so it largely cancels. If ribosome terms
              survive analysis 3, that is the artifact signal. It comes from
              one dataset, not from cell-free systems: see go_sensitivity.py.
"""
import argparse
import csv
import json
import os
import re
import sys
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "04-data-merged", "mgo-glycated-proteins.tsv")
CACHE = os.path.join(HERE, "gprofiler_results.json")
API = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
SOURCES = ["GO:BP", "GO:CC", "GO:MF", "REAC"]

# Terms the project is actually asking about. Matched on the term name so a
# renamed GO id still lands in the right bucket.
TRANSLATION_RE = re.compile(
    r"ribosom|translat|polysom|peptide chain|eukaryotic initiation|"
    r"elongation factor|rRNA|nonsense.mediated|tRNA aminoacyl", re.I)

THEME = {
    "light": {"surface": "#fcfcfb", "primary": "#0b0b0b", "secondary": "#52514e",
              "muted": "#898781", "grid": "#e1e0d9", "axis": "#c3c2b7",
              "cat": ["#2a78d6", "#eb6834", "#1baf7a"], "accent": "#1c5cab"},
    "dark":  {"surface": "#1a1a19", "primary": "#ffffff", "secondary": "#c3c2b7",
              "muted": "#898781", "grid": "#2c2c2a", "axis": "#383835",
              "cat": ["#3987e5", "#d95926", "#199e70"], "accent": "#86b6ef"},
}
SRC_LABEL = {"GO:BP": "biological process", "GO:CC": "cellular component",
             "GO:MF": "molecular function", "REAC": "Reactome pathway"}


def load_rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gprofiler(query, background=None, sources=SOURCES, timeout=180):
    """POST to g:Profiler. `query` may be a list or {name: [ids]}."""
    payload = {
        "organism": "hsapiens", "query": query, "sources": sources,
        "user_threshold": 0.05, "significance_threshold_method": "g_SCS",
        "no_evidences": True, "all_results": False, "ordered": False,
    }
    if background:
        payload["background"] = background
        payload["domain_scope"] = "custom"
    req = urllib.request.Request(
        API, data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json",
                 "User-Agent": "python-urllib"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return json.load(fh)


def run_all(rows):
    all_acc = [r["Entry"] for r in rows]
    incell = [r["Entry"] for r in rows if r["Evidence"] in ("in-cell", "both")]
    cellfree = [r["Entry"] for r in rows if r["Evidence"] == "cell-free"]
    print(f"  full {len(all_acc)} | in-cell-supported {len(incell)} | "
          f"cell-free-only {len(cellfree)}")

    out = {}
    print("  [1/3] full list vs genome...")
    reply = gprofiler(all_acc)
    out["full"] = reply["result"]
    out["_gprofiler_version"] = reply["meta"]["version"]
    print(f"        g:Profiler data version {out['_gprofiler_version']}")
    print(f"        {len(out['full'])} significant terms")

    print("  [2/3] in-cell vs cell-free, each vs genome...")
    out["split"] = gprofiler({"in-cell-supported": incell,
                              "cell-free-only": cellfree})["result"]
    print(f"        {len(out['split'])} significant term-query pairs")

    print("  [3/3] cell-free-only vs the glycated list as background...")
    out["within"] = gprofiler(cellfree, background=all_acc)["result"]
    print(f"        {len(out['within'])} significant terms")

    out["_sizes"] = {"full": len(all_acc), "in-cell-supported": len(incell),
                     "cell-free-only": len(cellfree)}
    return out


def write_top_csv(res, path, n_top=22, min_size=10, max_size=500):
    """Input of the manuscript figure (fig_go.R)."""
    kept = [x for x in res["full"] if min_size <= x["term_size"] <= max_size]
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["term", "source", "neglog10p", "found", "term_size",
                    "translation", "n_proteins"])
        for x in sorted(kept, key=lambda x: x["p_value"])[:n_top]:
            w.writerow([x["name"], SRC_LABEL[x["source"]], neglog(x["p_value"]),
                        x["intersection_size"], x["term_size"],
                        bool(TRANSLATION_RE.search(x["name"])),
                        res["_sizes"]["full"]])
    print("  wrote", os.path.relpath(path, ROOT))


def write_tsv(res, path):
    cols = ["analysis", "query", "source", "term_id", "term_name", "p_value",
            "term_size", "query_size", "intersection_size", "precision",
            "recall", "translation_related"]
    n = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for analysis in ("full", "split", "within"):
            for t in sorted(res[analysis], key=lambda x: x["p_value"]):
                w.writerow({
                    "analysis": analysis, "query": t.get("query", "query_1"),
                    "source": t["source"], "term_id": t["native"],
                    "term_name": t["name"], "p_value": f"{t['p_value']:.3e}",
                    "term_size": t["term_size"], "query_size": t["query_size"],
                    "intersection_size": t["intersection_size"],
                    "precision": f"{t.get('precision', 0):.4f}",
                    "recall": f"{t.get('recall', 0):.4f}",
                    "translation_related": "yes" if TRANSLATION_RE.search(t["name"]) else "",
                })
                n += 1
    print(f"  wrote {os.path.relpath(path, ROOT)} ({n} rows)")


# ------------------------------------------------------------------ figures
def style(ax, t):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(t["axis"])
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=t["muted"], labelsize=9, length=0)


def neglog(p):
    import math
    return -math.log10(max(p, 1e-300))


def fig_top_terms(res, t, stem, n_top=22, min_size=10, max_size=500):
    """Top terms, restricted to an informative term size.

    Ranking the raw output by p-value returns only the enormous parent terms --
    `cytoplasm` (12,601 genes), `organelle`, `intracellular anatomical
    structure`. They have the smallest p-values because they are nearly the
    whole proteome, and they say nothing: every protein list is 'in the
    cytoplasm'. Capping term size at `max_size` is the standard fix and is what
    lets the specific terms, translation among them, become visible at all.
    """
    kept = [x for x in res["full"] if min_size <= x["term_size"] <= max_size]
    terms = sorted(kept, key=lambda x: x["p_value"])[:n_top][::-1]
    srcs = sorted({x["source"] for x in terms},
                  key=["GO:BP", "GO:CC", "GO:MF", "REAC"].index)
    palette = dict(zip(["GO:BP", "GO:CC", "GO:MF"], t["cat"]))
    palette["REAC"] = t["muted"]
    colour = {s: palette[s] for s in srcs}

    fig, ax = plt.subplots(figsize=(12.4, 9.4), facecolor=t["surface"])
    fig.subplots_adjust(left=0.40, right=0.965, top=0.825, bottom=0.075)
    ax.set_facecolor(t["surface"])
    sizes = [max(28, min(430, x["intersection_size"] * 1.5)) for x in terms]
    for i, (x, s) in enumerate(zip(terms, sizes)):
        ax.scatter(neglog(x["p_value"]), i, s=s, zorder=3, edgecolors="none",
                   color=colour.get(x["source"], t["muted"]))
    ax.set_yticks(list(range(len(terms))))
    labels = []
    for x in terms:
        nm = x["name"] if len(x["name"]) <= 46 else x["name"][:45] + "…"
        labels.append(nm)
    ax.set_yticklabels(labels, fontsize=9.5)
    for tick, x in zip(ax.get_yticklabels(), terms):
        hit = bool(TRANSLATION_RE.search(x["name"]))
        tick.set_color(t["primary"] if hit else t["secondary"])
        tick.set_fontweight("bold" if hit else "normal")
    xmax = max(neglog(x["p_value"]) for x in terms)
    ax.set_xlim(0, xmax * 1.13)
    for i, x in enumerate(terms):
        ax.text(neglog(x["p_value"]) + xmax * 0.028, i,
                f"{x['intersection_size']}/{x['term_size']}",
                va="center", fontsize=8.5, color=t["muted"])
    ax.set_ylim(-0.8, len(terms) - 0.2)
    ax.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    style(ax, t)
    ax.set_xlabel("$-\\log_{10}$ corrected p", fontsize=9.5, color=t["secondary"])

    handles = [plt.Line2D([], [], marker="o", ls="", ms=8, color=colour[s]) for s in srcs]
    leg = ax.legend(handles, [SRC_LABEL[s] for s in srcs], loc="lower right",
                    frameon=False, fontsize=9.5, borderpad=0)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])

    n_tr = sum(1 for x in terms if TRANSLATION_RE.search(x["name"]))
    fig.text(0.008, 0.965,
             f"Ribosome and translation terms are {n_tr} of the top {len(terms)}",
             fontsize=16, color=t["primary"], weight="bold", ha="left", va="top")
    fig.text(0.008, 0.925,
             f"Top {n_top} enriched terms for all {res['_sizes']['full']} proteins carrying an MGO adduct "
             f"(g:Profiler, g:SCS-corrected), restricted to terms of {min_size}–{max_size} genes — larger ones are\n"
             f"parents like 'cytoplasm' that every protein list hits. Numbers are proteins found / term size; "
             f"translation- and ribosome-related terms are bold.\nCaveat: tested against the whole genome, and mass spectrometry finds abundant "
             f"proteins most easily, so an abundant complex like the ribosome is\nexpected to surface here whether or not it is preferentially glycated. "
             f"glycation_propensity.py tests that directly.",
             fontsize=9.6, color=t["secondary"], ha="left", linespacing=1.55, va="top")
    save(fig, stem)


def fig_contrast(res, t, stem, n_top=16):
    """The controlled comparison: does the ribosome signal track the cell-free
    system? Left, each subset vs the genome; right, cell-free vs the glycated
    list itself as background."""
    split = {}
    for x in res["split"]:
        split.setdefault(x["query"], {})[x["native"]] = x
    incell, cellfree = split.get("in-cell-supported", {}), split.get("cell-free-only", {})

    union = {}
    for d in (incell, cellfree):
        for k, v in d.items():
            if TRANSLATION_RE.search(v["name"]):
                union[k] = v["name"]
    ranked = sorted(union, key=lambda k: -max(
        neglog(incell[k]["p_value"]) if k in incell else 0,
        neglog(cellfree[k]["p_value"]) if k in cellfree else 0))[:n_top][::-1]

    fig, axes = plt.subplots(1, 2, figsize=(14.2, 8.2), facecolor=t["surface"],
                             gridspec_kw={"width_ratios": [1.45, 1], "wspace": 0.055})
    fig.subplots_adjust(left=0.325, right=0.975, top=0.80, bottom=0.085)
    ax, ax2 = axes
    for a in axes:
        a.set_facecolor(t["surface"])

    h = 0.36
    for i, k in enumerate(ranked):
        for d, off, c in ((incell, h / 2, t["cat"][0]), (cellfree, -h / 2, t["cat"][1])):
            v = neglog(d[k]["p_value"]) if k in d else 0.0
            if v > 0:
                a = ax
                a.barh(i + off, v, height=h, color=c, lw=0, zorder=3)
                a.text(v + 0.6, i + off, f"{d[k]['intersection_size']}", va="center",
                       fontsize=8, color=t["muted"])
    ax.set_yticks(range(len(ranked)))
    ax.set_yticklabels([union[k] if len(union[k]) <= 44 else union[k][:43] + "…"
                        for k in ranked], fontsize=9.5, color=t["secondary"])
    ax.set_ylim(-0.7, len(ranked) - 0.3)
    ax.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    style(ax, t)
    ax.set_xlabel("$-\\log_{10}$ corrected p   (vs whole genome)", fontsize=9.5,
                  color=t["secondary"])
    handles = [plt.Rectangle((0, 0), 1, 1, color=t["cat"][0]),
               plt.Rectangle((0, 0), 1, 1, color=t["cat"][1])]
    leg = ax.legend(handles,
                    [f"in-cell-supported (n={res['_sizes']['in-cell-supported']})",
                     f"cell-free-only (n={res['_sizes']['cell-free-only']})"],
                    loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2,
                    frameon=False, fontsize=9.5, borderpad=0,
                    handlelength=1.1, handleheight=1.1)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])

    within = {x["native"]: x for x in res["within"]}
    for i, k in enumerate(ranked):
        v = neglog(within[k]["p_value"]) if k in within else 0.0
        if v > 0:
            ax2.barh(i, v, height=h * 1.5, color=t["cat"][1], lw=0, zorder=3)
            ax2.text(v + 0.15, i, f"{within[k]['intersection_size']}", va="center",
                     fontsize=8, color=t["muted"])
    ax2.set_yticks(range(len(ranked)))
    ax2.set_yticklabels([])
    ax2.set_ylim(-0.7, len(ranked) - 0.3)
    ax2.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax2.set_axisbelow(True)
    style(ax2, t)
    ax2.set_xlabel("$-\\log_{10}$ p   (vs the glycated list)", fontsize=9.5,
                   color=t["secondary"])
    ax2.set_title("controlled for detectability", fontsize=9.5, color=t["primary"],
                  pad=8, loc="left")
    if not any(k in within for k in ranked):
        ax2.text(0.5, 0.5, "no term significant\nagainst this background",
                 transform=ax2.transAxes, ha="center", va="center",
                 fontsize=10.5, color=t["muted"], linespacing=1.6)
        ax2.set_xlim(0, 1)

    fig.text(0.008, 0.975, "Ribosome terms are strongest in the cell-free-only subset",
             fontsize=16, color=t["primary"], weight="bold", ha="left", va="top")
    fig.text(0.008, 0.93,
             "Translation- and ribosome-related terms only. LEFT: each evidence subset against the whole genome — both are abundance-biased, "
             f"so compare the two bars,\nnot their absolute height. RIGHT: the cell-free-only subset against the {res['_sizes']['full']:,} glycated proteins themselves as background, "
             "so detectability is shared\nby query and background and largely cancels. A term still significant on the right is enriched in the cell-free data beyond what "
             "being glycated explains.\nThat excess comes from one dataset, Irshad 2019, not from cell-free systems in general (see go_dataset_sensitivity).",
             fontsize=9.6, color=t["secondary"], ha="left", linespacing=1.55, va="top")
    save(fig, stem)


def save(fig, stem):
    for ext in ("png", "svg"):
        p = f"{stem}.{ext}"
        fig.savefig(p, dpi=200 if ext == "png" else None,
                    facecolor=fig.get_facecolor(), bbox_inches="tight",
                    pad_inches=0.30)
        print("  wrote", os.path.relpath(p, ROOT))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--offline", action="store_true",
                    help="re-plot from gprofiler_results.json without querying")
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
        res = run_all(rows)
        with open(CACHE, "w", encoding="utf-8") as fh:
            json.dump(res, fh)
    write_tsv(res, os.path.join(HERE, "go_enrichment.tsv"))
    write_top_csv(res, os.path.join(HERE, "go_top.csv"))

    t = THEME["dark" if args.dark else "light"]
    sfx = "-dark" if args.dark else ""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    fig_top_terms(res, t, os.path.join(HERE, f"go_top_terms{sfx}"))
    fig_contrast(res, t, os.path.join(HERE, f"go_translation_contrast{sfx}"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
