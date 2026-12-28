#!/usr/bin/env python3
"""UpSet plots of MGO-glycated proteins across the five studies.

    python3 05-analysis-upset/make_upset.py
    python3 05-analysis-upset/make_upset.py --dark

Reads 04-data-merged/mgo-glycated-proteins.tsv and writes, beside this script:

    upset_studies.{png,svg}    all proteins x 5 studies; each intersection bar
                               split into its ribosomal and non-ribosomal share
    upset_ribosomal.{png,svg}  the cytoplasmic ribosomal proteins only,
                               bars split by in-cell / cell-free evidence

Hand-rolled rather than via `upsetplot`: it keeps the repo dependency-free and
gives direct control over the subset shading, which is the point of figure 1.

COLOUR. Figure 1 encodes a part-of-whole relationship -- ribosomal proteins are
a subset of each intersection, not a competing category -- so it uses two steps
of ONE hue (ordinal), not two hues. Figure 2's evidence classes are genuinely
separate identities, so they take categorical slots 1-3. Both palettes were run
through the data-viz validator in both modes before being used here; the ordinal
light end sits at step 250, the floor for an ordinal ramp on a light surface.
"""
import argparse
import csv
import os
import sys
from collections import Counter, OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.patches import Rectangle                         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SRC = os.path.join(ROOT, "04-data-merged", "mgo-glycated-proteins.tsv")

# Study order: largest first, so the matrix reads top-to-bottom by contribution.
STUDIES = ["Donnellan 2022", "Irshad 2019", "Ashour 2020",
           "Zheng 2024", "Alhujaily 2021"]

THEME = {
    "light": {
        "surface": "#fcfcfb", "primary": "#0b0b0b", "secondary": "#52514e",
        "muted": "#898781", "grid": "#e1e0d9", "axis": "#c3c2b7",
        "dot_off": "#e1e0d9",
        "sub": "#1c5cab", "rest": "#86b6ef",      # ordinal: subset dark, rest light
        "cat": ["#2a78d6", "#eb6834", "#1baf7a"],  # categorical slots 1-3
    },
    "dark": {
        "surface": "#1a1a19", "primary": "#ffffff", "secondary": "#c3c2b7",
        "muted": "#898781", "grid": "#2c2c2a", "axis": "#383835",
        "dot_off": "#383835",
        "sub": "#86b6ef", "rest": "#1c5cab",      # on dark, the subset is the lighter step
        "cat": ["#3987e5", "#d95926", "#199e70"],
    },
}

GAP = 2.0            # px-equivalent surface gap between stacked segments
BAR_W = 0.62


def load(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def combos(rows):
    """{frozenset(studies): [rows]} -- group proteins by which studies report them."""
    out = OrderedDict()
    for r in rows:
        s = frozenset(x.strip() for x in r["Studies"].split(";") if x.strip())
        out.setdefault(s, []).append(r)
    return out


def style_axes(ax, t):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(t["axis"])
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=t["muted"], labelsize=8.5, length=0)


def draw_matrix(ax, order, sets, t, label_fs=9.5, names=True):
    """Dot matrix: filled dot = study present in this intersection.

    `names=False` when the row labels get their own axis -- drawing them at
    negative x inside this one puts them underneath whatever sits to the left,
    and the totals bars then cover all but the last character.
    """
    n = len(sets)
    for row, s in enumerate(sets):
        y = n - 1 - row
        if row % 2 == 0:                       # zebra band, very light
            ax.add_patch(Rectangle((-0.5, y - 0.5), len(order), 1.0,
                                   color=t["grid"], alpha=0.35, lw=0, zorder=0))
        if names:
            ax.text(-0.85, y, s, ha="right", va="center", fontsize=label_fs,
                    color=t["secondary"])
    for col, combo in enumerate(order):
        members = [n - 1 - sets.index(s) for s in sets if s in combo]
        for row_i, s in enumerate(sets):
            y = n - 1 - row_i
            on = s in combo
            ax.scatter(col, y, s=64, zorder=3,
                       color=t["sub"] if on else t["dot_off"],
                       edgecolors="none")
        if len(members) > 1:
            ax.plot([col, col], [min(members), max(members)],
                    color=t["sub"], lw=2.0, zorder=2, solid_capstyle="round")
    ax.set_xlim(-0.5, len(order) - 0.5)
    ax.set_ylim(-0.5, n - 0.5)
    ax.axis("off")


def stacked_bars(ax, order, parts, colors, t, total_label=True):
    """parts: list of (label, [counts per intersection]) drawn bottom-up."""
    bottoms = [0.0] * len(order)
    for (label, counts), colour in zip(parts, colors):
        for i, v in enumerate(counts):
            if v <= 0:
                continue
            ax.bar(i, v, bottom=bottoms[i], width=BAR_W, color=colour,
                   lw=0, zorder=2)
            bottoms[i] += v
    # 2px surface gap between segments: redraw thin surface-coloured seams
    seam = [0.0] * len(order)
    for (label, counts) in parts[:-1]:
        for i, v in enumerate(counts):
            seam[i] += v
            if v > 0 and seam[i] < bottoms[i]:
                ax.plot([i - BAR_W / 2, i + BAR_W / 2], [seam[i], seam[i]],
                        color=t["surface"], lw=GAP, zorder=3,
                        solid_capstyle="butt")
    if total_label:
        top = max(bottoms) if bottoms else 1
        for i, v in enumerate(bottoms):
            ax.text(i, v + top * 0.02, f"{int(v)}", ha="center", va="bottom",
                    fontsize=8.5, color=t["secondary"])
    return bottoms


def figure_studies(rows, t, out_stem):
    grouped = combos(rows)
    order = sorted(grouped, key=lambda s: (-len(grouped[s]), sorted(s)))
    ribo = [sum(1 for r in grouped[s] if r["Ribosomal"] == "yes") for s in order]
    rest = [len(grouped[s]) - n for s, n in zip(order, ribo)]
    totals = Counter()
    for r in rows:
        for s in r["Studies"].split(";"):
            totals[s.strip()] += 1

    # Row labels get a column of their own, between the totals and the matrix.
    fig = plt.figure(figsize=(13.6, 7.6), facecolor=t["surface"])
    gs = fig.add_gridspec(2, 3, width_ratios=[1.05, 0.66, 5.0],
                          height_ratios=[2.5, 1.5], wspace=0.02, hspace=0.06,
                          left=0.012, right=0.985, top=0.845, bottom=0.09)
    ax_bar = fig.add_subplot(gs[0, 2], facecolor=t["surface"])
    ax_mat = fig.add_subplot(gs[1, 2], facecolor=t["surface"])
    ax_names = fig.add_subplot(gs[1, 1], facecolor=t["surface"])
    ax_tot = fig.add_subplot(gs[1, 0], facecolor=t["surface"])

    # Ribosomal segment first, so it is anchored to the baseline: every bar's
    # subset then starts at zero and the shares are comparable by eye across
    # intersections, which they are not when the subset floats on top.
    tops = stacked_bars(ax_bar, order, [("ribosomal", ribo), ("other", rest)],
                        [t["sub"], t["rest"]], t)
    ax_bar.set_ylim(0, max(tops) * 1.16)
    ax_bar.set_xlim(-0.5, len(order) - 0.5)
    ax_bar.set_xticks([])
    ax_bar.yaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax_bar.set_axisbelow(True)
    style_axes(ax_bar, t)
    ax_bar.spines["bottom"].set_visible(False)
    ax_bar.set_ylabel("proteins", fontsize=9.5, color=t["secondary"], labelpad=8)

    # Label the ribosomal share where it is big enough to matter. Drawn in the
    # accent colour just above its segment, not in white inside it -- on the
    # 571 bar that segment is a 9-protein sliver and white text vanished.
    for i, s in enumerate(order):
        if ribo[i] >= 5:
            ax_bar.text(i, ribo[i] + max(tops) * 0.012, f"{ribo[i]}",
                        ha="center", va="bottom", fontsize=8.5,
                        color=t["sub"], zorder=4, weight="bold")

    draw_matrix(ax_mat, order, STUDIES, t, names=False)

    ax_names.set_xlim(0, 1)
    ax_names.set_ylim(-0.5, len(STUDIES) - 0.5)
    ax_names.axis("off")
    for row, s in enumerate(STUDIES):
        ax_names.text(0.97, len(STUDIES) - 1 - row, s, ha="right", va="center",
                      fontsize=9.5, color=t["secondary"])

    ax_tot.barh(range(len(STUDIES)), [totals[s] for s in reversed(STUDIES)],
                color=t["rest"], height=BAR_W, lw=0, zorder=2)
    for i, s in enumerate(reversed(STUDIES)):
        ax_tot.text(totals[s] + max(totals.values()) * 0.03, i, f"{totals[s]}",
                    ha="left", va="center", fontsize=8.5, color=t["secondary"])
    ax_tot.set_ylim(-0.5, len(STUDIES) - 0.5)
    ax_tot.set_xlim(max(totals.values()) * 1.30, 0)
    ax_tot.axis("off")
    ax_tot.text(1.0, 1.0, "proteins per study", transform=ax_tot.transAxes,
                ha="right", va="bottom", fontsize=8.5, color=t["muted"])

    fig.text(0.005, 0.955, "Proteins carrying a methylglyoxal adduct, by study",
             fontsize=15.5, color=t["primary"], weight="bold", ha="left")
    fig.text(0.005, 0.905,
             f"{len(rows):,} proteins from five proteomics studies. Bar height is the number of proteins reported by exactly "
             f"that combination of studies;\nthe {'light' if t is THEME['dark'] else 'dark'} segment is how many are cytoplasmic ribosomal proteins.",
             fontsize=9.8, color=t["secondary"], ha="left", linespacing=1.5)

    handles = [Rectangle((0, 0), 1, 1, color=t["sub"]),
               Rectangle((0, 0), 1, 1, color=t["rest"])]
    leg = ax_bar.legend(handles, ["cytoplasmic ribosomal protein", "all other proteins"],
                        loc="upper right", frameon=False, fontsize=9.5,
                        handlelength=1.1, handleheight=1.1, borderpad=0)
    for txt in leg.get_texts():
        txt.set_color(t["secondary"])

    five = [r["Gene"] for r in grouped[order[[len(s) for s in order].index(5)]]] \
        if any(len(s) == 5 for s in order) else []
    if five:
        idx = [i for i, s in enumerate(order) if len(s) == 5][0]
        ax_bar.annotate("in all five studies:\n" + ", ".join(sorted(five)),
                        xy=(idx, tops[idx]), xytext=(idx - 3.4, max(tops) * 0.42),
                        fontsize=9, color=t["secondary"], ha="left",
                        arrowprops=dict(arrowstyle="-", color=t["axis"], lw=1.0,
                                        connectionstyle="arc3,rad=-0.25"))
    save(fig, out_stem)


def figure_ribosomal(rows, t, out_stem):
    ribo_rows = [r for r in rows if r["Ribosomal"] == "yes"]
    grouped = combos(ribo_rows)
    order = sorted(grouped, key=lambda s: (-len(grouped[s]), sorted(s)))
    classes = ["in-cell", "both", "cell-free"]
    parts = [(c, [sum(1 for r in grouped[s] if r["Evidence"] == c) for s in order])
             for c in classes]
    present = [s for s in STUDIES if any(s in c for c in order)]

    fig = plt.figure(figsize=(10.6, 6.4), facecolor=t["surface"])
    gs = fig.add_gridspec(2, 1, height_ratios=[2.3, 1.2], hspace=0.06,
                          left=0.135, right=0.985, top=0.82, bottom=0.10)
    ax_bar = fig.add_subplot(gs[0], facecolor=t["surface"])
    ax_mat = fig.add_subplot(gs[1], facecolor=t["surface"])

    tops = stacked_bars(ax_bar, order, parts, t["cat"], t)
    ax_bar.set_ylim(0, max(tops) * 1.20)
    ax_bar.set_xlim(-0.5, len(order) - 0.5)
    ax_bar.set_xticks([])
    ax_bar.yaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax_bar.set_axisbelow(True)
    style_axes(ax_bar, t)
    ax_bar.spines["bottom"].set_visible(False)
    ax_bar.set_ylabel("ribosomal proteins", fontsize=9.5, color=t["secondary"],
                      labelpad=8)

    draw_matrix(ax_mat, order, present, t)

    handles = [Rectangle((0, 0), 1, 1, color=c) for c in t["cat"]]
    leg = ax_bar.legend(handles, ["in-cell only", "both", "cell-free only"],
                        loc="upper right", frameon=False, fontsize=9.5,
                        handlelength=1.1, handleheight=1.1, borderpad=0)
    for txt in leg.get_texts():
        txt.set_color(t["secondary"])

    n_cf = sum(1 for r in ribo_rows if r["Evidence"] == "cell-free")
    fig.text(0.005, 0.945,
             "The ribosomal signal rests largely on one cell-free dataset",
             fontsize=15.5, color=t["primary"], weight="bold", ha="left")
    fig.text(0.005, 0.885,
             f"All {len(ribo_rows)} cytoplasmic ribosomal proteins found with an MGO adduct. "
             f"{n_cf} come only from lysates spiked with exogenous MG,\n"
             f"not from adducts formed in living cells; {len(ribo_rows) - n_cf} have in-cell support.",
             fontsize=9.8, color=t["secondary"], ha="left", linespacing=1.5)
    save(fig, out_stem)


def save(fig, stem):
    for ext in ("png", "svg"):
        path = f"{stem}.{ext}"
        fig.savefig(path, dpi=200 if ext == "png" else None,
                    facecolor=fig.get_facecolor(), bbox_inches="tight",
                    pad_inches=0.30)
        print("  wrote", os.path.relpath(path, ROOT))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dark", action="store_true", help="render the dark-mode variant")
    ap.add_argument("--src", default=SRC)
    args = ap.parse_args()

    if not os.path.exists(args.src):
        print(f"Missing {args.src} -- run merge_final_datasets.py first")
        return 1
    rows = load(args.src)
    mode = "dark" if args.dark else "light"
    t = THEME[mode]
    suffix = "-dark" if args.dark else ""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})

    print(f"{len(rows)} proteins, {mode} mode")
    figure_studies(rows, t, os.path.join(HERE, f"upset_studies{suffix}"))
    figure_ribosomal(rows, t, os.path.join(HERE, f"upset_ribosomal{suffix}"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
