#!/usr/bin/env python3
"""The manuscript's UpSet figures, drawn with the `upsetplot` package.

    python3 pkg_upset.py [--dark] [--src PATH]

Writes pkg_upset_{studies,ribosomal}.{png,svg} and the two count tables beside
this script. Made in Claude Science (October 2026) and brought into the repo.

Same data, same intersection logic, same validated palette as make_upset.py --
the only change is that the layout engine is upsetplot 0.9 rather than hand-rolled
gridspec.  Needs upsetplot + pandas<3 (0.9.0 breaks on pandas 3 copy-on-write).
"""
import argparse, os, sys, warnings
warnings.filterwarnings("ignore", category=FutureWarning)
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from upsetplot import UpSet, from_memberships

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(os.path.dirname(HERE), "04-data-merged", "mgo-glycated-proteins.tsv")

STUDIES = ["Donnellan 2022", "Irshad 2019", "Ashour 2020", "Zheng 2024", "Alhujaily 2021"]
THEME = {
    "light": dict(surface="#fcfcfb", primary="#0b0b0b", secondary="#52514e", muted="#898781",
                  grid="#e1e0d9", shade="#f1f0ec", dot_off="#e1e0d9",
                  sub="#1c5cab", rest="#86b6ef", cat=["#2a78d6", "#eb6834", "#1baf7a"]),
    "dark":  dict(surface="#1a1a19", primary="#ffffff", secondary="#c3c2b7", muted="#898781",
                  grid="#2c2c2a", shade="#242422", dot_off="#383835",
                  sub="#86b6ef", rest="#1c5cab", cat=["#3987e5", "#d95926", "#199e70"]),
}


def load(src):
    df = pd.read_csv(src, sep="\t", dtype=str).fillna("")
    mem = df["Studies"].apply(lambda s: [x.strip() for x in s.split(";") if x.strip()])
    data = pd.DataFrame({
        "Gene": df["Gene"].values,
        # upsetplot stacks the FIRST category at the top, so the subset of interest
        # is listed LAST -- that anchors it to the baseline, where the shares are
        # comparable across bars by eye (make_upset.py's deliberate choice).
        "class": pd.Categorical(
            ["cytoplasmic ribosomal protein" if r == "yes" else "all other proteins"
             for r in df["Ribosomal"]],
            ["all other proteins", "cytoplasmic ribosomal protein"]),  # last = bottom
        "Evidence": pd.Categorical(df["Evidence"].values, ["in-cell", "both", "cell-free"]),
    })
    return from_memberships(mem, data=data).reorder_levels(STUDIES)


def restyle(axd, t, counts, fig):
    """upsetplot leaves a white-ish default; repaint onto the theme surface."""
    for name, ax in axd.items():
        ax.set_facecolor(t["surface"])
        for sp in ax.spines.values():
            sp.set_color(t["muted"])
        ax.tick_params(colors=t["muted"], labelsize=8.5)
        for lbl in ax.get_xticklabels() + ax.get_yticklabels():
            lbl.set_color(t["secondary"])
        ax.yaxis.label.set_color(t["secondary"])
        ax.xaxis.label.set_color(t["secondary"])
    fig.patch.set_facecolor(t["surface"])


def build(d, t, by, colors, ylabel, title, subtitle, out, figsize,
          annotate_cat=None, annotate_min=None):
    up = UpSet(d, sort_by="cardinality", sort_categories_by=None, show_counts=False,
               intersection_plot_elements=0,          # replaced by the stacked panel
               totals_plot_elements=3, facecolor=t["sub"], other_dots_color=t["dot_off"],
               shading_color=t["shade"], element_size=None)
    up.add_stacked_bars(by=by, colors=colors, elements=10, title=ylabel)
    fig = plt.figure(figsize=figsize, facecolor=t["surface"])
    axd = up.plot(fig=fig)
    ax = axd["extra0"]

    order = list(up.intersections.index)
    totals = [int(up.intersections[c]) for c in order]
    top = max(totals)
    if annotate_cat:
        sc = (d[d[by] == annotate_cat]
              .groupby(level=list(range(d.index.nlevels)), observed=False).size())
        sub_counts = [int(sc.get(c, 0)) for c in order]
    else:
        sub_counts = [0] * len(order)
    for i, v in enumerate(totals):
        ax.text(i, v + top * 0.02, str(v), ha="center", va="bottom",
                fontsize=8.5, color=t["secondary"])
        if annotate_min is not None and sub_counts[i] >= annotate_min:
            ax.text(i, sub_counts[i] + top * 0.012, str(sub_counts[i]), ha="center",
                    va="bottom", fontsize=8.5, color=t["sub"], weight="bold", zorder=200)
    ax.set_ylim(0, top * 1.18)
    ax.yaxis.grid(True, color=t["grid"], lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    # keep upsetplot's own handle->label pairing; only restyle it
    h, lab = ax.get_legend_handles_labels()
    leg = ax.legend(h[::-1], lab[::-1], loc="upper right", fontsize=9.5,
                    frameon=True, facecolor=t["surface"], edgecolor="none", framealpha=1)
    for txt in leg.get_texts():
        txt.set_color(t["secondary"])

    restyle(axd, t, totals, fig)
    tot = axd["totals"]                  # label the bars; gridlines crossed them
    tot.grid(False)
    tot.set_xticks([])
    tot.spines["bottom"].set_visible(False)
    for bar in tot.patches:
        tot.annotate(f"{int(round(bar.get_width()))}",
                     (bar.get_width(), bar.get_y() + bar.get_height() / 2),
                     xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                     fontsize=8.5, color=t["secondary"], annotation_clip=False)
    fig.text(0.005, 1.085, title, fontsize=15.0, weight="bold", color=t["primary"],
             ha="left", va="top")
    fig.text(0.005, 1.025, subtitle, fontsize=9.6, color=t["secondary"], ha="left",
             va="top", linespacing=1.6)
    for ext in ("png", "svg"):
        fig.savefig(f"{out}.{ext}", dpi=190 if ext == "png" else None,
                    facecolor=t["surface"], bbox_inches="tight", pad_inches=0.30)
        print("  wrote", os.path.basename(f"{out}.{ext}"))
    plt.close(fig)


def write_tables(src):
    df = pd.read_csv(src, sep="\t", dtype=str).fillna("")
    df["set"] = df["Studies"].apply(lambda s: tuple(sorted(x.strip() for x in s.split(";"))))
    df["ribo"] = df["Ribosomal"].eq("yes").astype(int)
    system = {"Irshad 2019": "cell-free", "Ashour 2020": "cell-free + in-cell"}
    pct = lambda r, n: round(100 * r / n, 1)

    rows = [(" \u2229 ".join(c), len(c), len(g), g["ribo"].sum(), pct(g["ribo"].sum(), len(g)))
            for c, g in df.groupby("set")]
    rows.sort(key=lambda r: (-r[2], r[0]))
    pd.DataFrame(rows, columns=["combo", "n_studies", "proteins", "ribosomal", "pct_ribosomal"]
                 ).to_csv(os.path.join(HERE, "upset_intersection_counts.csv"), index=False)

    rows = []
    for s in STUDIES:
        g = df[df["set"].apply(lambda c: s in c)]
        rows.append((s, system.get(s, "in-cell"), len(g), g["ribo"].sum(), pct(g["ribo"].sum(), len(g))))
    pd.DataFrame(rows, columns=["study", "system", "proteins", "ribosomal", "pct_ribosomal"]
                 ).to_csv(os.path.join(HERE, "upset_per_study_stats.csv"), index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--src", default=SRC)
    a = ap.parse_args()
    t = THEME["dark" if a.dark else "light"]
    sfx = "-dark" if a.dark else ""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})

    d = load(a.src)
    n_ribo = int((d["class"] == "cytoplasmic ribosomal protein").sum())
    print(f"{len(d)} proteins, {n_ribo} ribosomal, {'dark' if a.dark else 'light'} mode")

    build(d, t, "class", {"cytoplasmic ribosomal protein": t["sub"],
                          "all other proteins": t["rest"]},
          "proteins",
          "Proteins carrying a methylglyoxal adduct, by study",
          f"{len(d):,} proteins from five proteomics studies. Bar height is the number of proteins reported by exactly that\n"
          f"combination of studies; the {'light' if a.dark else 'dark'} segment is how many are cytoplasmic ribosomal proteins.",
          os.path.join(HERE, f"pkg_upset_studies{sfx}"), (14.2, 7.0),
          annotate_cat="cytoplasmic ribosomal protein", annotate_min=5)

    write_tables(a.src)

    dr = d[d["class"] == "cytoplasmic ribosomal protein"]
    dr = dr[dr.index.to_frame().any(axis=1)]
    keep = [s for s in STUDIES if dr.index.to_frame()[s].any()]
    dr = dr.droplevel([s for s in STUDIES if s not in keep])
    n_cf = int((dr["Evidence"] == "cell-free").sum())
    build(dr, t, "Evidence",
          {"in-cell": t["cat"][0], "both": t["cat"][1], "cell-free": t["cat"][2]},
          "ribosomal proteins",
          "The ribosomal signal rests largely on one cell-free dataset",
          f"All {len(dr)} cytoplasmic ribosomal proteins found with an MGO adduct. {n_cf} come only from lysates\n"
          f"spiked with exogenous MG; {len(dr) - n_cf} have in-cell support.",
          os.path.join(HERE, f"pkg_upset_ribosomal{sfx}"), (9.0, 5.8))
    return 0


if __name__ == "__main__":
    sys.exit(main())
