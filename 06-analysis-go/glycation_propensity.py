#!/usr/bin/env python3
"""Are ribosomal proteins PRONE to glycation, or just abundant?

    python3 06-analysis-go/glycation_propensity.py --fit    # refit, then plot
    python3 06-analysis-go/glycation_propensity.py [--dark]  # plot from cache

Refitting needs pandas and statsmodels (the Claude Science `go-network`
environment has both); plotting from the cache needs only matplotlib.

The GO and STRING analyses both put the ribosome first, but neither can
separate "preferentially glycated" from "easy to detect": mass spectrometry
finds abundant proteins, and ribosomal proteins are among the most abundant
and the most Arg/Lys-rich in the cell -- exactly the residues MGO attacks
(MG-H1 on arginine, CEL on lysine).

This script tests the question directly instead of caveating it. For every
reviewed human protein with a PaxDb abundance value (n = 18,470) it fits

    P(glycated) ~ log10 abundance + %Arg + %Lys + log10 length

and then asks whether being a cytoplasmic ribosomal protein adds anything on
top. The ribosomal set is the project's reference (rp-script/), NOT the glycated list, so
the test is not circular. 82 of its 84 proteins can be tested: RPL41 has no
abundance value and RPL9 shares its UniProt entry with other genes.

Until December 2026 the set was any gene matching RPS/RPL + digit. That made 100
"ribosomal" proteins, 18 of them wrong: ten S6 kinases (RPS6KA1, RPS6KB1, ...),
seven paralogs or binding partners outside the reference, and an RPL36
alternative-frame peptide. None was glycated, so they diluted the excess.

Result: with all studies pooled, ribosomal proteins are 3.0x more likely to be
glycated than abundance and composition predict (p = 1e-5). But that excess
rests entirely on Irshad 2019 -- drop it and the odds ratio falls to 1.02
(p = 0.94), i.e. ribosomal proteins are glycated at exactly the rate their
abundance and composition predict.

Inputs:
  - inputs/human_proteome.tsv  UniProt reviewed human proteome (October 2026)
  - inputs/paxdb_human.txt     PaxDb 9606 WHOLE_ORGANISM integrated abundance
  - rp-script/human_ribosomal_proteins.csv
  - 04-data-merged/mgo-glycated-proteins.tsv
"""
import argparse
import csv
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from go_enrichment import THEME, SRC, load_rows, save, style, ROOT                # noqa: E402

CACHE = os.path.join(HERE, "glycation_model.json")


STUDIES = ["Irshad 2019", "Donnellan 2022", "Ashour 2020", "Zheng 2024",
           "Alhujaily 2021"]


def fit():
    """Fit the model with all studies, then with each one left out."""
    import pandas as pd
    import statsmodels.formula.api as smf

    prot = pd.read_csv(os.path.join(HERE, "inputs", "human_proteome.tsv"),
                       sep="\t").dropna(subset=["Sequence"])
    pax = pd.read_csv(os.path.join(HERE, "inputs", "paxdb_human.txt"), sep="\t",
                      comment="#", names=["gene", "string_id", "abundance"])
    prot["abundance"] = prot["Gene Names (primary)"].map(
        pax.groupby("gene")["abundance"].max())
    df = prot[prot["abundance"] > 0].copy()
    df["log_abundance"] = np.log10(df["abundance"])
    df["log_length"] = np.log10(df["Length"])
    for aa in "RK":
        df["pct" + aa] = df["Sequence"].str.count(aa) / df["Length"] * 100
    with open(os.path.join(ROOT, "rp-script", "human_ribosomal_proteins.csv"),
              newline="", encoding="utf-8") as fh:
        ref = {r["UniProt_ID"].strip() for r in csv.DictReader(fh)}
    df["rp"] = df["Entry"].isin(ref).astype(int)
    is_rp = df["rp"] == 1
    rows = load_rows(SRC)
    base = "glycated ~ log_abundance + pctR + pctK + log_length"

    forest = []
    for drop in [None] + STUDIES:
        keep = {r["Entry"] for r in rows
                if {s.strip() for s in r["Studies"].split(";")} - {drop}}
        df["glycated"] = df["Entry"].isin(keep).astype(int)
        b = smf.logit(base, data=df).fit(disp=0)
        f = smf.logit(base + " + rp", data=df).fit(disp=0)
        coef, se = f.params["rp"], f.bse["rp"]
        forest.append({
            "label": f"without {drop}" if drop else "all studies",
            "or": float(np.exp(coef)), "lo": float(np.exp(coef - 1.96 * se)),
            "hi": float(np.exp(coef + 1.96 * se)), "p": float(f.pvalues["rp"]),
            "is_all": drop is None, "n_glycated": int(df["glycated"].sum()),
            "obs": int(df.loc[is_rp, "glycated"].sum()),
            "exp": float(b.predict(df)[is_rp].sum())})
        if drop is None:
            model = {"or_abundance": float(np.exp(b.params["log_abundance"])),
                     "or_pctR": float(np.exp(b.params["pctR"])),
                     "or_pctK": float(np.exp(b.params["pctK"])),
                     "n_universe": len(df), "n_rp": int(is_rp.sum()),
                     "n_rp_ref": len(ref), "n_rp_gly": forest[0]["obs"]}
            edges = np.quantile(df["log_abundance"], np.linspace(0, 1, 13))
            edges[0] -= 1e-6
            edges[-1] += 1e-6
            curve = []
            for _, g in df.groupby(pd.cut(df["log_abundance"], edges, labels=False)):
                rp, other = g[g["rp"] == 1], g[g["rp"] == 0]
                curve.append({
                    "x": float(g["log_abundance"].median()),
                    "rate_other": float(other["glycated"].mean()), "n_other": len(other),
                    "rate_rp": float(rp["glycated"].mean()) if len(rp) else None,
                    "n_rp": len(rp)})

    with open(CACHE, "w", encoding="utf-8") as fh:
        json.dump({"forest": forest, "curve": curve, "model": model}, fh, indent=1)
    with open(os.path.join(HERE, "ribosomal_excess_sensitivity.csv"), "w",
              newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["dropped", "n_glycated", "RP_obs", "RP_exp", "obs_over_exp",
                    "OR", "CI_low", "CI_high", "p"])
        for f in forest:
            w.writerow([f["label"].replace("without ", ""), f["n_glycated"], f["obs"],
                        round(f["exp"], 1), round(f["obs"] / f["exp"], 2),
                        round(f["or"], 2), round(f["lo"], 2), round(f["hi"], 2),
                        f"{f['p']:.2g}"])


def figure(d, t, stem):
    forest, curve, mod = d["forest"], d["curve"], d["model"]
    fig, axes = plt.subplots(1, 2, figsize=(14.6, 7.0), facecolor=t["surface"],
                             gridspec_kw={"width_ratios": [1, 1.1],
                                          "wspace": 0.26})
    fig.subplots_adjust(left=0.075, right=0.975, top=0.735, bottom=0.115)
    ax, ax2 = axes
    for a in axes:
        a.set_facecolor(t["surface"])

    # ---- left: glycation rate vs abundance -----------------------------
    x = [c["x"] for c in curve]
    ax.plot(x, [100 * c["rate_other"] for c in curve], "-o", color=t["cat"][0],
            lw=1.8, ms=5, zorder=3, label="all other proteins (by abundance bin)")
    # nearly all ribosomal proteins fall in the top bin; drawing a line
    # through the near-empty low-abundance bins would invent a trend from
    # 1-7 proteins each, so only well-populated bins are marked.
    rp = [c for c in curve if c["rate_rp"] is not None and c["n_rp"] >= 20]
    ax.plot([c["x"] for c in rp], [100 * c["rate_rp"] for c in rp], "D",
            color=t["cat"][1], ms=10, zorder=5, markeredgecolor=t["surface"],
            markeredgewidth=1.2, label="cytoplasmic ribosomal proteins")
    for c in rp:
        ax.annotate(f"{c['n_rp']} of {mod['n_rp']} ribosomal proteins\nsit in this bin",
                    xy=(c["x"], 100 * c["rate_rp"]),
                    xytext=(-14, -6), textcoords="offset points",
                    ha="right", va="top", fontsize=8.8, color=t["cat"][1],
                    linespacing=1.6)
    ax.set_xlabel("protein abundance  ($\\log_{10}$ ppm, PaxDb)", fontsize=9.5,
                  color=t["secondary"])
    ax.set_ylabel("% of proteins found glycated", fontsize=9.5,
                  color=t["secondary"])
    ax.yaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.margins(0.05)
    style(ax, t)
    leg = ax.legend(frameon=False, fontsize=9.5, loc="upper left", borderpad=0)
    for tx in leg.get_texts():
        tx.set_color(t["secondary"])
    ax.set_title("Abundance explains most of it", fontsize=10.5,
                 color=t["primary"], pad=9, loc="left")
    ax.text(0.03, 0.56,
            f"odds of glycation rise {mod['or_abundance']:.1f}$\\times$\nper 10$\\times$ abundance",
            transform=ax.transAxes, ha="left", va="center", fontsize=8.8,
            color=t["muted"], linespacing=1.6)

    # ---- right: leave-one-study-out forest -----------------------------
    ys = list(range(len(forest)))[::-1]
    for y, f in zip(ys, forest):
        sig = f["lo"] > 1
        c = t["cat"][1] if f["is_all"] else (t["cat"][0] if sig else t["muted"])
        ax2.plot([f["lo"], f["hi"]], [y, y], color=c, lw=2.0, zorder=3,
                 solid_capstyle="round")
        ax2.plot([f["or"]], [y], "o", color=c, ms=9 if f["is_all"] else 7,
                 zorder=4, markeredgecolor=t["surface"], markeredgewidth=1.0)
        ax2.text(f["hi"] * 1.09, y,
                 f"{f['obs']} vs {f['exp']:.0f} expected   p = {f['p']:.2g}",
                 va="center", fontsize=8.5,
                 color=t["primary"] if not sig else t["muted"])
    ax2.axvline(1.0, color=t["primary"], lw=1.0, ls=(0, (4, 3)), zorder=2)
    ax2.set_yticks(ys)
    ax2.set_yticklabels([f["label"] for f in forest], fontsize=9.5,
                        color=t["secondary"])
    ax2.set_ylim(-0.7, len(forest) - 0.3)
    ax2.set_xscale("log")
    ax2.set_xlim(0.4, 26)
    ax2.set_xticks([0.5, 1, 2, 5, 10])
    ax2.set_xticklabels(["0.5$\\times$", "1$\\times$", "2$\\times$",
                         "5$\\times$", "10$\\times$"])
    ax2.set_xlabel("ribosomal odds of glycation, after controlling for\n"
                   "abundance, %Arg, %Lys and length   (95% CI)",
                   fontsize=9.5, color=t["secondary"], linespacing=1.6)
    ax2.xaxis.grid(True, color=t["grid"], lw=0.8, zorder=0)
    ax2.set_axisbelow(True)
    style(ax2, t)
    ax2.set_title("The excess rests on one study", fontsize=10.5,
                  color=t["primary"], pad=9, loc="left")

    fig.text(0.008, 0.965,
             "Ribosomes are heavily glycated because they are abundant — the extra enrichment comes from one study",
             fontsize=15.5, color=t["primary"], weight="bold", ha="left",
             va="top")
    fig.text(0.008, 0.905,
             f"Logistic model over {mod['n_universe']:,} reviewed human proteins with a PaxDb abundance value. The ribosomal set ({mod['n_rp']} of the {mod['n_rp_ref']} reference ribosomal proteins,\n"
             f"{mod['n_rp_gly']} of them glycated) is defined independently, not from the glycated list, so the test is not circular. LEFT: glycation is overwhelmingly a\n"
             "function of abundance, and Arg and Lys content add on top of it, as MGO chemistry predicts. RIGHT: the ribosome-specific excess that survives those\n"
             "controls disappears when Irshad 2019 is removed — in the rest of the literature ribosomal proteins are glycated at about the rate abundance predicts.",
             fontsize=9.5, color=t["secondary"], ha="left", linespacing=1.55,
             va="top")
    save(fig, stem)


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dark", action="store_true")
    ap.add_argument("--fit", action="store_true",
                    help="refit the model and rewrite the cache first")
    args = ap.parse_args()
    if args.fit:
        fit()
    if not os.path.exists(CACHE):
        print(f"No cache at {CACHE}")
        return 1
    d = json.load(open(CACHE, encoding="utf-8"))
    t = THEME["dark" if args.dark else "light"]
    sfx = "-dark" if args.dark else ""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none"})
    figure(d, t, os.path.join(HERE, f"glycation_propensity{sfx}"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
