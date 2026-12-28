#!/usr/bin/env python3
"""Dual-luciferase translation-fidelity assay: koningic acid (KA) vs untreated.

    python3 08-analysis-fidelity/fidelity_analysis.py

Input:   dual-luciferase-analysis.ipynb -- the raw luminescence values are read
         from its two data cells, never retyped here.
Outputs: wells.csv      every well: raw signals, Fluc/Rluc, relative misreading
         effects.csv    construct x treatment interaction, each mutant vs WT
         contrasts.csv  the same interaction between pairs of mutants
         rluc.csv       Renilla output, KA vs untreated

The model is  log(Fluc/Rluc) ~ construct * treatment,  fitted to one pair of
constructs at a time (16 wells, 12 residual df). Its interaction term is the
change in a mutant's signal beyond the change in the reference construct. The
model is saturated, so ordinary least squares reduces to the closed form in
interaction(); no statistics package is needed. A Welch version, which does not
assume equal variances, is reported beside it.

n = 4 replicate wells of ONE transfection per construct. Intervals and p-values
describe measurement precision within this experiment, not reproducibility.
"""
import ast
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st

HERE = Path(__file__).resolve().parent
NOTEBOOK = HERE / "dual-luciferase-analysis.ipynb"
WT = "280"
NAMES = {"280": "wild-type", "321": "near-cognate (CGC)",
         "331": "non-cognate (AGA)", "414": "read-through (D357X)"}
MUTANTS = ["321", "331", "414"]
N_WELLS = 4


def read_raw():
    """The `ren` and `luc` dictionaries from the notebook, as literals."""
    found = {}
    for cell in json.loads(NOTEBOOK.read_text())["cells"]:
        if cell["cell_type"] != "code":
            continue
        for node in ast.parse("".join(cell["source"])).body:
            if (isinstance(node, ast.Assign) and isinstance(node.value, ast.Call)
                    and node.targets[0].id in ("ren", "luc")):
                name = node.targets[0].id
                if name in found:
                    raise ValueError(f"notebook defines {name!r} twice")
                found[name] = ast.literal_eval(node.value.args[0])
    want = {f"{c} {t}" for c in NAMES for t in "-+"}
    for name in ("ren", "luc"):
        if set(found.get(name, {})) != want:
            raise ValueError(f"{name!r}: expected groups {sorted(want)}")
        if any(len(v) != N_WELLS for v in found[name].values()):
            raise ValueError(f"{name!r}: expected {N_WELLS} wells per group")
    return ({k: np.array(v, float) for k, v in found["ren"].items()},
            {k: np.array(v, float) for k, v in found["luc"].items()})


def interval(est, se, df):
    h = st.t.ppf(0.975, df) * se
    return np.exp(est - h), np.exp(est + h), 2 * st.t.sf(abs(est) / se, df)


def interaction(logfr, a, b):
    """Response of construct a relative to that of construct b."""
    g = [logfr[f"{a} +"], logfr[f"{a} -"], logfr[f"{b} +"], logfr[f"{b} -"]]
    est = g[0].mean() - g[1].mean() - g[2].mean() + g[3].mean()
    v = np.array([x.var(ddof=1) for x in g]) / N_WELLS
    # Equal group sizes: the pooled and Welch standard errors coincide, and
    # only the degrees of freedom differ.
    se = np.sqrt(v.sum())
    lo, hi, p = interval(est, se, 4 * (N_WELLS - 1))
    df_w = v.sum() ** 2 / (v ** 2 / (N_WELLS - 1)).sum()
    wlo, whi, wp = interval(est, se, df_w)
    return {"fold": np.exp(est), "ci_lo": lo, "ci_hi": hi, "p": p,
            "welch_ci_lo": wlo, "welch_ci_hi": whi, "welch_p": wp}


def main():
    ren, luc = read_raw()
    fr = {k: luc[k] / ren[k] for k in ren}
    logfr = {k: np.log(v) for k, v in fr.items()}
    raw_fold = {c: fr[f"{c} +"].mean() / fr[f"{c} -"].mean() for c in NAMES}

    wells = pd.DataFrame([
        {"plasmid": c, "construct": NAMES[c],
         "treatment": "untreated" if t == "-" else "koningic acid", "well": i + 1,
         "rluc": int(ren[f"{c} {t}"][i]), "fluc": int(luc[f"{c} {t}"][i]),
         "fluc_rluc": fr[f"{c} {t}"][i],
         "rel_misreading": fr[f"{c} {t}"][i] / fr[f"{WT} {t}"].mean()}
        for c in NAMES for t in "-+" for i in range(N_WELLS)])

    effects = pd.DataFrame([
        {"construct": NAMES[c],
         "misreading_untreated": (fr[f"{c} -"] / fr[f"{WT} -"].mean()).mean(),
         "misreading_ka": (fr[f"{c} +"] / fr[f"{WT} +"].mean()).mean(),
         **interaction(logfr, c, WT),
         "raw_fold": raw_fold[c],
         "raw_mannwhitney_p": st.mannwhitneyu(fr[f"{c} -"], fr[f"{c} +"]).pvalue,
         "wt_drop_needed_pct": 100 * (1 - raw_fold[c]),
         "wt_drop_observed_pct": 100 * (1 - raw_fold[WT])}
        for c in MUTANTS])

    contrasts = pd.DataFrame([
        {"construct": NAMES[a], "reference": NAMES[b], **interaction(logfr, a, b)}
        for a, b in (("321", "331"), ("321", "414"), ("331", "414"))])

    rows, means = [], []
    for c in NAMES:
        a, b = np.log(ren[f"{c} -"]), np.log(ren[f"{c} +"])
        est = b.mean() - a.mean()
        means.append(est)
        se = np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / N_WELLS)
        rows.append((NAMES[c], np.exp(est), *interval(est, se, 2 * (N_WELLS - 1))))
    means = np.array(means)         # pooled: the construct is the unit, n = 4
    rows.append(("pooled", np.exp(means.mean()),
                 *interval(means.mean(), means.std(ddof=1) / 2, 3)))
    rluc = pd.DataFrame(rows, columns=["construct", "fold", "ci_lo", "ci_hi", "p"])

    for name, table in (("wells", wells), ("effects", effects),
                        ("contrasts", contrasts), ("rluc", rluc)):
        table.to_csv(HERE / f"{name}.csv", index=False, float_format="%.6g",
                     lineterminator="\n")
        if name != "wells":
            print(f"\n{name}.csv\n{table.round(4).to_string(index=False)}")


if __name__ == "__main__":
    main()
