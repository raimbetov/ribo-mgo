# Translation fidelity — does koningic acid change misreading?

```bash
python3 08-analysis-fidelity/fidelity_analysis.py   # tables
Rscript 08-analysis-fidelity/fig_fidelity.R         # manuscript figures
```

Dual-luciferase assay in HEK293 cells, 10 µM koningic acid (KA) for 24 h against
untreated. KA inhibits GAPDH, which raises the cell's own methylglyoxal. Everything
about the assay is in this folder. See [Provenance](#provenance) for what makes
each file.

## Short answer

**Near-cognate misreading falls about threefold. Non-cognate misreading and stop
codon read-through show no detectable change.**

| Reporter | Untreated | KA | Fold change [95% CI] | p |
|---|---|---|---|---|
| **near-cognate, H245R (CGC)** | 2.29% | 0.74% | **0.32 [0.27, 0.39]** | 2.2 × 10⁻⁸ |
| non-cognate, H245R (AGA) | 0.40% | 0.37% | 0.92 [0.81, 1.05] | 0.20 |
| read-through, D357X | 2.06% | 2.00% | 0.97 [0.81, 1.17] | 0.76 |

Percentages are the mutant's Fluc/Rluc divided by the wild-type's in the same
condition (`effects.csv`).

**This is one experiment.** n = 4 is replicate wells of one transfection per
construct. The intervals and p-values describe measurement precision, not
whether the result would repeat.

## The test

`log(Fluc/Rluc) ~ construct × treatment`, fitted to each mutant together with the
wild-type construct. The interaction term is the mutant's response beyond the
wild-type's.

- **Why the wild-type is needed.** Its firefly luciferase is unmutated, so it does
  not report misreading, yet its Fluc/Rluc falls 9.5% under KA. That shift is also
  inside every raw mutant ratio.
- **Why not Mann-Whitney on raw ratios**, as in the notebook. With 4 against 4
  wells its smallest possible p is 0.029. Near-cognate (raw fold 0.29) and
  non-cognate (0.83) both get exactly that.
- **Margin.** The wild-type signal would have to fall 71% to explain the
  near-cognate effect. For non-cognate, 17% is enough.
- **Equal variances** are assumed. The Welch version, in the same tables, gives the
  same conclusions (near-cognate p = 1.2 × 10⁻⁵).

## Is the effect specific to near-cognate decoding?

A significant and a non-significant result do not by themselves show a difference,
so the mutants are also compared directly (`contrasts.csv`):

| Comparison | Ratio of fold changes [95% CI] | p |
|---|---|---|
| near-cognate vs non-cognate | 0.35 [0.29, 0.43] | 8.5 × 10⁻⁸ |
| near-cognate vs read-through | 0.33 [0.26, 0.42] | 3.1 × 10⁻⁷ |
| non-cognate vs read-through | 0.95 [0.78, 1.15] | 0.55 |

## Renilla output

Pooled over the four constructs, Renilla changes by +2% [−5%, +10%] (`rluc.csv`).
By construct: wild-type +8% [0%, +17%] (p = 0.049), near-cognate +4% [−1%, +9%],
non-cognate −2% [−8%, +5%], read-through 0% [−17%, +19%].

This supports "reporter output changed little". It does not show that global
translation is unaffected: Renilla reports one transfected mRNA.

## Notes and caveats

- **Wells are not independent transfections.** A difference between the transfected
  dishes cannot be separated from a difference between constructs.
- **No background wells** are in the notebook, so nothing is background-subtracted.
  This matters most for D357X, whose Fluc signal is about 1,000 counts.
- **KA is not methylglyoxal.** GAPDH inhibition also affects ATP and other
  metabolites, so the assay shows an effect of KA.
- The intervals in the October 2026 Renilla figure came from bootstrapping four
  wells, which makes them too narrow. It reported an increase for near-cognate that
  a t-test does not support (p = 0.12).

## Figures

- **`fig_fidelity`** (manuscript) — misreading per well, with fold changes.
- **`fig_rluc`** (manuscript) — Renilla output by construct and pooled.

## Provenance

**What makes each file**

| File | Made by | From |
|---|---|---|
| `dual-luciferase-analysis.ipynb` | by hand | raw luminescence readings; its own tests are superseded |
| `wells.csv`, `effects.csv`, `contrasts.csv`, `rluc.csv` | `fidelity_analysis.py` | the notebook's two data cells |
| **`fig_fidelity.png`, `.pdf` (manuscript)** | `fig_fidelity.R` | `wells.csv`, `effects.csv` |
| **`fig_rluc.png`, `.pdf` (manuscript)** | `fig_fidelity.R` | `rluc.csv` |

The Python script needs numpy, pandas and scipy (`ribo-mgo-env`). The R script needs
ggplot2 4.0 and the Roboto font, and was run with the Claude Science environment
`~/.claude-science/conda/envs/r`. The interaction estimates were checked against
R's `lm()` and agree.

`SHA256SUMS` fixes the exact version of every input, script and result:

```bash
cd 08-analysis-fidelity && sha256sum -c SHA256SUMS
```

PDFs store their creation time, so a re-rendered PDF has a new checksum even when
nothing visible changed.

**Where the analysis came from.** The notebook is the original analysis. The
interaction model and both figures were made in Claude Science on 12 October 2026, in
the chat `01_GO_UniProt___STRING` of the export (`~/claude-science-export/ribo-mgo`).
The code that wrote the figures' input tables existed only in that chat. Both scripts
here were written in December 2026 and reproduce the October interaction results.

**Set aside.** `set-aside/` (local only, not in git) holds:

- `second-run/` — `DualGlo_exp2.ipynb` and everything built on it. That run had no
  wild-type construct and three wells per group. It is not a biological replicate
  and is not used here.
- `superseded/` — the October 2026 scripts, tables and figures. They are kept as a
  record; their relative paths no longer resolve.
