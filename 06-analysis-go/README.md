# GO enrichment — does translation show up?

```bash
python3 06-analysis-go/go_enrichment.py            # query g:Profiler, write TSV + figures
python3 06-analysis-go/go_enrichment.py --dark
python3 06-analysis-go/go_enrichment.py --offline  # re-plot from cached JSON, no network
python3 06-analysis-go/go_sensitivity.py           # analysis 3 without each cell-free dataset
python3 06-analysis-go/glycation_propensity.py --fit   # abundance-adjusted model
```

Then the evidence table and the manuscript figure:

```bash
python3 06-analysis-go/ribosomal_evidence.py
Rscript 06-analysis-go/fig_go.R                    # after go_enrichment.py
```

The December 2026 results were made with the Claude Science environments
`~/.claude-science/conda/envs/go-network` (Python; `--fit` needs its pandas and
statsmodels) and `.../envs/r` (R).

Everything about GO is in this folder. See [Provenance](#provenance) for what
makes each file.

`previous-1162/` (local only, not in git) holds everything from before the December 2026 pipeline audit,
which corrected the list from 1,162 to 1,160 proteins.

Over-representation analysis of [`../04-data-merged/mgo-glycated-proteins.tsv`](../04-data-merged/mgo-glycated-proteins.tsv)
via g:Profiler (g:SCS multiple-testing correction) over GO:BP / GO:CC / GO:MF
and Reactome. Raw results in `go_enrichment.tsv`; the API response is cached in
`gprofiler_results.json` so the figures rebuild offline.

## Short answer

**Translation is among the strongest themes in the list, but that is not evidence
of preferential glycation.** Ribosomal proteins are abundant, and the excess left
after adjusting for abundance comes from one study, Irshad 2019.

- `translation` **p = 8.7 × 10⁻²⁹** (115 of 712 genes in the term)
- `cytosolic ribosome` **p = 5.8 × 10⁻²⁸** (45 of 114 — *39% of the entire term*)
- `cytoplasmic translation` p = 6.1 × 10⁻²⁵ · `ribosomal subunit` p = 1.0 × 10⁻²⁰
- 48 of the 819 significant terms are translation- or ribosome-related, and 11 of
  the top 22 informative ones. The two strongest are `focal adhesion` and
  `cell-substrate junction`.

## Why there are three analyses, not one

**Mass spectrometry is abundance-biased.** The easiest proteins to detect are the
most abundant, and ribosomal proteins are among the most abundant in any cell.
Tested against the whole genome, "cytosolic ribosome" comes out enriched in
almost any MS-derived list — so analysis 1 alone cannot distinguish *preferential
glycation* from *ease of detection*.

| # | Query | Background | What it can support |
|---|---|---|---|
| 1 `full` | all 1,160 | annotated genome | descriptive only — confounded by detectability |
| 2 `split` | in-cell-supported (949) vs cell-free-only (211) | annotated genome | the *difference* between subsets; the bias is shared |
| 3 `within` | cell-free-only (211) | **the 1,160 glycated proteins** | detectability shared by query and background, so it largely cancels |

## What analysis 3 shows

Ribosome and translation terms survive the controlled test: `SRP-dependent
cotranslational protein targeting` p = 4.4 × 10⁻⁵, `cytosolic ribosome`
p = 4.7 × 10⁻³, `structural constituent of ribosome` p = 0.011. The cell-free-only
subset is 18% of the list (211/1,160) yet holds 53% of the ribosomal proteins
(24/45).

**But that is one dataset, not cell-free systems** (`go_sensitivity.py`).
"Cell-free-only" pools two datasets that disagree: Irshad's is 14.6% ribosomal,
Ashour's 1.7%.

| cell-free-only query | proteins | ribosomal | translation terms significant |
|---|---|---|---|
| all | 211 | 24 | 21 |
| without Irshad | 105 | 2 | **0** |
| without Ashour | 130 | 23 | 24 |

Ribosomes are glycated in cells too: 21 ribosomal proteins have in-cell support,
and `translation` (p = 7.0 × 10⁻¹²) and `cytosolic ribosome` (p = 1.7 × 10⁻⁸) are
enriched in the in-cell subset alone. Those two tests are against the genome, so
they are not adjusted for abundance.

## Adjusting for abundance directly

`glycation_propensity.py` models P(glycated) over 18,470 human proteins from
abundance (PaxDb), %Arg, %Lys and length, then asks whether being a ribosomal
protein adds anything.

| | ribosomal, observed vs expected | odds ratio (95% CI) | p |
|---|---|---|---|
| all studies | 45 vs 28.2 | **3.04** (1.84–5.01) | 1.4 × 10⁻⁵ |
| without Irshad 2019 | 23 vs 22.7 | **1.02** (0.59–1.76) | 0.94 |

Leaving out any other study keeps the odds ratio between 2.9 and 4.7. So
"ribosomal proteins carry MGO adducts" is supported; "ribosomes are
preferentially glycated" is not, beyond one study.

These replace the odds ratios reported in October 2026 (2.46, and 0.92 without
Irshad). That version counted 100 ribosomal proteins by gene-name pattern, which
let in 18 wrong entries, among them ten S6 kinases. It now uses the project's
reference set; 82 of the 84 can be tested (RPL41 has no abundance value, and RPL9
shares its entry with other gene names). Adding RPL9 back gives 2.93 and 0.99.

## Figures

- **`go_top_terms`** — top 22 terms for the full list, dot per term, colored by
  ontology, sized by protein count, translation terms bold.
- **`go_translation_contrast`** — translation/ribosome terms only. Left: each
  evidence subset vs the genome (compare the two bars, not their absolute
  height). Right: the controlled test. Cell-free bars dominate throughout.
- **`go_dataset_sensitivity`** — ribosomal share of each dataset, and analysis 3
  without each cell-free dataset.
- **`glycation_propensity`** — the abundance-adjusted model.

Each in light and dark, `png` and `svg`.

## Notes

- **Terms are capped at 500 genes.** Ranked raw, the top hits are parents like
  `cytoplasm` (12,601 genes) and `intracellular anatomical structure` — smallest
  p-values because they are nearly the whole proteome, and uninterpretable. The
  cap is what lets specific terms surface; without it no translation term
  appeared in the top 22 at all.
- **Translation terms are matched by name.** The pattern used to miss "Nonsense
  Mediated Decay" without a hyphen, so two of three NMD terms went unmarked. The
  old list gives 48 terms under the corrected pattern, the same as the new one.
- Palettes were validated with the data-viz checker in both modes.
- Analysis 1's own figure carries the abundance caveat in its subtitle, so the
  figure cannot be lifted out of context without it.

## Provenance

**What makes each file**

| File | Made by | From |
|---|---|---|
| `gprofiler_results.json` | `go_enrichment.py` | protein list, live g:Profiler query |
| `go_enrichment.tsv`, `go_top.csv` | `go_enrichment.py` | `gprofiler_results.json` |
| `go_top_terms*`, `go_translation_contrast*` | `go_enrichment.py` | `gprofiler_results.json` |
| **`fig_go.png`, `.pdf` (manuscript)** | `fig_go.R` | `go_top.csv` |
| `gprofiler_sensitivity.json` | `go_sensitivity.py` | protein list, live g:Profiler query |
| `go_sensitivity.tsv`, `go_dataset_sensitivity*` | `go_sensitivity.py` | `gprofiler_sensitivity.json` |
| `glycation_model.json`, `ribosomal_excess_sensitivity.csv` | `glycation_propensity.py --fit` | protein list, `inputs/`, ribosomal reference |
| `glycation_propensity*` figures | `glycation_propensity.py` | `glycation_model.json` |
| `ribosomal_protein_evidence.csv` | `ribosomal_evidence.py` | protein list |

**Inputs**

| Input | Source |
|---|---|
| `../04-data-merged/mgo-glycated-proteins.tsv` | this repo, commit `74d7df4` |
| `../rp-script/human_ribosomal_proteins.csv` | local reference set, 84 accessions |
| `inputs/human_proteome.tsv` | UniProt, reviewed human entries, downloaded 12 October 2026 |
| `inputs/paxdb_human.txt` | PaxDb, `9606-WHOLE_ORGANISM-integrated.txt`, downloaded 12 October 2026 |
| g:Profiler | queried 28 December 2026, data version `e114_eg62_p19_9dc92ac8` |

`SHA256SUMS` fixes the exact version of every input, script and result:

```bash
cd 06-analysis-go && sha256sum -c SHA256SUMS
```

One input, `../rp-script/human_ribosomal_proteins.csv`, is not in git, so in a fresh
clone add `--ignore-missing` to the check. `glycation_propensity.py --fit` needs it.

**Where the analyses came from.** `go_enrichment.py` was written in this repo in
July 2026. `go_sensitivity.py`, the abundance model and `fig_go` were made in
Claude Science on 12 October 2026, in the chat `01_GO_UniProt___STRING` of the
export (`~/claude-science-export/ribo-mgo`). The model's fitting code existed
only in that chat until December 2026, when it was added to
`glycation_propensity.py`; `fig_go.R` was split out of `../figures_ggplot.R`.

**Earlier results.** `previous-1162/` (local only, not in git) has the July and October 2026 versions,
including the scripts, the old `figures_ggplot.R` and the October
`reproduction_report.md`. Before the update, those numbers were reproduced
exactly from the old protein list (commit `2809c7f`).
