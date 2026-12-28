# STRING network — is there a distinct ribosomal cluster?

```bash
python3 07-analysis-string/string_network.py            # fetch + cluster + plot
python3 07-analysis-string/string_network.py --offline  # re-plot from cache
python3 07-analysis-string/string_network.py --offline --dark
python3 07-analysis-string/string_sensitivity.py        # other releases, scores, subsets
Rscript 07-analysis-string/fig_string_modules.R         # manuscript figure
```

`--score 900` or `--string-version 12.5` write to their own, suffixed files.
Everything about STRING is in this folder. See [Provenance](#provenance) for what
makes each file.

`previous-1162/` (local only, not in git) holds everything from before the December 2026 pipeline audit,
which corrected the list from 1,162 to 1,160 proteins.

Protein–protein interaction network of [`../04-data-merged/mgo-glycated-proteins.tsv`](../04-data-merged/mgo-glycated-proteins.tsv)
from STRING, clustered with Louvain. Raw API response cached in
`string_network.json`; community assignments and their functional labels in
`communities.json`.

## Short answer

**Yes: one module holds all 45 ribosomal proteins.** It reflects how the ribosome
is annotated in STRING, so it is not evidence that ribosomes are preferentially
glycated.

| | |
|---|---|
| Proteins mapped to STRING 12.0 | 1,143 / 1,160 |
| Nodes with ≥1 high-confidence edge | 929 (905 in one connected component) |
| Edges at score ≥ 0.7 | 7,590 |
| **Expected for a random set this size** | **4,636** (p < 10⁻¹⁶) |
| Louvain modules | 25, **Q = 0.62** |
| **Ribosomal proteins in one module** | **45 / 45** |

The set has 64% more high-confidence interactions than chance predicts. "Chance"
here is a random draw from the proteome. It is not adjusted for abundance, and
abundant, well-studied proteins have more STRING edges.

## The modules

Those with 15 or more proteins, labelled by their top enriched term
(`string_modules.csv`):

| Module | Proteins | Partners per protein | Density | Function |
|---|---|---|---|---|
| 1 | 205 | 7.5 | 0.04 | actin cytoskeleton |
| 8 | 139 | 9.0 | 0.07 | chromosomal region |
| 13 | 128 | 8.6 | 0.07 | purine metabolism |
| 17 | 115 | 11.0 | 0.10 | protein folding |
| **21** | **109** | **46.3** | **0.43** | **cytosolic ribosome** |
| 23 | 93 | 15.2 | 0.17 | mRNA splicing |
| 10 | 26 | 3.0 | 0.12 | response to virus |
| 18 | 22 | 15.0 | 0.71 | proteasome complex |
| 9 | 21 | 6.1 | 0.30 | nuclear pore |

The ribosomal module is **not the densest**: the proteasome module is, at a fifth
of the size. What sets the ribosomal one apart is 46 partners per protein, three
times the next highest, and a third of all edges (2,524 of 7,590).

Small modules shift with small changes to the input. The July 2026 list gave eight
of this size, with a nuclear pore module of 48 and no "response to virus".

## Inside the ribosomal module

45 cytoplasmic ribosomal proteins (21 × 40S, 24 × 60S), with **all 990 possible
pairs linked**, and 64 others. Many of those are translation machinery:
**EEF1A1, EEF2, EEF1G, EIF3F, EIF4A1, EIF4B, EIF5A, EIF6, GSPT1** (eRF3),
**PELO**, **NACA**, **SRP19, SRP54, SEC61B** (cotranslational targeting),
**ABCF1, DHX29, LTN1**. Others are not, such as HMGN1, MED1 and IDE.

## Does it depend on our choices?

`string_sensitivity.py` repeats the clustering with 20 random seeds per condition.
Ranges are across seeds.

| STRING | Score | Proteins | Ribosomal in one module | Module size | Partners per protein | Share of edges |
|---|---|---|---|---|---|---|
| 12.0 | 0.7 | all | 45 of 45 | 105–109 | 46.3–48.0 | 33% |
| 12.0 | 0.7 | without Irshad-only | 23 of 23 | 89–95 | 22.5–23.8 | 21–22% |
| 12.0 | 0.9 | all | 43–45 of 45 | 79–88 | 40.0–41.8 | 43–46% |
| 12.0 | 0.9 | without Irshad-only | 22–23 of 23 | 63–80 | 17.4–20.1 | 28–32% |
| 12.5 | 0.7 | all | 45 of 45 | 100–101 | 46.9–47.2 | 25% |
| 12.5 | 0.7 | without Irshad-only | 23 of 23 | 77–84 | 24.1–25.3 | 15–16% |
| 12.5 | 0.9 | all | 45 of 45 | 93–101 | 33.7–36.2 | 36% |
| 12.5 | 0.9 | without Irshad-only | 23 of 23 | 74–99 | 15.5–17.3 | 22–26% |

The module appears every time. Its size does depend on Irshad 2019: without the
proteins only that study reported, 23 ribosomal proteins remain and partners per
protein halve.

## Figures

- **`fig_string_modules`** (manuscript) — module size against partners per protein.
- **`string_network`** — the whole component; ribosomal module, actin
  cytoskeleton and chromosomal region coloured and labelled, everything else
  recessive. Layout area does not show density; use `fig_string_modules` for that.
- **`ribosomal_module`** — module 21 as a circular chord diagram, ribosomal
  proteins grouped by subunit and individually labelled.

The last two come in light and dark, `png` and `svg`.

## Notes and caveats

- **STRING scores are confidence, not evidence of direct binding.** An edge can
  rest on co-expression or text-mining. At score ≥ 0.7 the ribosomal module is
  robust — those proteins genuinely form a complex — but do not read every edge
  as a physical interaction.
- **A force-directed layout cannot draw the module.** The ribosomal proteins are
  a clique, so springs collapse all 45 onto one point with the labels in
  a stack. The second figure uses a circular layout for that reason; the density
  becomes the chord bundle instead of a blob.
- **24 nodes in small detached fragments are not drawn.** They have nothing
  pulling them toward the rest, so they fly to the canvas edge and squash the
  real network into a dot when the view is normalised.
- Louvain and the layout are seeded and iterate in sorted order, so communities
  and the picture reproduce exactly across runs.
- Only three categorical hues clear the all-pairs colour gate that a node-link
  diagram needs, so three modules are coloured and named and the rest share one
  neutral — rather than cycling a rainbow through 25 clusters.

## Provenance

**What makes each file**

| File | Made by | From |
|---|---|---|
| `string_network.json` | `string_network.py` | protein list, live STRING 12.0 query |
| `communities.json`, `string_modules.csv` | `string_network.py` | `string_network.json`; labels from a live g:Profiler query |
| `string_network*`, `ribosomal_module*` figures | `string_network.py` | `string_network.json`, `communities.json` |
| **`fig_string_modules.png`, `.pdf` (manuscript)** | `fig_string_modules.R` | `string_modules.csv` |
| `string_sensitivity.json` | `string_sensitivity.py` | protein list, live STRING 12.0 and 12.5 queries |
| `string_sensitivity.tsv` | `string_sensitivity.py` | `string_sensitivity.json` |

**Inputs**

| Input | Source |
|---|---|
| `../04-data-merged/mgo-glycated-proteins.tsv` | this repo, commit `74d7df4` |
| STRING | 12.0 (main) and 12.5 (sensitivity), queried 28 December 2026 |
| g:Profiler | module labels, queried 28 December 2026 |

STRING's current release is 12.5. The main analysis stays on 12.0, the release the
July 2026 results used, so that only the protein list differs between the two.

Run with the Claude Science environments `~/.claude-science/conda/envs/go-network`
(Python) and `.../envs/r` (R). `SHA256SUMS` fixes the exact version of every input,
script and result:

```bash
cd 07-analysis-string && sha256sum -c SHA256SUMS
```

**Where the analyses came from.** `string_network.py` was written in this repo in
July 2026. The module statistics and `fig_string_modules` were made in Claude
Science on 12 October 2026, in the chat `01_GO_UniProt___STRING` of the export
(`~/claude-science-export/ribo-mgo`). The code for the statistics existed only in
that chat until December 2026, when it was added to `string_network.py`;
`fig_string_modules.R` was split out of `../figures_ggplot.R`.

**Earlier results.** `previous-1162/` (local only, not in git) has the July and October 2026 versions. Before
the update, the old network, modules and statistics were reproduced exactly from the
old protein list (commit `2809c7f`).
