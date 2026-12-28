# UpSet plots — MGO-glycated proteins across five studies

Reads [`../04-data-merged/mgo-glycated-proteins.tsv`](../04-data-merged/mgo-glycated-proteins.tsv)
(1,160 proteins) and draws the same two figures with two scripts, each in light
and dark, `png` and `svg`.

- **`pkg_upset.py` → `pkg_upset_*`: the manuscript version (Figure 1).** Made in
  Claude Science with the `upsetplot` package. Also writes
  `upset_intersection_counts.csv` and `upset_per_study_stats.csv`.
- `make_upset.py` → `upset_*`: the earlier hand-drawn version, needing only
  matplotlib. Same data and counts.

```bash
# upsetplot 0.9.0 needs pandas < 3, so not ribo-mgo-env
~/.claude-science/conda/envs/upset-viz/bin/python 05-analysis-upset/pkg_upset.py [--dark]
ribo-mgo-env/bin/python 05-analysis-upset/make_upset.py [--dark]
```

Everything about the UpSet plots is in this folder. See [Provenance](#provenance)
for what makes each file.

`previous-1162/` (local only, not in git) holds the figures from before the December 2026 pipeline audit,
which corrected the list from 1,162 to 1,160 proteins.

## `upset_studies` — who reported what

All 1,160 proteins by which combination of studies reported them; 23 of the 31
possible intersections are populated. Bar height is the number of proteins in
exactly that combination; the **dark segment, anchored to the baseline, is how
many are cytoplasmic ribosomal proteins**.

The ribosomal share is the point of the figure. It is not spread evenly:

| Intersection | proteins | ribosomal |
|---|---|---|
| Donnellan only | 569 | 9 |
| **Irshad only** | 106 | **22** |
| **Donnellan ∩ Irshad** | 44 | **9** |
| all 20 others | 441 | 5 |

31 of 45 ribosomal proteins sit in two cells, both involving Irshad.
That is specific to Irshad rather than to cell-free data: Irshad's list is 14.6%
ribosomal, but Ashour's, also mostly cell-free, is 1.7%, in line with the in-cell
studies. Three proteins are found by all five studies: **EEF2, HSPA8,
LDHA**.

## `upset_ribosomal` — how good is the evidence

The 45 ribosomal proteins only, with bars colored by `Evidence`. It answers the
question the first figure raises: **24 of 45 are cell-free only.** Those come
from lysates spiked with exogenous MG, so they are much weaker evidence that
ribosomes are glycated *in cells*. The other 21 have in-cell support, and 10 of
those have both.

## Design notes

Colour was validated with the data-viz skill's checker in both modes before use,
not chosen by eye.

- **Figure 1 uses one hue in two steps, not two hues.** Ribosomal proteins are a
  *subset* of each bar, not a competing category — a part-of-whole relationship
  is an ordinal encoding. Validated `--ordinal`; the light end sits at step 250,
  the floor for an ordinal ramp on a light surface. Two categorical hues here
  would have implied two independent identities, and pairing an accent with a
  neutral gray failed the chroma floor.
- **Figure 2 uses categorical slots 1–3.** In-cell / both / cell-free *are*
  separate identities. Passes all-pairs in both modes; the aqua slot is below
  3:1 on the light surface, so the relief rule applies and every bar carries a
  visible value label.
- **Dark mode is its own steps**, re-validated against the dark surface — not an
  inversion of the light figure.
- Study rows get their own axis column. Drawing them at negative x inside the
  matrix put them under the totals panel, which covered all but the last
  character.

## Provenance

**What makes each file**

| File | Made by | From |
|---|---|---|
| **`pkg_upset_studies*`, `pkg_upset_ribosomal*` (manuscript)** | `pkg_upset.py` | protein list |
| `upset_intersection_counts.csv`, `upset_per_study_stats.csv` | `pkg_upset.py` | protein list |
| `upset_studies*`, `upset_ribosomal*` figures | `make_upset.py` | protein list |

**Input.** Both scripts read only `../04-data-merged/mgo-glycated-proteins.tsv`
(this repo, commit `74d7df4`). Nothing is downloaded.

**Environments** (28 December 2026)

| Script | Environment | Versions |
|---|---|---|
| `pkg_upset.py` | `~/.claude-science/conda/envs/upset-viz` | Python 3.12.15, matplotlib 3.11.2, pandas 2.2.3, upsetplot 0.9.0 |
| `make_upset.py` | `../ribo-mgo-env` | Python 3.12.12, matplotlib 3.10.9 |

`SHA256SUMS` fixes the exact version of the input and of every script and result:

```bash
cd 05-analysis-upset && sha256sum -c SHA256SUMS
```

Re-running a script in its environment gives identical `png` and `csv` files. The
`svg` files come out as the same drawing, but matplotlib writes a new date and
random ids into them each time, so their checksums change after a re-run. Another
matplotlib version changes the images slightly.

**Where the analyses came from.** `make_upset.py` was written in this repo in July
2026. `pkg_upset.py` was made in Claude Science on 12 October 2026, in the chat
`02_UpSet` of the export (`~/claude-science-export/ribo-mgo`), and brought into this
folder in December 2026. The code for the two count tables existed only in the chats
until then, when it was added to `pkg_upset.py`.

**Earlier results.** `previous-1162/` (local only, not in git) has the July 2026 files from this folder and
the October 2026 files from the export. Before the update, the October figures were
reproduced pixel for pixel from the old protein list (commit `2809c7f`).
