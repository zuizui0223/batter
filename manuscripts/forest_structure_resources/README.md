# Forest structure and food geography in bats

**Integrated manuscript v0.2 — 6 December 2026 (JST).** The working draft brings together saved results on mapped richness, diet composition, food geography, capture allocation and trait depth. The primary richness hypothesis and the proposed evolutionary order were not supported by their fixed criteria. Positive predictive resource increments and the adjusted capture association are retained with their separate denominators and limits.

## Read the draft

1. [English manuscript v0.2](MANUSCRIPT_EN_v0.2.md) — abstract, introduction, methods, results, discussion and framework references.
2. [日本語の改訂内容](REVISION_JA.md) — central claim, retained findings and removed overstatements.
3. [Figure captions and placement](FIGURE_PLAN_AND_CAPTIONS_EN.md) — three main figures and two supplementary figures.
4. [Evidence ledger](EVIDENCE_LEDGER.csv) and [source interpretation](EVIDENCE_README.md) — 35 claims and exact-source links.
5. [State](STATE.json), [source manifest](sources/manifest.json) and [figure build audit](FIGURE_BUILD_AUDIT.json) — fixed inputs and reproducibility records.

## Figures

| Figure | Content | Files |
|---|---|---|
| 1 | Foliage diversity, mapped richness and mean plant-diet fraction | [PDF](figures/fig1_structure_composition.pdf) · [SVG](figures/fig1_structure_composition.svg) · [PNG](figures/fig1_structure_composition.png) |
| 2 | Food increments, composition forecasts and signed genus attribution | [PDF](figures/fig2_food_geography.pdf) · [SVG](figures/fig2_food_geography.svg) · [PNG](figures/fig2_food_geography.png) |
| 3 | Call frequency by relative foliage allocation in capture odds | [PDF](figures/fig3_call_foliage.pdf) · [SVG](figures/fig3_call_foliage.svg) · [PNG](figures/fig3_call_foliage.png) |
| S1 | Matched-species phylogenetic-depth comparison | [PDF](figures/figS1_trait_depth.pdf) · [SVG](figures/figS1_trait_depth.svg) · [PNG](figures/figS1_trait_depth.png) |
| S2 | Aggregation order and height normalization of structural metrics | [PDF](figures/figS2_aggregation_order.pdf) · [SVG](figures/figS2_aggregation_order.svg) · [PNG](figures/figS2_aggregation_order.png) |

## Scope and rebuilding

This is a retrospective manuscript integration, not a new combined preregistration or a new outcome analysis. The source manifest pins 29 exact files from six source commits. Copies of original reports retain their original context; their internal relative links may refer to their original source directory, which is linked by the manifest. The numerical ledger and captions identify the relevant source for this manuscript. Restricted raw range maps are not included.

From the repository root:

```bash
python -B manuscripts/forest_structure_resources/build_figures.py
```

The command redraws Figures 1, 2 and S2 from committed numeric results and reported summaries; it fits no model and creates no inferential test. Figures 3 and S1 remain byte-identical copies of existing outputs. The build audit checks numerical partitions, source hashes and file formats. Its automatic rerun marks visual review as pending so that a previous inspection is not silently reused for new images.

All evidence is bounded by the fixed source cutoff. In particular, the adopted voice revision contains the same-data database replay but no completed acoustic-outcome validation. The 72.04% composition attribution is a share of a known 6.80% error reduction, not an additional accuracy gain. The complete evolutionary order remains unsupported despite a conditional positive wing-only error sensitivity.
