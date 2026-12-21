# Integrated vertical DB v3 (2026-12-21)

Adopt integrated v2 (commit 072cae2849eeec564a3def1fb196e29b350e275f) as canonical.
It already incorporates the census v7 (60ffc1a6bce60904689d6dd4edb0338a74b1cc).
Do not union these observation tables: that would duplicate source campaigns.
No change to membership, observation counts, or v2 trait estimates.

## Build
Run `python build_v3.py /path/to/integrated_v2.sqlite /path/to/integrated_v3.sqlite`
after the upstream v2 replay. Alternative for published snapshot replay:
`python build_v3.py /path/to/v7.sqlite /path/to/integrated_v3.sqlite --snapshot`.
The latter verifies all seven published v2 CSV blob IDs and imports them onto the supplied native base;
it is not a reconstruction of every original native auxiliary table or index. CSV blanks cannot distinguish
SQL NULL from empty text. Local validation used v7 native replay with the regional Kenya and source ledger
restored, followed by the snapshot route; full v2 replay has not been rerun here.

## New tables
- int_guild_source: all 208 existing source rows, exact blob from
  analysis/heldforest-guild-gap-20261221:audits/guild_overlay_20261221.csv
  (4c3cd4ea0df8c8fa30379b753654d28dbe00d37f). Mapping via unique v2 taxon registry key only.
- int_guild_concept: all 312 default-frame concepts; 129 species/archive-mode, 18 species-trophic,
  31 genus-consensus only, 1 conflict, 133 unresolved. Genus consensus is sensitivity-only; 
  species-trophic is not equivalent to directly observed foraging mode. No use of held-out response
  in guild mapping. Unknown remains unknown.
- int_hodgkison_morphology: 8 original species measurements (v7 Table 2), including sample size,
  SDs, wingspan and area; 7 unique registry mappings. Derived AR and wing loading are ratios of
  published means, not mean individual ratios. int_trait_wide_v3 creates separate proxy/filled columns,
  supplementing 3 default-frame concepts for each of AR and WL without replacing v2 values.
- int_heldforest_prior_evidence: all 408 comparisons of the prior nine-forest main scenario, all groups
  and all outcomes, from local guild_results_v2/comparisons.csv (not re-fit, not a new external test).
  Code blob 605065c92c5f9961cc6490ee5a5f878a2d70329a. Other sensitivity scenarios remain in original
  analysis; this is an evidence snapshot not pooling independent effect sizes.
- int_default_frame_v3: left join of guilds onto the unchanged default frame.

## Results and interpretation
47 landscapes, 312 concepts, 61 default-frame sources; 31 tier-A paired forests, 204 concepts.
7,263 observation rows across all tiers. Tier B/C/I, metadata, and A2 are not newly admitted paired
forests; isotope food source heights are not actual flight or capture heights.
The previous nine-forest primary analysis (conditional candidate assemblage, 9 forests) had
TV gain 0.0030 for guild vs history (interval -0.0050 to 0.0104) and -0.0158 for gap vs guild
(-0.0383 to -0.00125). Wing-augmented gap vs gap without wing had KL gain 0.0404
(0.0048 to 0.0935) and upper Rao error gain 0.1778 (0.0077 to 0.4038); these are
prior exploratory comparisons, not proof that adding gap to history improves general prediction.
The v2 cross-tier rank evidence is unchanged in membership: its previously reported pooled rho
0.38057, BCI rho 0.67856, isotope rho 0.39605. Do not treat this as 47 independent holdouts.
Next: acquire original source tables to fill 134 unresolved/conflict guilds and additional strict paired
forests, and freeze forest folds before expanded functional-structure validation.
