# canopy_gap_v1: does the voice axis also sort bats by canopy openness inside a forest?

Written 2026-12-25 before any gap/closed-canopy value was related to a call trait here. Author: Claude, for zuizui0223.

## Why
`voice_bone_v1` shows that narrower-band insect-eaters use the upper layer more. The proposed reason is open space. If that is right, the same trait should also sort species between a canopy gap and closed canopy **at the same height**. This uses canopy structure at plot scale, not one satellite value per forest.

## What was known beforehand (not blind)
- Froidevaux et al. 2016 (10.1016/j.rse.2015.12.038) published gap/interior activity ratios by call-range guild for the Aargau plots (short 0.60, mid 4.69, long 9.96). A positive result in Aargau is therefore expected.
- Erasmy et al. 2021 (10.1002/ece3.8363) report weaker stratification in gaps and *Myotis* most active near the ground in gaps. That works against the hypothesis in Belarus.
- `structure_height_transfer` (gedi-seven-layer branch) used both sources for prediction. PCC10 stopped before any gap x body size coefficient. No direct bandwidth x gap test was found in any branch.
- Station totals (all species summed) and species totals (all stations summed) were seen while checking support.

## Data (database v9 rows; no new source)
- Aargau, Switzerland: 32 plots pooled in the published table; ground detectors in gap and closed canopy; equal nominal effort.
- Belarus, Bialowieza: 8 plots (E1, E2, E4, E5, K1-K4), gap and closed canopy, three heights; counts divided by detector-nights. E1 has seven matched nights in every cell.
- Named species with a bandwidth value only. Trait = -log(bandwidth), as in `voice_bone_v1`.

## Test A (the one confirmatory test)
- For each forest and species: G = gap rate / (gap rate + closed rate), **lowest detector only**. At least 5 records over the two cells. Belarus counts and nights are summed over plots.
- Statistic: Spearman rho(trait, G) in each forest, averaged over the two forests. Direction: positive (narrower band, more gap use).
- P: 9,999 shuffles of the trait over species (same species keeps one value in both forests), and 9,999 Brownian traits on the mean tree.
- Supported only if both P < .05 and rho > 0 in both forests. If only Aargau is positive, it is reported as Aargau only.
- Sensitivity: minimum 1 and 10 records; each species left out; each Belarus plot left out; peak frequency in place of bandwidth.

## Secondary, descriptive
- B: Belarus, record-weighted mean trait at the high minus the low detector, in gap and in closed canopy. Plots need 5 usable records in all four cells. The totals already seen allow at most four plots, so no P value can reach .05; numbers only.
- C: G in Aargau against mean upper-layer share in the other European forests of `voice_bone_v1` (no shared records). Spearman with a species shuffle.

## Limits fixed in advance
Two forests, one continent, few species, one split between *Myotis* and the rest. Recorded activity is not density; narrow-band calls carry further, and gaps are quieter acoustically, so detection can produce part of A. Passing A would support the mechanism inside European forests; it would not establish a canopy effect across forests.
