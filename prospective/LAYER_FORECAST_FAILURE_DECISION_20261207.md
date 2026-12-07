# Layer prediction failure: localization and cross-genus calibration (2026-12-07)

Completed [diagnostic run 47785474222](https://github.com/zuizui0223/batter/actions/runs/47785474222), [artifact 16043464637](https://github.com/zuizui0223/batter/actions/runs/47785474222/artifacts/16043464637), and [cross-genus run 47786021988](https://github.com/zuizui0223/batter/actions/runs/47786021988), [artifact 16044416492](https://github.com/zuizui0223/batter/actions/runs/47786021988/artifacts/16044416492). Both reuse saved joint11 held predictions of run 47783581911; no refit or independent field replication. Diagnostic protocols e5d7cf68ef60054677f1d1fdf9fcb9ebca11c16d and b3eecf5ccdbecb810b699f9448fb33a42c226b82. Second protocol motivated by first results.

## Failure localization

One-forest held prediction (11 forests; equal species, conditions and forests): joint context minus phylogeny loss +.044228. Forest-average oracle alignment reduces the difference to +.005315; differential forest-level calibration burden +.038914, 88% of net deterioration. This is an arithmetic loss decomposition using held outcomes, not a new forecast or causal variance partition. Joint main effect oracle loss .561723 versus phylogeny .565850; joint context .571165. Unadjusted rank accuracy .748417 (phylogeny), .736998 (joint context). No global benefit in ranking here.

RioDoce: loss .536441 to .873137; weighted observed upper share .433284, predicted .301305 to .142757. All rows outside at least one training feature marginal range. Two open-air insectivorous molossids explain .310974/.336696 (92.4%) of the net site loss increase: Molossus molossus 6/6 upper (p .623545 to .055764), Nyctinomops laticaudatus 17/17 upper (p .506484 to .135653). These are observed captures, not proof of flight-height preferences. Paranapiacaba: .720365 to .983336, observed mean .201058, predicted .553438 to .684961; rank 1 in both models for the three eligible species; .260961/.262971 (99.2%) of its net loss increase is differential oracle calibration. All three rows inside marginal feature ranges. The 2-site deletion is retrospective: remaining nine mean delta approximately -.01257; not admissible as revised validation. Mocoa and Pinkaiti were the other two worsened sites. Five-block held loss difference -.012269; oracle difference -.007676.

## Sampling source checks

Rio Doce primary Gregorin et al. 2017, DOI 10.1017/S026646741700027X, Table 1: confirms molossid counts; upper nets maximum heights 11–19.5 m, primarily treefall gaps with some artificial openings, effort ratio .25. Primary text https://www.researchgate.net/publication/319376784_Vertical_stratification_in_bat_assemblages_of_the_Atlantic_forest_of_South-Eastern_Brazil . Paranapiacaba thesis by Rodrigo Fescina Paste (2019), https://repositorio.ufscar.br/items/00a8b560-54c5-4ea3-9f67-8a3b1ade4a3f and paper (2021): net height strata 3, 4–7, 8–12 m; archived counts compare first and last strata. The model's common GEDI profile contrast is 0–10 vs 15–25 m; upper measurement at Paranapiacaba does not overlap the model upper height range. Coarse satellite canopy 22.70 m does not represent local net geometry. Rio Doce upper net maxima and gap placement are not equivalent to coarse vegetation density. These are plausible measurement/context mismatches, not a demonstrated explanation; other site net geometries have not been harmonized. Existing matched fruit measurements for Amana and Salto Morato have incomplete species-by-height-by-period denominators (resource_reversal/RESULTS_JA.md). Local prey availability and net detectability are not separately observed. No claim of a resource effect from proxies.

## Cross-genus held-target calibration (variance 1)

All other genera in held forest provide anchors; target genus records excluded from estimating shift. At least two other genera and species; 127/130 rows, 35 species, 10/11 forests for single forest; 41/44 rows, 15 species, 4/5 forests for five-block. The log's eligible_rows label counts eligible genus groups (84,22), not observation rows; use the separate eligible roster output.

| Holdout | Model | Raw | Calibrated | Improved forests |
|---|---|---:|---:|---:|
| one forest | phylogeny | .600763 | .587086 | 6/10 |
| one forest | joint main | .612458 | .589081 | 5/10 |
| one forest | joint context | .649764 | .609764 | 5/10 |
| five together | phylogeny | .670165 | .685738 | 2/4 |
| five together | joint main | .660772 | .677902 | 2/4 |
| five together | joint context | .657091 | .675576 | 2/4 |

Joint context calibration improves RioDoce .873137 to .653395 and Paranapiacaba .983336 to .704871, but worsens Mocoa .615165 to .731960. At all three fixed finite prior widths and unregularized, one-forest mean joint context improves and five-block mean worsens. Calibrated joint context never outperforms calibrated phylogeny in one-forest evaluation. Different target genera receive different anchor shifts; no claim that overall cross-genus ranks are invariant. Only within a target genus, a fixed shift preserves rank. This is partial observation of target forest, not unsurveyed-site validation.

## Decision

Keep geographic SDM as conditional scenario and not promote joint context model. Two site failures are largely shared calibration rather than wholesale rank reversal, but common shifts are not a universally transferable solution. The most informative next test is to obtain genuinely aligned net-height/geometry and effort at the study level and reconstruct height-specific exposure from actual sampling intervals; separate upper-airspace flight and local net detectability from food distribution. Freeze the source/height eligibility before refitting and compare with same-roster baseline; if coverage insufficient, stop rather than extrapolate or drop high-loss sites. No direct local resource causal claim.
