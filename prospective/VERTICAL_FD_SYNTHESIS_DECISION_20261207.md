# Vertical functional diversity synthesis — completed readout, 2026-12-07

Source parent ec94de0c533b982e16fc0990c1976b485f45076f. Protocol 647a5cdfda081ecf2c8739139cf2c09c7599c22e; code 21bd647500acb7061201d1ad15d8316cbf9e6b40. First run 47816343337 successfully recovered archive and reproduced old map summary, then stopped at held CSV because pandas interpreted the literal "null" as missing. Reader-only correction 150228104a50fed0eff15502bb38b8e153336cf1; [run 47816528963](https://github.com/zuizui0223/batter/actions/runs/47816528963), job 146620002235 succeeded. [Output artifact 16057009495](https://github.com/zuizui0223/batter/actions/runs/47816528963/artifacts/16057009495), archive SHA256 26e2f3a64d9902b9d6d986b32cbe8cbd10015130d8480214d6158d69287bd5ac; verified successful log and registry digest. Input artifact 16034299794 SHA256 3d12334fba146fb9ab6cb65d685f2686f0a023acceaca65d3cea65e0b2815a0f verified by download action. No new fits, no independent data. All five Git input blob hashes matched. Original canopy-map summary means and canopy Spearman correlations for 12 metrics reproduced to 1e-5; same 71 supported species, 619 cells, 28,810 species-cells, exactly equal horizontal scores and masks, maximum layer sum error 5.96e-8. Trait normalization and distances match archived atlas.

## Result 1: geographic patterns in conditional scenarios

Rao between-layer fraction is the between-layer component divided by total Rao diversity within the same trait-complete roster and horizontal weights. Species TV is total variation between normalized upper/lower species composition. Different metrics need not covary; plant contrast is upper minus lower mean species diet fraction. Values below are Spearman associations with coarse canopy height across the same 619 cells, not empirical slopes or causal effects.

| Metric | Old BM | Old canopy | REML phylogeny | REML canopy |
|---|---:|---:|---:|---:|
| Species TV | -.058 | +.627 | -.060 | -.399 |
| Species Rao fraction | -.523 | -.410 | -.520 | -.689 |
| Phylogenetic Rao fraction | -.242 | -.717 | -.291 | -.879 |
| Wing Rao fraction | -.428 | -.878 | -.431 | -.911 |
| Acoustic Rao fraction | -.257 | -.736 | -.260 | -.898 |
| Diet Rao fraction | -.477 | -.826 | -.479 | -.898 |
| Joint AR/PF Rao fraction | -.446 | -.902 | -.450 | -.925 |
| Plant diet difference | +.464 | +.946 | +.452 | +.972 |
| Upper mass | -.170 | -.951 | -.142 | -.980 |

The negative geographic association for the between-layer functional diversity fractions remains even under models with no direct canopy response. Thus horizontal roster and score reweighting can generate the association; no evidence that taller forests causally reduce vertical FD. The previous canopy-dependent species-TV positive association reverses under the REML canopy scenario. Absolute acoustic between-layer amount also changes sign across models; do not conflate absolute amount and fractional partition.

| Metric | Old canopy mean | REML phylogeny mean | REML canopy mean | Jaccard top-quartile old canopy vs REML phylogeny / REML canopy |
|---|---:|---:|---:|---:|
| Species TV | .343480 | .326676 | .323791 | .330 / .170 |
| Phylogenetic fraction | .015885 | .013283 | .013431 | .694 / .902 |
| Wing fraction | .038878 | .037657 | .036693 | .751 / .879 |
| Acoustic fraction | .040642 | .036282 | .037015 | .483 / .867 |
| Diet fraction | .025331 | .020308 | .021872 | .694 / .902 |
| Joint AR/PF fraction | .056299 | .052583 | .050192 | .782 / .902 |

Top quarter is 155/619 fixed ranks; all reported cutoffs have one tied value only. High overlap between two canopy-based models is not independent support for their shared geography; comparison without direct canopy covariate is more conservative. Keep robust modeled pattern separate from uncertainty in real forests.

## Result 2: downstream community-level held-forest evaluation

Saved conditional capture fractions p include actual survey effort; observations are high/records. Equal species weight within each forest-condition, conditions equal within forest, forests equal. Require at least five represented species for each metric and both observed strata. All 13 forests/14 panels in individual holdout and 5 forests/6 panels in joint holdout scored species/phy metrics. Trait rosters smaller. This is new scoring of previously fitted forecasts, not new source or model. Null predicts common allocation within each panel (effort ratio is common, confirmed), so TV and Rao between-layer fraction equal zero mathematically. Observed differentiation includes finite-record variation. Calculating metrics from marginal mean predictions rather than the expected metric over predictive draws can attenuate predicted differentiation (Jensen-type effect, not estimated here).

| Metric | Held forests | Null MAE | Phylogeny MAE | Canopy MAE | Phylogeny wins vs null | Canopy wins vs phylogeny |
|---|---:|---:|---:|---:|---:|---:|
| Species TV, one | 13 | .469803 | .239380 | .220819 | 13 | 8 |
| Species TV, five joint | 5 | .378179 | .194644 | .192599 | 5 | 3 |
| Phylogenetic Rao fraction, one | 13 | .054599 | .039926 | .032631 | 12 | 7 |
| Phylogenetic Rao fraction, joint | 5 | .062288 | .053312 | .053106 | 4 | 3 |
| Wing fraction, one | 7 | .091183 | .078559 | .073922 | 6 | 4 |
| Acoustic fraction, one | 8 | .052881 | .038008 | .032916 | 7 | 3 |
| Diet fraction, one | 10 | .060670 | .050776 | .047266 | 9 | 3 |
| Joint AR/PF fraction, one | 11 | .074941 | .062358 | .050640 | 10 | 6 |
| Upper mass, one | 13 | .106594 | .114904 | .120030 | 4 | 4 |
| Upper mass, joint | 5 | .085934 | .084459 | .089032 | 2 | 2 |
| Plant diet difference, one | 10 | .125666 | .131821 | .162120 | 4 | 4 |
| Plant diet difference, joint | 4 | .127020 | .142454 | .140204 | 1 | 3 |

Species TV phylogeny loss reduction 49.0% and 48.5%, with all 13 and 5 forests improving vs no taxon-specific differentiation. Mean observed TV .469803/.378179; predicted phylogeny .242363/.251552, canopy .260658/.245959. Thus model captures nonzero differentiation but underestimates magnitude. For the phylogenetic fraction, mean observed .054599/.062288, predicted phylogeny .016360/.019653. Trait-specific block support only 3 forests (wing/acoustic) or 4 (diet/joint ARPF), insufficient for main generalization. The raw sign_correct field treats numerical near-zero predictions as signs for the null plant contrast (e.g. 2/10), so do not use it; theoretical null sign is zero and is incorrect for any nonzero observation. Neither plant contrast nor overall upper mass is predictively resolved; canopy is not promoted based on secondary community metrics. Earlier strict species-allocation cross entropy gate failed and remains failed.

## Result 3: connect to macro results and geometry without merging endpoints

Independent analysis streams, not independent studies for every comparison:
- Range/vegetation: 1141 mapped bats, 3774 cells in six regions; primary foliage-height diversity richness gate failed. Exploratory plant-diet composition association +.359 (spatial-bootstrap .020–.630, 3119 cells/four regions). Native food-list geography reduces held-group range-fraction error 27.1% New World, 9.3% Old World. These are range-label and checklist associations, not locally available fruit. Source: manuscript v0.3 at 548e56e611389debf8a2450de0fc457eb3b6d4d6, with E ledger. MR12 2a724c1f14a5bd5e51d92be5b48c953cb7ef19d4 adds resource candidate restriction: New World mean P=.6873 pp, I=.2856 pp on 52 cohorts/20 taxa; relative contribution 70.6% but total small .9729 pp; not realized replacement.
- Field allocation: assembled inventory 194 species/24 forests, filtered capture 89 species/16 forests and acoustic 44/9, overlapping forests and species. Estimated phylogenetic latent heterogeneity share 71.8% and 69.2%; model-dependent working REML, not calibrated I². In complete case 35 species, trait adjustment attenuates BM variance 57.78–79.99% across trees (not causal mediation); trait/context predictive promotion fails. Height alignment reverses relative PAVD sign in 3/8 forests. Local gap-by-height relationship (E1 one plot) and opposite riparian contrast (Amanã 15/16 species negative; same taxa 6/7 weaker upward response vs BDFFP) are context-specific, not proof of topology.
- Europe conditional GBIF label sorting: 14 species/1587 cells/20327 strict source+block comparisons. Water/area and directly computed horizontal boundaries fail. Strict boundary increment worsens loss .635219 to .662707. Endpoint not forest stratum allocation; failure does not reject a vertical flight mechanism.
- Actual ALS return geometry: historical US 7 supported patches/2 projects, 7/7 vertical overlap above shift null at 1 and 2m; strongly selected patches, no paired bat observations. Tropical ALS retrieval failed HTTP500, no new measured topology. Do not infer traversability or ecological connectivity.

## Paper integration recommendation
Separate primary paper contribution (regional richness vs composition vs food geography and observed vertical differentiation) from the conditional atlas and the untested physical mechanism. Lead with regional resource/strategy composition; then show empirical phylogenetic conservation, held-community TV improvement versus common allocation alongside systematic underprediction and failure of absolute calibration, and model-sensitive canopy geography. A figure can show (A) regional composition vs richness, (B) forest-level species-TV held results, (C) matched scenario FD-map ranks, (D) causal/evidence diagram marking topology as unmeasured. Do not place all failed horizontal proxies in main results as independent replications. Retain them as measurement/scale limits with full reproducible supplements. No overwrite of the current manuscript; this is a versioned addendum. No model promotion, global 3D occupancy claim, or new point-cloud acquisition. Avoid further optimizing already inspected folds or using seven bins from two layers. Next independent validation requires measured height-specific activity/effort and co-located structure; otherwise the conditional atlas is the appropriate final research artifact.
