# North American sensory traits: search-flight data, 13 species, 7 genera

Status: COMPLETE, primary_pass=false. Analysis plan 8a96bbcc82071ab8a30e3ffec75d156e50906f43 precedes matching and scoring. Source admission run [46260865082](https://github.com/zuizui0223/batter/actions/runs/46260865082), artifact 15310012081. Publisher supplementary table 3, Castro et al. (2024), doi:10.1186/s12862-024-02231-4; 329 measured, non-imputed search-phase species according to Methods; derived from Collen (2012). Exact name match after whitespace/case normalization; no synonyms. PF peak frequency, duration in ms, bandwidth in kHz. All are raw positive values and log-standardized in training folds. Wing data from Crane physical source. Thirteen matched species, seven genera; seven Myotis species and six singleton genera. Six excluded for missing exact acoustic names: Eumops perotis, Lasiurus cinereus, Myotis grisescens, Myotis sodalis, Myotis yumanensis, Nycticeius humeralis.

Response: archived BatAMP lower-half PAVD slope, originally estimated on 19 species, not refitted on the 13 matched species; two archived covariance matrices, 20 trees. Holding out each entire genus, training-standardized log traits, same Gaussian priors SD=.1 and direct quadrature as archived BatAMP fits. Genus-equal MSE of relative slopes (held-out species minus mean of training species). All three ZIP SHA256 and CRC verified; document hash 57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16. Full 19-species baseline predictions reproduced to 9.99e-16 / 3.44e-11 in MSE, coarse/fine matched prediction differences <=2.28e-11.

| Model | Spatial MSE | Source MSE |
|---|---:|---:|
| zero | .306417606878 | .306417606878 |
| phylogeny | .323060365928 | .327947254851 |
| AR | .308025576474 | .316932518862 |
| AR+WL | .319686127193 | .323498871627 |
| peak+duration | .361759395696 | .361290132550 |
| AR+WL+peak+duration | .293956512382 | .313573112972 |
| peak+duration+bandwidth | .451640023441 | .454963386868 |
| AR+WL+peak+duration+bandwidth | .365333386417 | .384610645686 |

All nonzero models include phylogenetic covariance. Relative MSE improvement of combined vs wings 8.05% / 3.07%, vs zero +4.07% / -2.34%, vs phylogeny +9.01% / +4.38%. Sound vs wings -13.16% / -11.68%, vs phylogeny -11.98% / -10.17%. Both improves vs wings in six of seven genera under either covariance, worsens Tadarida. Sound improves four of seven. Adding bandwidth worsens the combined fit. This does not pass the frozen primary rule (A must beat W and phylogeny and WA must beat W and zero in both schemes). No post hoc threshold changes. These are alternative uncertainty treatments, not two independent replications.

Inputs for exact reproduction: artifact 15310012081 as batamp-search-phase-admission.zip, 15069663941 as crane-physical.zip, 15300625804 as batamp-stage-b.zip. Download through authorized GitHub Actions. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python na_sensory_fit.py INPUT_DIRECTORY. The executed local outputs were na_sensory_result.json (SHA256 580b36b9236267d31cb289f7d020cbe841597c467d44adefb307c13037134fc5), na_sensory_cv.csv (55da592d9cfdd823a27d3b3791559b136a68fd28e488213e359fde99b3db34e5), na_sensory_matched.csv (740cf45a9059165355c1cc730a2d90c15fe3e69224a78eb3dd780fb20bc04e0f). The script writes all per-fold predictions and genus scores. Code archived at d0879768c3d6309d6e95d6d80b37919ef9ca9482. No merge.

Interpretation: weak cross-domain complementary prediction signal on two structurally different continental panels, not proof of auditory dominance, vertical flight-height separation, or sensory cause of a vegetation association. North American PAVD at ~96 km is not European R50; compare relative performance only, not slope magnitude. The first-stage recorded-label association and acoustic detectability remain confounded. Species availability filter and narrow genus support limit generality.
