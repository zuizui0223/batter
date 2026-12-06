# Supplementary tables — source-pinned results

6 December 2026. These are readback/reaggregation tables, not refits. Positive gain means lower loss for the variable model. Binary capture FD, multistratum count FD, and acoustic diagnostics are distinct estimands. All displayed percentage values derive from unrounded stored numbers. Forests, species, conditions and dyads overlap. No additional ecological test or outcome selection.

## Table S1. Exact analysis support by forest-condition

| Forest | Condition | Archive taxa rows | Archive records | Eligible tree-matched ≥5 | Dyad tables | FD rows | FD captures | Multistratum rows | Multistratum captures |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Amana | pooled | 56 | 904 | 29 | 143 | 17 | 660 | 17 | 660 |
| BDFFP | pooled | 24 | 872 | 24 | 114 | 11 | 639 | 0 | 0 |
| Caparu | pooled | 15 | 80 | 5 | 6 | 0 | 0 | 0 | 0 |
| Catuaba | pooled | 23 | 73 | 8 | 18 | 0 | 0 | 0 | 0 |
| Dzibilchaltun | pooled | 12 | 151 | 6 | 1 | 0 | 0 | 0 | 0 |
| Guacharacal | pooled | 13 | 170 | 5 | 8 | 0 | 0 | 0 | 0 |
| Madre Selva | pooled | 32 | 221 | 12 | 51 | 7 | 128 | 7 | 128 |
| Makiling | pooled | 19 | 1325 | 10 | 0 | 0 | 0 | 0 | 0 |
| Mocoa | pooled | 20 | 181 | 10 | 18 | 5 | 69 | 5 | 69 |
| Palanan | pooled | 8 | 1243 | 8 | 0 | 0 | 0 | 0 | 0 |
| Paracou | pooled | 73 | 2716 | 46 | 143 | 23 | 2152 | 0 | 0 |
| Paranapiacaba | pooled | 13 | 87 | 5 | 3 | 0 | 0 | 2 | 43 |
| PedrasGrandes | pooled | 22 | 332 | 0 | 0 | 0 | 0 | 0 | 0 |
| Pinkaiti | logged | 49 | 509 | 12 | 36 | 6 | 152 | 0 | 0 |
| Pinkaiti | unlogged | 49 | 486 | 11 | 36 | 6 | 107 | 0 | 0 |
| RioDoce | pooled | 13 | 586 | 13 | 30 | 8 | 367 | 0 | 0 |
| Rio Itaya | pooled | 20 | 195 | 12 | 31 | 5 | 78 | 0 | 0 |
| SaltoMorato | pooled | 25 | 763 | 15 | 21 | 0 | 0 | 5 | 297 |

Archive includes Pedras Grandes (excluded from primary analyses); archive rows include sparse taxa. Binary effort ratios and original source labels are in `forest_support.csv`. Dyad-table totals repeat species records, so do not sum counts across dyads. Multistratum rows include middle-stratum captures in Paranapiacaba and Salto; their binary counterparts exclude them.

## Table S2. Support overlap

| Support | Unique species-condition-forest keys |
| --- | --- |
| binary_fd | 88 |
| repeated_dyad_species_rows | 150 |
| multistratum | 36 |
| fd_dyad | 72 |
| fd_multi | 29 |
| dyad_multi | 29 |
| all_three | 24 |
| union | 168 |

The key is a nominal forest-condition-species identity, not a unique individual or a proof that two source surveys are identical. Overlap of multistratum and binary rows can involve different stratum totals.

## Table S3. Repeated-dyad and multistratum count sensitivities

| Analysis | Setting | Target | Forests | Rows/tables | Fixed | Variable | Gain | Improved |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| VNV2b | primary | conditional margins | 14 | 659 | 0.065716 | 0.055655 | 0.010061 | 11/14 |
| VNV2b | cap30 | conditional margins | 14 | 659 | 0.058898 | 0.054455 | 0.004443 | 10/14 |
| VNV2b | prior15 | conditional margins | 14 | 659 | 0.062900 | 0.053631 | 0.009269 | 11/14 |
| VNV2b | prior6 | conditional margins | 14 | 659 | 0.067458 | 0.057749 | 0.009709 | 11/14 |
| VNV2b | count10 | conditional margins | 12 | 184 | 0.046557 | 0.038753 | 0.007804 | 9/12 |
| VNV2b | omit_Pinkaiti | conditional margins | 13 | 553 | 0.066704 | 0.056472 | 0.010232 | 10/13 |
| VNV3 | primary | count vector | 5 | 36 | 0.763535 | 0.744579 | 0.018956 | 4/5 |
| VNV3 | primary | mean CE | 5 | 36 | 0.763535 | 0.856232 | -0.092697 | 2/5 |
| VNV3 | count10 | count vector | 5 | 23 | 0.832630 | 0.742290 | 0.090340 | 4/5 |
| VNV3 | count10 | mean CE | 5 | 23 | 0.832630 | 0.819334 | 0.013296 | 2/5 |
| VNV3 | omit_salto | count vector | 4 | 31 | 0.933406 | 0.772174 | 0.161232 | 3/4 |
| VNV3 | omit_salto | mean CE | 4 | 31 | 0.933406 | 0.825947 | 0.107459 | 2/4 |
| VNV3 | salto15 | count vector | 5 | 36 | 0.803558 | 0.739349 | 0.064210 | 4/5 |
| VNV3 | salto15 | mean CE | 5 | 36 | 0.803558 | 0.836877 | -0.033318 | 2/5 |
| VNV3 | salto35 | count vector | 5 | 36 | 0.745721 | 0.741901 | 0.003820 | 3/5 |
| VNV3 | salto35 | mean CE | 5 | 36 | 0.745721 | 0.856844 | -0.111123 | 1/5 |
| VNV3 | K | count vector | 5 | 36 | 0.791319 | 0.719661 | 0.071659 | 4/5 |
| VNV3 | K | mean CE | 5 | 36 | 0.791319 | 0.876054 | -0.084735 | 1/5 |
| VNV3 | atoms17 | count vector | 5 | 36 | 0.763535 | 0.744935 | 0.018600 | 3/5 |
| VNV3 | atoms17 | mean CE | 5 | 36 | 0.763535 | 0.848145 | -0.084611 | 2/5 |
| VNV3 | penalty10 | count vector | 5 | 36 | 0.768699 | 0.721828 | 0.046871 | 3/5 |
| VNV3 | penalty10 | mean CE | 5 | 36 | 0.768699 | 0.875774 | -0.107075 | 2/5 |
| VNV3 | BDFFP_training | count vector | 5 | 36 | 0.758032 | 0.735659 | 0.022374 | 3/5 |
| VNV3 | BDFFP_training | mean CE | 5 | 36 | 0.758032 | 0.874531 | -0.116499 | 2/5 |
| VNV3 | strict | count vector | 5 | 36 | 0.855332 | 0.781761 | 0.073571 | 4/5 |
| VNV3 | strict | mean CE | 5 | 36 | 0.855332 | 0.950378 | -0.095046 | 1/5 |

All VNV3 mean-allocation cross-entropies are shown even when they deteriorate. BDFFP enters only training in its sensitivity; the held score remains effort-known. VNV2b predicts conditional dyad count probabilities; VNV3 count-vector log kernels omit the common multinomial coefficient. Do not compare absolute losses across these targets.

## Table S4. FD predictive distributions and the direct empirical reference

| Setting | Operator | Domain | Forests | Z | U | S | F | Direct | Z−U | S−U | Direct−U | Wins U vs Z |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| primary | integral | skeletal | 5 | 0.12180 | 0.09068 | 0.11784 | 0.12933 | 0.11352 | 0.03111 | 0.02716 | 0.02283 | 3/5 |
| primary | integral | acoustic | 5 | 0.08199 | 0.09531 | 0.12913 | 0.14650 | 0.13503 | -0.01332 | 0.03382 | 0.03972 | 2/5 |
| primary | rate | skeletal | 5 | 0.09469 | 0.05913 | 0.06786 | 0.07269 | 0.06824 | 0.03556 | 0.00872 | 0.00910 | 3/5 |
| primary | rate | acoustic | 5 | 0.05364 | 0.05670 | 0.08940 | 0.09803 | 0.08559 | -0.00306 | 0.03270 | 0.02889 | 3/5 |
| primary | recorded | skeletal | 5 | 0.09259 | 0.05932 | 0.06713 | 0.07239 | 0.06943 | 0.03327 | 0.00781 | 0.01011 | 3/5 |
| primary | recorded | acoustic | 5 | 0.05383 | 0.05706 | 0.09107 | 0.10037 | 0.08457 | -0.00323 | 0.03401 | 0.02751 | 3/5 |
| count10 | integral | skeletal | 5 | 0.12252 | 0.08481 | 0.13667 | 0.14800 | 0.12645 | 0.03771 | 0.05186 | 0.04164 | 3/5 |
| count10 | integral | acoustic | 5 | 0.14955 | 0.10251 | 0.16604 | 0.17255 | 0.13778 | 0.04704 | 0.06353 | 0.03527 | 3/5 |
| omit_salto | integral | skeletal | 4 | 0.16848 | 0.09869 | 0.10224 | 0.13343 | 0.14108 | 0.06979 | 0.00354 | 0.04238 | 3/4 |
| omit_salto | integral | acoustic | 4 | 0.08013 | 0.06971 | 0.06825 | 0.08829 | 0.10004 | 0.01042 | -0.00146 | 0.03032 | 3/4 |
| salto15 | integral | skeletal | 5 | 0.12274 | 0.08821 | 0.10800 | 0.11794 | 0.11352 | 0.03452 | 0.01979 | 0.02530 | 3/5 |
| salto15 | integral | acoustic | 5 | 0.07807 | 0.08168 | 0.10943 | 0.12690 | 0.10920 | -0.00361 | 0.02775 | 0.02751 | 2/5 |
| salto35 | integral | skeletal | 5 | 0.11911 | 0.09315 | 0.12559 | 0.13712 | 0.11352 | 0.02596 | 0.03244 | 0.02037 | 3/5 |
| salto35 | integral | acoustic | 5 | 0.09646 | 0.10049 | 0.13869 | 0.15585 | 0.14678 | -0.00403 | 0.03819 | 0.04628 | 1/5 |
| K | integral | skeletal | 5 | 0.10938 | 0.08177 | 0.12796 | 0.12959 | 0.11352 | 0.02760 | 0.04619 | 0.03174 | 4/5 |
| K | integral | acoustic | 5 | 0.11852 | 0.09159 | 0.14202 | 0.14699 | 0.13503 | 0.02693 | 0.05043 | 0.04344 | 3/5 |
| atoms17 | integral | skeletal | 5 | 0.12214 | 0.09287 | 0.11395 | 0.12959 | 0.11352 | 0.02927 | 0.02108 | 0.02065 | 3/5 |
| atoms17 | integral | acoustic | 5 | 0.08225 | 0.10329 | 0.12456 | 0.14699 | 0.13503 | -0.02105 | 0.02127 | 0.03173 | 2/5 |

CRPS lower is better. Z=fixed; U=independent species slope atoms; S=shared slope; F=flat intensity; Direct=other-forest empirical FD, not fitted environmental regression. Combined-domain VNV5 transfer gate false; U/S primary comparison and LIT1 primary direct-reference gate true. See `fd_prediction_sensitivity.csv` for coverage and width as well as wins vs S and direct. Neither gate establishes true flight-height FD calibration.

## Table S5. Observed FD-axis sensitivity

| Setting | Forests | Taxa | Rows | Records | Skeletal / wing excess (pp) | PF excess (pp) | Difference (pp) | Skeletal / wing stronger |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| primary | 8 | 28 | 88 | 4352 | 8.110 | 10.144 | -2.034 | 5/8 |
| count10 | 4 | 23 | 43 | 3458 | 16.213 | 17.994 | -1.780 | 2/4 |
| recorded | 8 | 28 | 88 | 4352 | 7.501 | 10.228 | -2.728 | 5/8 |
| pseudo | 8 | 28 | 88 | 4352 | 7.018 | 7.820 | -0.803 | 5/8 |
| voucher2 | 8 | 24 | 76 | 3738 | 7.600 | 8.376 | -0.776 | 5/8 |
| conventional5 | 4 | 14 | 35 | 2779 | 8.971 | 9.328 | -0.357 | 2/4 |
| conventional10 | 3 | 12 | 21 | 2396 | 4.784 | 17.668 | -12.884 | 1/3 |
| acoustic_digit5 | 1 | 7 | 7 | 792 | 0.522 | 0.488 | 0.033 | 1/1 |
| acoustic_digit10 | 1 | 5 | 5 | 774 | 2.510 | 2.955 | -0.444 | 0/1 |
| acoustic_conventional5 | 4 | 18 | 29 | 91585 | 2.676 | 11.258 | -8.582 | 1/4 |
| acoustic_conventional10 | 3 | 15 | 18 | 91373 | 1.114 | 3.661 | -2.547 | 0/3 |

Acoustic rows are separately tabulated observation units, not captures. Conventional AR/WL and digit-ratio analyses use different trait scales and rosters. Structural regression admission remains false. Fixed-margin reference subtraction is descriptive, not an independent-record significance test.

## Table S6. Matched species rosters, all comparisons

| Cutoff | Transform | First | Second | Shared taxa | First D (pp) | Second D (pp) | Sign switch |
| --- | --- | --- | --- | --- | --- | --- | --- |
| primary | rate | Amana / pooled | BDFFP / pooled | 8 | -15.099 | -34.101 | no |
| primary | raw | Amana / pooled | BDFFP / pooled | 8 | -21.807 | -32.529 | no |
| primary | pseudo | Amana / pooled | BDFFP / pooled | 8 | -11.982 | -28.695 | no |
| primary | rate | Amana / pooled | Madre_Selva / pooled | 7 | -0.012 | 1.312 | yes |
| primary | raw | Amana / pooled | Madre_Selva / pooled | 7 | 1.029 | 1.312 | no |
| primary | pseudo | Amana / pooled | Madre_Selva / pooled | 7 | 0.336 | 1.146 | no |
| primary | rate | Amana / pooled | Paracou / pooled | 13 | 3.479 | -20.263 | yes |
| primary | raw | Amana / pooled | Paracou / pooled | 13 | 1.840 | -1.768 | yes |
| primary | pseudo | Amana / pooled | Paracou / pooled | 13 | 2.231 | -7.663 | yes |
| primary | rate | Amana / pooled | Pinkaiti / unlogged | 5 | 4.931 | 0.235 | no |
| primary | raw | Amana / pooled | Pinkaiti / unlogged | 5 | 5.412 | -0.028 | yes |
| primary | pseudo | Amana / pooled | Pinkaiti / unlogged | 5 | 4.051 | 0.218 | no |
| primary | rate | Amana / pooled | RioDoce / pooled | 5 | -2.818 | 0.950 | yes |
| primary | raw | Amana / pooled | RioDoce / pooled | 5 | -4.946 | 1.278 | yes |
| primary | pseudo | Amana / pooled | RioDoce / pooled | 5 | -5.265 | 0.591 | yes |
| primary | rate | Amana / pooled | Rio_Itaya / pooled | 5 | 2.120 | 0.182 | no |
| primary | raw | Amana / pooled | Rio_Itaya / pooled | 5 | -0.807 | 0.182 | yes |
| primary | pseudo | Amana / pooled | Rio_Itaya / pooled | 5 | 1.088 | 0.118 | no |
| primary | rate | BDFFP / pooled | Paracou / pooled | 10 | -21.298 | -21.027 | no |
| primary | raw | BDFFP / pooled | Paracou / pooled | 10 | -23.984 | -3.707 | no |
| primary | pseudo | BDFFP / pooled | Paracou / pooled | 10 | -17.011 | -13.588 | no |
| primary | rate | Madre_Selva / pooled | Paracou / pooled | 5 | -1.225 | -18.088 | no |
| primary | raw | Madre_Selva / pooled | Paracou / pooled | 5 | -1.225 | 0.452 | yes |
| primary | pseudo | Madre_Selva / pooled | Paracou / pooled | 5 | -0.711 | -8.044 | no |
| primary | rate | Madre_Selva / pooled | Rio_Itaya / pooled | 5 | 1.088 | 0.182 | no |
| primary | raw | Madre_Selva / pooled | Rio_Itaya / pooled | 5 | 1.088 | 0.182 | no |
| primary | pseudo | Madre_Selva / pooled | Rio_Itaya / pooled | 5 | 1.028 | 0.118 | no |
| primary | rate | Paracou / pooled | Pinkaiti / logged | 5 | -33.268 | -2.529 | no |
| primary | raw | Paracou / pooled | Pinkaiti / logged | 5 | -8.062 | -1.964 | no |
| primary | pseudo | Paracou / pooled | Pinkaiti / logged | 5 | -20.733 | -1.239 | no |
| primary | rate | Paracou / pooled | Pinkaiti / unlogged | 5 | -5.511 | 40.236 | yes |
| primary | raw | Paracou / pooled | Pinkaiti / unlogged | 5 | -0.282 | 18.294 | yes |
| primary | pseudo | Paracou / pooled | Pinkaiti / unlogged | 5 | -4.919 | 31.926 | yes |
| primary | rate | Paracou / pooled | RioDoce / pooled | 7 | -24.235 | 7.248 | yes |
| primary | raw | Paracou / pooled | RioDoce / pooled | 7 | -12.771 | 1.634 | yes |
| primary | pseudo | Paracou / pooled | RioDoce / pooled | 7 | -9.795 | 4.355 | yes |
| count10 | rate | Amana / pooled | Paracou / pooled | 10 | 2.172 | -21.012 | yes |
| count10 | raw | Amana / pooled | Paracou / pooled | 10 | 0.981 | -3.639 | yes |
| count10 | pseudo | Amana / pooled | Paracou / pooled | 10 | 2.006 | -11.494 | yes |
| count10 | rate | BDFFP / pooled | Paracou / pooled | 5 | -25.881 | -6.688 | no |
| count10 | raw | BDFFP / pooled | Paracou / pooled | 5 | -35.289 | -1.927 | no |
| count10 | pseudo | BDFFP / pooled | Paracou / pooled | 5 | -26.041 | -8.790 | no |

These are overlapping forest-condition pairs, not independent biological replicates. All three transforms and both strict pairs retained.

## Table S7. Exploratory external capture challenge (EXT1)

| Setting | Supported dyads | Fixed | Variable | Gain | Improved dyads |
| --- | --- | --- | --- | --- | --- |
| primary | 4 | 0.081370 | 0.067537 | 0.013833 | 3/4 |
| raw | 4 | 0.079245 | 0.060418 | 0.018827 | 3/4 |
| count10 | 1 | 0.049616 | 0.049236 | 0.000380 | 1/1 |
| omit_S_lilium | 3 | 0.087806 | 0.072731 | 0.015074 | 2/3 |
| cap30 | 4 | 0.087888 | 0.072236 | 0.015652 | 3/4 |
| prior15 | 4 | 0.080786 | 0.066342 | 0.014444 | 3/4 |
| prior6 | 4 | 0.082080 | 0.065602 | 0.016478 | 3/4 |

One newly transcribed forest only; width tuned in the frozen original donor archive. The ten-capture criterion leaves one dyad; the full FD gate was not met. No ecological height or detector calibration.

## Numerical readback

- source_rows: 486
- fd_roster_rows: 88
- dyad_checks: 39
- multistratum_rows: 36
- score_replays: 138
- max_score_error: 0

All primary panel counts, dyad eligibility, multistratum binary endpoints and aggregate predictive scores above were checked from the pinned stored inputs. The fit code itself was not rerun.
