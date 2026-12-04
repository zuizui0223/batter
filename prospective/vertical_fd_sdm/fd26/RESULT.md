# FD26 — reconstructed primary atlas and continuous forest-loss gradient

Frozen at 706ab667dd243e439472bd21ab021259934d0fbb; [run 47306546654](https://github.com/zuizui0223/batter/actions/runs/47306546654), job 144950908812, artifact [15826588805](https://github.com/zuizui0223/batter/actions/runs/47306546654/artifacts/15826588805), ZIP SHA256 bd8ba7dd1cd32ba47b37f8157c83d19d0b20f5152e4fd685b34bd8f2e33109a6 (Actions API digest, not locally rehashed). Artifact includes primary reconstructed cell table, all eight profile scenarios and four domains in metrics NPZ, exact reconstructed overlap, all 3024 gradient rows, and domain scenario summaries. All eight source ZIPs checked by script; no new fit or raw redistribution. FD2 original reference means replayed, and FD24 1925-cell/53793-native support and 180 regional/global reference aggregates reproduced (max absolute discrepancy 5.551115123125783e-16); 1200 explicit Rao arithmetic checks max 6.661338147750939e-16. This is numerical reconstruction, NOT byte-identical original FD24 archive recovery.

## Global absolute-height primary P3 reference
Common F/A/I3 support: 1925 cells. Relative percent changes of mean vertical Rao beta/gamma (not total FD, population, or observed behavior):

| Assumption | Flight | Acoustic | Integrated |
|---|---:|---:|---:|
| A22 affine | -1.08 | -1.29 | -1.13 |
| B22 truncation joint renormalization | -5.21 | -7.60 | -5.78 |
| B_eq22 equal species | -3.79 | -3.64 | -4.05 |
| C22 uniform redistribution | -17.38 | -17.89 | -16.58 |

B22 acoustic change is larger relatively but smaller in percentage points (-0.184 vs -0.385 flight); ranking reverses with equal-species renormalization. No robust acoustic-versus-flight ranking claimed across assumptions; six profile sensitivity ranges overlap. On all-domain common finite support of 1115 cells, B22 F/A/T/I3 relative changes -3.95/-6.96/-1.59/-3.96%; B_eq22 -3.53/-2.92/-4.21/-3.80%. 810 primary cells cannot be used for all-domain fractions, especially coded all-invertebrate diets. Do not interpret undefined dietary ratio as zero or diet as measured prey partition. Different estimands, not independent observations.

## Continuous loss exposure (primary >=80% pilot coverage)
Actual reconstructed FD24 overlap 183 coarse cells before coverage threshold, no region-label mismatches. Primary 143 cells (Africa 20, East Asia 33, South America 90), six profile variants, 3024 gradient rows overall. 100%-coverage support 18/13/71, insufficient for fitted gradients in first two regions. Loss versus annual mean height-change Spearman -0.257/+0.078/-0.129 (primary). 

B22 absolute, P3 reference, same F/A/I3 support. Slopes per 10 percentage points sampled forest-loss proxy, response in beta/gamma percentage points, adjusted baseline H20 and baseline fraction; bracket leave-one-coarse-block-out range, not a CI:

| Region (cells/blocks) | Flight | Acoustic | Integrated |
|---|---:|---:|---:|
| Africa (20/5) | -1.031 [-1.259,-0.444] | -0.467 [-0.571,-0.267] | -0.687 [-0.801,-0.387] |
| East Asia (33/5) | -0.395 [-0.523,+0.531] | -0.151 [-0.197,+0.014] | -0.288 [-0.377,+0.212] |
| South America (90/6) | -0.629 [-0.878,-0.361] | -0.145 [-0.194,-0.093] | -0.197 [-0.299,-0.093] |

All primary adjusted slopes negative but East Asia changes sign under block omission. Unadjusted rank correlations differ, including positive for all three B22 South American domains. Only three outcome-blind selected tiles, five/six spatial blocks, weak exposure-height association, and timing gate failed. Conditional response only; no independent ecological calibration, no causal forest loss or actual FD claim. Baseline adjustment is descriptive and can induce mathematical coupling because outcome is change. q is wing-trained. No inference of universal sensitivity from these slopes. FD25C exact original-file hashes remain unavailable; this separate reconstruction is validated against archived aggregates, not an original archive substitution. Main unchanged.
