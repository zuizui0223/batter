# Result (run once after commit 6d716dc4, 2026-12-25)

**Test A passes the registered rule.** At the same ground height, insect-eating bats with narrower-band calls were recorded relatively more in canopy gaps than under closed canopy.

| Set | Species | rho | P, trait shuffle | P, tree |
|---|---:|---:|---:|---:|
| Mean of both forests | 12 | +.76 | .0012 | .0059 |
| Aargau (32 plots pooled) | 9 | +.92 | .0008 | .0029 |
| Belarus (8 plots) | 6 | +.60 | .118 | .125 |

**Belarus alone does not pass.** Its rho falls to -.30 when plot K1 is left out. Aargau carries the result.

- Minimum 1 record: +.60, P .002/.019. Minimum 10: +.65, P .022/.051.
- Peak frequency instead of bandwidth: +.82, P .0001/.0002 (Aargau +.71, Belarus +.93). Leaving out one Belarus plot gives +.29 to +.93.
- Leaving out any one species: mean rho +.61 to +.90.
- B (descriptive): three of eight Belarus plots have enough records in every cell. No direction can be claimed for how a gap changes the height sorting.
- C (descriptive): gap use in Aargau goes with upper-layer use in the five other European forests, which share no records with Aargau: rho +.70, 9 species, P .023/.060.

## What this allows
The call trait that sorts species by height also sorts them by canopy openness at one height. That fits one axis from enclosed to open space. It is European, rests mostly on one study region, and agrees with the guild-level ratios already published by the Aargau authors, so it is supporting evidence for the mechanism and not a new discovery on its own. Loud, low, narrow-band calls from bats above the trees may reach a ground detector more easily through a gap; this data cannot separate that from habitat use. It says nothing about whether taller or denser forests change the sorting.

## Changes after registration
1. run.py used a column name for peak frequency that does not exist in the species table. The run stopped after the main test had been printed. The column was defined and the script rerun with the same seed; the main result is identical.
2. Test C looked for `Belarus_E1`, but the survey table says `Belarus`, so the first output left Belarus out (+.72, P .018, shuffle only). extra.py includes it and adds the tree null. The values above are the corrected ones.
3. The one-plot-out check for peak frequency was added afterwards.
