# Night weather and bat sonar across 369 ranges

![Observed frequencies and relative propagation benefit](sonar.svg)

The driest range quartile averages 38.3 kHz and the wettest 67.5 kHz. The added reach of 25 vs 50 kHz is 3.15 vs 4.25 m. This is opposite to the prediction that extra long-range benefit is greatest in dry environments. Genus-block reassignment of frequencies gives no evidence of improved range from the observed matching. These calculations test propagation in isolation. They cannot identify the evolutionary driver.

## Reproduction

Run here with NumPy, pandas, SciPy, numcodecs, matplotlib and curl. Frozen ranges.npz and diet.csv are supplied. Keep sibling environmental_ou_v1. Set OPENBLAS_NUM_THREADS=1. The ERA5 refresh downloads about 1 GB. Weather.sha256 records the compressed inputs at analysis time. If any downloads fail, repeat weather.py and check hashes before proceeding.

```
python weather.py 2020 2015 2024
python sample.py 2020 2015 2024
sha256sum -c Weather.sha256
python physics.py
python stats.py
python exchange.py
python check.py
python spline.py
python figure.py
```

range.py is an optional regeneration of the range mask using the input files of trait_niche_evolution_v1/inputs.sh after download. diet.csv contains foraging_group and diet_invertebrate_pct from database/tables/traits.csv.gz at 6a4f4a54138023bfea0e586d112f09fc2937493a. Other ecological data and phylogenies inherit the environmental_ou_v1 sound sample. See https://github.com/google-research/arco-era5 for the weather archive and https://doi.org/10.1002/ece3.4088 for acoustic context.

## Sampling and physics

* 14,470 approximately equal-area range cells, 215,729 species by cell memberships. At each cell on the 15th UTC date of each month of three years use the closest synoptic time (00/06/12/18 UTC) to local solar midnight, approximate solar altitude below -6 degrees. Select nearest ERA5 land pixel (land mask at least 0.5) within 100 km, excluding 163 centers. This is a coarse range proxy. No actual call times or flight altitudes. T and dew point at 2 m, surface pressure. Warm analysis excludes nights below 10 C as an illustrative activity window. 368,806 warm cell-times, weighted equally within each range. No local abundance weighting. night includes cold nights.
* Saturation pressure and oxygen/nitrogen relaxation from ISO 9613-1 type equations, extended to ultrasound. Vapor pressure from dew point capped at saturation. For target range R in m, solve 40 log10 R + 2 alpha R = B. B bundles source level at 1 m plus target strength minus threshold. Illustrative 50 dB baseline, 40 and 60 alternatives. The small-target sensitivity adds 40 log10(min(f/50 kHz,1)) dB. Beam direction, call intensity, hearing, clutter, prey scattering and behavior are not measured. Distances are standardized model scenarios, not actual species performance.
* species.csv exact_abs and exact_range use the recorded species frequency at every warm sample. Interpolated columns use a frequency grid. check.py verifies direct solutions and two fixed weather cases. spline.txt reports cubic interpolation sensitivity. quartiles.csv uses species means based on mean square-root precipitation in the parent range grid, not ERA5 rainfall.
* stats.csv reports standardized PGLS with negative log peak frequency as response, log mass and family and realm indicators in every model. Profile Pagel lambda by ML on a 0.05 grid, 20 trees. Coefficient ranges are across trees, p values are median unadjusted two-sided t approximations conditional on lambda, not independent replications. gain is AICc improvement over controls. benefit is added reach at 25 vs 50 kHz. veg averages standardized tree cover, height and LAI. diversity is sampled cohort overlap only. Direct denotes the preceding measured-source flag. Insect denotes primary diet flag plus at least 90 percent invertebrates. Prey is the subset with insect order shares. These are diet records, not flying insect densities. No mediation or direct selection is established. Range overlap can induce residual spatial dependence.
* exchange.csv compares each observed frequency with random reassignment within a block (family by realm, genus, or family by realm by 0.5 log mass bin). Only non-singletons enter. Expected values average all assignments including self. Null intervals and p values use 4999 permutations. p_better tests longer mean reach, p_two any departure. Nominal tests across sensitivities are exploratory. The strongest negative difference is very small and attenuated within genera.
