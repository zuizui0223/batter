# FD14 — hierarchical diet shrinkage and conditional context transfer

Decision: strict and conditional primary advancement gates failed; no new height-model fit, resource preference estimates or geographic atlas. Source-open protocol committed before scoring at 83a836ccf29d4a8c95c28f3a49a838cbb92f9889. Same FD13 observations, not new independent field data. The models use equal sample-normalized detected-order presence profiles, not diet biomass or prey selection. No measured local prey availability or transferable coordinates in input tables. Target region/season observations are withheld in the strict model; C uses other-species diets in that context and is not a zero-shot forecast. The model is a compositional hierarchical shrinkage and residual calibration, not a fitted spatial random field.

## Results

Primary strict support: Alberdi 59 groups, 245 samples, five held regions; Andriollo 26 groups, 94 pooled samples, three seasons and nine colonies. H estimates the shrinkage weight from nested training-only validation, no inner fallback in primary. Squared Hellinger losses (N pooled, S species, M half N/S, H nested shrinkage):

|Dataset/split|N|S|M|H|
|---|---:|---:|---:|---:|
|Epp region|.203854|.225423|.201917|.206901|
|Zeale region|.213121|.222524|.206565|.209558|
|Plecotus season + colony|.166217|.168357|.158974|.161859|
|Epp site|.225547|.215899|.211751|.209816|
|Zeale site|.232302|.211314|.212694|.208904|
|Plecotus colony|.142208|.137960|.133658|.134819|

Primary calibrated subset: 52 groups/214 samples/3 regions per primer, 26 groups/94 samples/3 seasons for Plecotus. Target species excluded from all sentinel profiles; two or more sentinel species with >=5 samples each. C applies full average residual on sqrt-composition scale, C_half fixed half residual. K = mean sentinel profile, B = (K+H)/2. C primary relative reduction against H: Epp +7.1644%, Zeale -4.3682%, season+colony +13.8482%. C_half sensitivity +6.7125%, +3.7523%, +17.9876% respectively (vs H). C_half is not promoted post hoc; all sensitivity settings not uniformly positive, two geographic contexts missing sentinel support and several count settings lack three folds. Andriollo target >=5 excludes all 27 groups, cannot score. Colony-only sentinel calibration impossible because each colony has just one taxon. Site-only primary support is only three groups in two sites. No universal ecological inference or p-value. See full saved tables.

## Reproduction and audit

Run `python run_fd14.py /path/to/archives` then `python audit_fd14.py /path/to/archives` with numpy, pandas, scipy. Requires pinned original `fd12-source-intake.zip`, `bat_vertical_fd_FD2.zip`, `global-acoustic-traits-329.zip`, and prior `bat_vertical_fd_FD13.zip` or sibling fd13/results/summary.csv. Source bytes and FD2 q archive pins checked. FD2 and acoustic data were checked for provenance, not used to predict diets. FD13 N/S/M means and cohort counts replay on all 22 supported settings. Production 102,684 scalar checks, max error 4.663e-15; separate audit 3,844 checks, max error 8.882e-16; 130 primary calibrated target-group forecasts and 32 nested shrinkage selections recomputed from raw data using a separate implementation. No new biological validation. GitHub stores compact tables and scripts; complete derived results in user ZIP. All code/data licenses remain source-specific.

Next distinct objective: independent paired prey availability/diet records to test whether cross-species shared diet residual reflects resource composition; compare with observer/primer/site controls and preserve independent evaluation. No reuse of known primary results to select a winning adjustment. Main unchanged.
