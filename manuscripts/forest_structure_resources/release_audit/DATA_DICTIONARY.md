# Data dictionary — core release audit
Scope: the central fixed-input files used by G1/G2/G3/G6 and conditional atlas replay. See INPUT_MANIFEST.json for exact versions. Source-level definitions take precedence over generic terms. This is not yet a complete dictionary of every historical result or all original raw inputs.

## field_inventory.csv (594 harmonised species-condition rows)
One row per method × forest × condition × taxon. Not individual-level bat records. Source-specific sampling units, strata and effort are retained in FIELD_SOURCE_LEDGER_v1.0.2.csv.
| Field | Definition/unit |
|---|---|
| forest | Archived landscape label; same forest can have multiple panels or methods |
| method | capture or acoustic; never pool as interchangeable units |
| condition | Archived sampling condition, e.g. pooled or logged/unlogged |
| species | Normalized archived taxon identifier; underscores separate binomial terms |
| low, high | Recorded counts in the designated lower/upper sampled strata; acoustic units vary by original study; no imputation of missing counts |
| effort_ratio | Nominal upper/lower sampling exposure ratio; not calibrated catchability |
| source | Archive provenance class/label, see original source ledger |
| source_species | Original archived taxon label |
| records | Combined record total for eligibility |
| tree_match | Whether taxon matched archived tree |
Empty fields must remain missing. Positive nominal exposure and method-specific eligibility applied by original scripts. Do not infer physical height from stratum names.

## JDF29_INPUT_20261205.json and JDF29_RESULT_20261205.json
- source_blobs: immutable source paths, refs, hashes. traits: species, FL, LD3, LD5 (lengths in original source units, millimetres in Castillo-Figueroa Table 1), vouchers (source count), AR dimensionless aspect ratio, PF reported frequency of maximum energy (kHz), AR_ref/PF_ref original reference codes, physical_old_roster flag.
- sites: archived forest vegetation/site covariates and coordinates; source-specific canopy/profile construction preserved in original methods. rows: capture observations with low/high and effort_ratio; K_triangle: lower triangular covariance/kernel on archived ordered taxa.
- full.scaled: trait vector used by frozen calculations; G1–G3/G6 use zero-indexed columns 3 and 4 for digit ratios and 1 for PF. These are fixed transformed/scaled values, not raw units or newly measured values. Other metadata and model arrays retained in original result.

## G1–G3/G6 archived outputs
- y = log[(h+0.5)/(l+0.5)/e] after proportional cap of total at 30 when specified; e nominal exposure ratio. q = upper share from effort-adjusted recorded rates or designated fixed transformation. q is not observed flight-height probability.
- G1: per-target observed y, predictions, donor count, target forest/panel, model and calibration; M0 common allocation, M1 known-species donor baseline; local-anchor M0a/M2/M3 use available local observations. MSE squared log-odds, MAE absolute log-odds, rank agreement proportion with half ties; TV total variation of normalized layer composition.
- G2: exact matched trait roster per target/donor comparison, observed/predicted F; M0 zero partition, M1 baseline prediction, Fmean/Fmed observed donor summaries, Qmean F of mean donor q. MAE is a fraction, not percent unless multiplied by 100. Target, donor and matched roster support vary.
- G3: pair A/B condition IDs and shared species roster, na/nb totals, ha/hb upper counts, K pooled species upper counts, total constrained panel-upper sum; 1,999 exact conditional tables per pair. Transform rate/raw/pseudo/cap30; reference summaries conditional on margins. D=F_digit−F_PF; ΔD signed contrast change. G6 r is pair-order agreement, J=max(0,2r−1)|ΔD|, not ecological causal index.

## Original atlas ZIP and replay tables
- H.csv: parent grid ID, species, H horizontal suitability index (not calibrated probability). env.gz: fine-cell row/col and coordinate x/y, latitude/longitude, parent row/col, canopy/profile environmental covariates; parent ID = parent_row×360+parent_col. Refer to original metadata for projected CRS and precise product units; do not guess.
- species.csv: species, plant_fraction, AR, PF, alpha (baseline logit intercept), q_ref archived reference upper allocation, forests training-support count; *_z scaled trait, *_canopy/*_profile fixed interaction coefficients. No new SDM fit. parents.csv original parent summaries: upper_mass weighted mean q; remaining legacy TV/trait summaries documented in original atlas protocol.
- b57.zip/fine_trait_mapping.csv: species, family, genus, coarse strategy, AR, WL_N_m2 (wing loading N/m²), LD3_FL/LD5_FL dimensionless digit-to-forearm ratios, EO/CD sensory variables and skeletal_n2 provenance/sample indicator; exact upstream definitions/rights review outstanding. EO/CD not used in this replay.
- atlas_parent_geometry.csv.gz: each row = parent × roster × weighting × trait axis. lat/lon parent centre degrees; fine_cells count; n number of locally matched taxa; roster common or allthree; weights suitability or equal; axis skeletal, PF, or physical; species semicolon-delimited roster. R normalized allocation heterogeneity, G unsigned trait alignment, F raw between-layer fraction, all dimensionless. R_new/G_new/F_new scenario means; delta=F_new−F; R_term/G_term exact symmetric contributions averaged over fine cells; cov=mean(RG)−mean(R)mean(G). Each parent mean is over fine cells, not product of mean R and G. Negative delta is conditional modeled change, not an actual loss.
- atlas_original_domain_replay.csv.gz: same geometry quantities, original physical or skeletal domain (tag), capped lower-only scenario. Different perturbation from mass-preserving main scenario.
- atlas_readback.json: aggregated counts, overlap, geometry identities and verification receipt. Geographical model cells are not independent field observations. Parent IDs and species membership must be checked for source restrictions before public release.
