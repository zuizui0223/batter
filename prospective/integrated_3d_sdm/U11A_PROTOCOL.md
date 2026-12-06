# U11A — resource amount versus allocation and functional partition
2026-12-06 JST. Exploratory re-scoring of already frozen Cistrone external forecasts, NOT new fit to same 20 plots. Prior recorded-total resource regression closed, CRH3 structure gate failed, earlier fixed diet updates mixed. New endpoint: FD of mean allocation AND distribution of observed replicate count FD, not species log-loss retuning. Source exact archived extracts 20 plots/40 prey rows/680 pass rows/1301 passes, 1123 insects. Original paper 10.1016/j.foreco.2026.124382, earlier archived source audit, no newly verified local effort or synchronized dates. Same study. Three diet-complete exact species from frozen cutoff5 forest-held forecast (B. barbastellus, N. leisleri, P. pipistrellus), common wing AR/WL and PF measured roster. No trait substitutes. Use fixed standardization of log AR/WL over 57 complete rows and log PF over 67 positive rows in manuscript traits. In each plot species count >=1 primary, >=5 and >=10 sensitivity; >=2 species with positive trait variance, flag <=2 as degenerate scalar FD fraction identical across axes. No support promotion at <5 species, one landscape.
Define H0 horizontal resource total (sum ground+canopy), V total insect layer log ratio, Vmf common moth/fly log ratio mean weighted across original three species, D species-specific moth/fly weighted log layer ratios. Scalar H0 multiplying both layer intensities cancels exactly in normalized q; check identity, do NOT claim total has no biological effect (interaction/context or total activity possible). Baseline frozen all-trait q from earlier archived external predictions, same as prior resources.py. Fixed beta=.5 primary, beta=1, pseudocount .25/1, count cutoff10 external training sensitivity (frozen forecasts), wing-only base sensitivity. Compare B baseline; V adds beta*log((total canopy+.5)/(total ground+.5)); M common diet; D local species-specific diet; F species-specific forest-average moth/fly logratio, controls local placement. Preserve prior diet arithmetic, no tuning. Also descriptive resource totals and distribution contrast per plot (two-order absolute difference in canopy fractions; not prey availability calibrated).
Primary predicted FD=B/T from equal-taxon q; observed raw passes conditional on known roster and total. For count replicate predictive FD simulate independent binomial counts per species given observed n, use common fixed-seed uniform draws across models (4096 per plot; 8192 seed repeat primary). Exact binomial inverse CDF; no inferred detection independence or joint ecological distribution. Report mean predicted FD, FD of mean, MAE point and expected, CRPS empirical exact sorted sample identity, marginal 90% coverage and width; same plot weights. Compare D vs M/F/B/V with identical support. Count-weighting not primary. Report sparse plot removal (>=3 species) as sensitivity. Save primary per plot, all settings, no independent validation claim. Verify old plot-prey logloss for 19 plots on cutoff5 and beta.5 to 1e-8, all source margins, FD decomposition and mass, binomial normalization, CRPS brute check, H0 invariance. No new operational map. Separate Salto source census: monthly fruit availability measured, species captures pooled annually; no species-month join, no fill from guilds; no temporal FD inference. Literature screening: Adams 2009 DOI10.1016/j.foreco.2009.08.002 has 3 heights and insect abundance but only published summary recovered, not new raw joint source. No cross-study fit; no climate/season mechanism inference.
Exact pins:
{
  "prey": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_structure_prey.csv",
    "d6e819e43669fecc5228f585cda8e4e05a9ccd83"
  ],
  "obs": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/italy_passes.csv",
    "b188ea3a83c2b7b1e31a81047e2db252c237176e"
  ],
  "pred": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/species_predictions.csv",
    "9ca0541e9faf51282af946390ebbc21a1f17e098"
  ],
  "traits": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "4918c802c8eced5472e6e6bf791ee597abd6973f"
  ],
  "old": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/resource_scores.csv",
    "64beb99e349a1cc9c65c97f9e761e13772af2e5d"
  ],
  "fruit": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_monthly_supply.csv",
    "fd688a96d29dea6def97737fb1dec7051285911f"
  ]
}
