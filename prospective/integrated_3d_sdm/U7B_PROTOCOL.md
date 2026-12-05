# U7B — matched-taxon fine-scale trait sorting in continuous and fragmented forest
2026-12-06 JST. Follow-up to U7A, prior unmatched outcome known, exploratory. Silva et al. 2020 DOI 10.3390/d12020067 Table 1 (https://www.mdpi.com/1424-2818/12/2/67), CF continuous forest (9 sites), F pooled 1/10/100-ha fragments (8 sites). Pooled archive; no independent plots in table, unknown layer-specific effort, unresolved published table margins, no source cell corrections. Reject species if either condition's row sum disagrees with printed total. Do not combine with Bernard. This is secondary analysis of one original study, not new biological replication.
Use U7A trait scaling and exact literal names. Match >=5 captures IN EACH condition separately for each domain (wing AR/WL, skeletal digits, acoustic PF), then intersection across all three domains; same fixed taxon weights in CF and F, equal primary. If <2 taxa or zero trait variance stop. Record n and trait coverage. At four observed strata compare fine B4 and coarse B2 with [0,1] and [2,3] groups, Delta=B4-B2, contrast F-CF. This is fraction of trait variance in capture allocation, not height-use. Same common pooled count weights sensitivity, >=1/10 per condition, pseudocount .5, all eight positive cells strict sensitivity. Also report leave-one-taxon contrast range for primary, no outcome selection. All-domain same-roster only: joint contrast of mechanical (average wing and skeletal) minus acoustic contrasts; sparse roster flagged; domains not independent.
Null: within each coarse band (two fine strata), fix per-taxon condition-specific coarse totals, per-taxon pooled fine totals, and each condition's fine totals. This removes coarse composition and permits common condition-specific fine-layer odds offsets. Under a common per-taxon fine odds across conditions up to that common offset, CF upper fine count x_i has mass proportional choose(nCF_i,x_i)*choose(nF_i,k_i-x_i) on feasible support, conditional on sum x_i = observed CF fine total. Compute exact suffix DP and sample independent conditional draws (3999 primary, 999 sensitivities). Combine independent coarse-group draws, compute Delta contrast using same weights, report mean, central 95% range, observed minus mean, tail fraction only as descriptive reference. In same all-domain roster use identical null draws for three axes and joint contrast. Not ecological p-values: pooled captures may be dependent and condition-by-species detection differences not eliminated. Count weights constant across conditions using pooled totals; pseudocount applied only at evaluation. Check row and column margins, invariant coarse FD, nested decomposition, DP toy exact enumeration, sampling normalization. Additional alternative coarse boundary not used for inference (would need different multilevel sampler); report observed contrasts for lower-only vs upper 3 split as sensitivity only. No fitting or mapping. JS execution; Node wrapper not claimed executed. Save source-pinned code/results; main untouched.
Exact inputs:
{
  "wing": [
    "prospective/macro_community_fd/wing_call_transfer/outputs/macro_foraging_wings/species.csv",
    "5799ff9d0e37a71eeccc932526c839be2c890889"
  ],
  "call": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv",
    "4918c802c8eced5472e6e6bf791ee597abd6973f"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ],
  "silva": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/silva2020_table1.csv",
    "1cba7712b62498f22224387cc2a187feda1263c4"
  ]
}
