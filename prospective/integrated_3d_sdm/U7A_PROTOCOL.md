# U7A — measured-stratum scale-dependent functional differentiation (2026-12-06 JST)
Exploratory follow-up to U6A; VNV4 at 1d922524fcc0a63a8ad4518ef98601f38a1e9440 already establishes nonidentification of whole-height FD and conditional observed-interval FD. Here test ADDITIONAL measured fine-stratum trait variance over coarsening, with conditional randomization preserving coarse species allocations. San Rafael previously inspected for prediction; no untouched hypothesis confirmation. Trait availability checked before protocol, not outcomes.

Inputs exact pins below. Three primary nominal-effort campaigns: Paranapiacaba 3 layers (117 captures), Salto Morato 3 (1200), San Rafael 4 (448; text-table only, conflicting effort/height, nominal equal). Silva 4-layer CF/F in same BDFFP landscape kept as separate unknown-effort diagnostic; reject species row if either condition total mismatch; not combined with primary. Do not use Pedras Grandes, Bernard, or pooled duplicates. No open-ended cap or density conversion: response is **recorded capture allocation conditional on positive observed total**, not integrated true height mass. All intervals ordinal and source-specific; 2 groups not a standardized absolute height; no unobserved heights allocated and no 7-layer pseudo-observations. Literal species keys only; no aliases. Source-specific trait domains: physical wing log AR/log WL from archived macro_foraging_wings standardize using all complete positive rows (population SD); acoustic log PF from manuscript traits all positive rows similarly; skeletal standardized digit ratios from JDF29 full.scaled indices 3/4. Keep separate matched rosters and denominator; no cross-domain comparison as if same taxa. Primary >=5 captures per taxon in complete table, >=2 taxa and positive variance; flag <=3 taxa as sparse; report coverage, species, count totals and trait range. Equal species weights primary; count weights sensitivity. 

For probability mass q_s over actual observed strata (raw y/sum y), total trait variance T = sum_s w_s ||x_s-mu||^2. For groups g, p_g=sum_s w_s q_sg, B=sum_g p_g||mu_g-mu||²/T; empty groups contribute zero. Full partitions 3 or 4 single strata, coarse primary 3: [0] vs [1,2]; 4: [0,1] vs [2,3]. Fine increment Delta=Bfull-Bcoarse (nested law of total variance, necessarily nonnegative), share Delta/Bfull if positive. Alternative coarse split 3: [0,1] vs [2]; 4: [0] vs [1,2,3]. Never outcome-select split. Two reference distributions: (a) fixed species and fine-layer margins across all strata; (b) shuffle labels only within each coarse group holding each taxon's group counts and all fine-layer totals fixed. (b) tests whether additional fine sorting exceeds that expected from coarse composition and finite counts. Generate 1999 fixed-seed independent random tables per primary domain/panel/setting, via random permutation of capture labels conditional on margins; 999 sensitivity draws. Descriptive exchangeable-record references, no independent record or forest p-values. Summarize means, central 95% intervals, observed-minus-reference and fraction exceeding 97.5th quantile; aggregate primary equal-weight campaign statistics over same supported campaigns per domain; null aggregate computed drawwise, not formal inference. Compare full FD to (a) and increment to (b). Sensitivities count>=1/10, +0.5 pseudocount on complete admitted cells for both observed and permuted tables, count weights, alternate split; one at a time. Pseudocount-adjusted q preserves coarse equality across permutations, weights use original totals. Do not pick favorable cases. Margins, coarse invariance, B+W identity, independent Rao pairwise variance, nested monotonicity checked. No causal adaptive inference; observed capture distribution depends on gear detection, placement, historical taxon concept and effort. Do not claim cross-forest scale law based on 3 campaigns or >2 layers as proof of improved ecological resolution. No model refit, atlas or main update. Save result/code and decision; JS execution only unless Node separately run.

Exact input pins:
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
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "silva": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/silva2020_table1.csv",
    "1cba7712b62498f22224387cc2a187feda1263c4"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ]
}
