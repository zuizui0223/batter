# U6A — transfer of a conditional multistratum count mixture to San Rafael
2026-12-06 JST. Post U4A/U5A and VNV3/3a; target data and old scores already inspected, explicitly exploratory external diagnostic, not an untouched confirmation. VNV3 archived decision at d593f2422a61d308d4525eb77726a1bbcfd29996; J needs actual PAVD/canopy, absent in San Rafael. No J score and no imputed profile. Refit reduced K only using exact earlier donor observations, without any San Rafael fitting or width selection. Do not import VNV2b dyad sigma or interpret slope sigma as metre SD. The original VNV3a full curve extrapolation failure and U2 source stop remain.

## Training and models
Use VNV3 known-effort exact 29-taxon JDF roster with >=1 vouchers, source-literal normalized name match, >=5 pooled captures, at least two taxa per condition. Five forests, 36 panels, 21 taxa, 1197 captures in primary; assert. Same nominal bounds/relative effort as VNV3, average rate over net envelope, including Salto open-upper scenario cap25; alternate cap15 and cap35, omit Salto; count>=10 sensitivity. No Silva/BDFFP unknown effort. Forest-equal then taxon-equal objective, each panel's negative log count kernel divided by total n, ridge .05/2 sum coefficients squared, as VNV3. K features common t and t^2 plus BM Cholesky row times t and t^2, t=(z-17.5)/10. One latent random slope per taxon-forest (one pooled panel here). Nine atoms with standardized binomial(8,.5) shifts times sigma; weights choose(8,k)/256. Grid sigma {0,.25,.5,1,1.5,2,3}; choose minimum training penalized loss (ties smallest). Compare F0 flat, Fmix zero fixed center with same train-only width grid, K0 fixed K at sigma0, Kmix full K refit separately at every width and training objective selection. Fmix controls for nonspecific extra dispersion. Same prediction operator as VNV3: 3-point Gauss quadrature within intersected 5m bands; compare finer quadrature. Separate count-vector log-kernel loss (omitting multinomial combinatorial constant same across models; conditional on observed taxon total n) and mean-proportion CE, TV, count-weight versions. Marginal exact binomial-mixture central 90% intervals, coverage and normalized width, not joint confidence or actual height. Numerical PMF check by enumeration n=3, gradient finite difference, convergence, probabilities, same n across models.

## External diagnostic
Primary >=5 San Rafael exact JDF names (5 taxa/271 captures) conditional on four sampled nets, primary methods geometry and nominal equal effort, no fixed mean fit on target. Report >=1/10 target thresholds for primary train setting, both methods/Table4 geometry and upper-two net effort multipliers .5/1/2 (unverified scenarios, all models same). For each donor sensitivity score primary target threshold under all six geometry/effort variants. Also score primary matched roster at equal effort with count weights. Report all, no selection on target. San Rafael outside MD1 training, but prior target outcome known. No independent source calibration, local canopy, upper-layer data, joint occupancy, true flight height, or global map; if mixture improves counts but not means or very wide, say so. No operational/main update. Original source text-only arithmetic verification and effort/height inconsistencies retained. Save complete results and runnable code; JS execution, standalone replay only if actually run.

Exact inputs (repo base 8cfb117818ef1bfa96a957e5285848eb541828b8):
{
  "field": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv",
    "e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
  ],
  "south": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/southern_tables.csv",
    "2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"
  ],
  "salto": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/plant_wing_height/resource_reversal/salto_captures.csv",
    "a95e516c7bb4d636f90badce91aab150e71ffb05"
  ],
  "input": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_INPUT_20261205.json",
    "5de1ad8d9c84116a60469168f30d7e85d203c71d"
  ],
  "jdf": [
    "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json",
    "b55265000636c27c0385b86e3c3805ff57fc660c"
  ],
  "san": [
    "prospective/integrated_3d_sdm/U4A_san_rafael_counts.csv",
    "3ca2e6239f9cc21ccb23c3781c12c024090b729c"
  ]
}
