# Figure plan and captions — v0.6

The manuscript follows the five claims in Results 3.1–3.5. Use the claim-by-evidence matrix as Table 1, not a duplicate sixth figure. Figures 1–5 now have editable SVG summary drafts. Figures 3–5 summarize existing source values rather than regenerating geographic raster maps. Previous v0.5 figure files are retained unchanged.

| Figure | Role | Panels and evidence |
|---|---|---|
| 1. Common allocation hierarchy | Main fitted result | Horizontal stacked bars for full 89-taxon random model, measured 29 and 24, conditional-mean 72 and 3 imputation draws. VS01–VS01b. [SVG](figures/fig1_spine_v0.6.svg) |
| 2. Baseline trait transfer | Predictive evidence | A: ordinary and strict forest/genus transfer C/P/T/E; B: 86 common rows P/W/D/A/T and sequential wing + conditional digit/frequency attribution. VS02–VS06. [SVG](figures/fig2_spine_v0.6.svg) |
| 3. Forest context | Variation versus prediction | Capture/acoustic context share and conditional score ranks, CE(T)−CE(E) gain by forest, conditioned-margin community difference with reference mean and upper quantile; E22, VS01–02. [SVG](figures/fig3_context_v0.6.svg). |
| 4. Macroecological geography | Distinct regional endpoint | 234-taxon common-support clade reconstruction (S004), FHD richness versus reported plant-diet composition (E01–02), and documented food geography New/Old World with profile-PC adjustment (S028). [SVG](figures/fig4_macro_v0.6.svg). |
| 5. Conditional vertical projection | Consequence and limit | Same-support pair overlap examples, seven-band fit and Salto sensitivity, stronger community FD references. X09, S047 and E25; old .657 scenario only. [SVG](figures/fig5_projection_v0.6.svg). |

**Figure 1.** Latent and balanced-reference allocation variance shares. The full 89-taxon capture model has no fixed measured-trait terms. In the measured and imputed models, fixed predictor variances are evaluated over balanced species-by-forest products and added to fitted latent variances, excluding diagonal working observation variance. Imputation draws are sensitivity scenarios, not confidence intervals. The independent species-by-forest term is shown separately from structured forest context.

**Figure 2.** Cross entropy of observed upper/lower counts (lower better), averaged over conditions within species and over species within forest. A, common intercept C, five random kernels P, P plus measured baseline traits T, and T plus forest structure/context E. Forest withholding covers 94 rows; forest-plus-genus withholding covers 88. B, matched 86-row trait-block diagnostic, P, W (forearm and aspect ratio), D (W plus digit ratios), A (W plus peak frequency), T (all five). The gain attribution conditions the two-block Shapley calculation on W; W−P is sequential. It is not a variance partition or causal attribution. Panels A and B do not use identical rows.



**Figure 3.** (A) Primary capture/acoustic phylogenetic forest-context shares; conditional score-reference p values are not component intervals or a test of differences between methods. (B) Observed mean absolute species total-variation difference and fitted count-conditioned reference means and upper central-95% reference quantiles, with assumed dispersion rho. (C) Forest-specific CE(T)−CE(E) for ordinary and strict holdouts; positive indicates environmental gain. Different scored rows between designs; both fail the majority gate.

**Figure 4.** (A) 20-Ma clade reconstruction reductions for strategy, wing and mass on matched 234-taxon mapped support; descriptive known-pool reconstruction, not novel-region prediction. (B) Foliage-height diversity slopes and spatial-bootstrap intervals for richness and reported plant-diet composition on different response and regional supports; no formal difference test, composition analysis post-outcome. (C) Held-area documented-food increments with/without detailed foliage PCs; different lineages, shared analytical pipeline. Not actual food availability.

**Figure 5.** (A) Original 71-taxon conditional two-layer scenario Schoener D; example pairs on identical within-pair horizontal support. (B) Seven-band known nominal effort CE: flat versus full profile, ordinary, strict and Salto omission. (C) Community species-TV MAE: training mean versus canopy (ordinary), common versus canopy under matched binomial and beta-binomial references (five forests jointly held). Reference and canopy evaluated on same rows within each contrast; lower better. These are conditional prediction and scenario endpoints, not actual overlap, true continuous height or realized FD.

**Production status:** [Figures 1–2 inputs](FIGURE_INPUTS_v0.6.json), [Figures 3–5 inputs and source pins](FIGURE_INPUTS_CONTEXT_MACRO_v0.6.json). Build with `node build_spine_figures_v0.6.cjs` and `node build_context_macro_figures_v0.6.cjs`. Draft SVG exports, not visually proofed journal files. No new biological model fit. Existing geographic raster artifacts remain separate.
