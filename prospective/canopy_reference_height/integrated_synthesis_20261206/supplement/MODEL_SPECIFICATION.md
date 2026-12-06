# Supplementary methods — explicit conditional allocation models

6 December 2026. Readback specification of the archived implementations. This appendix does not introduce a new model or change any fitted coefficient.

## S1. Repeated dyad model

For pair \(a,b\), forest \(f\), condition \(c\), use the Fisher noncentral hypergeometric conditional law \(p_{fc}(x;\theta)\) in the main text. The conditioning margins are each taxon's recorded total and the pair's pooled upper count. Non-informative tables (one possible upper count) are not scored. Retain taxa with at least five records and an exact archived tree match; exclude Pedras Grandes. The repeated-pair archive requires at least three distinct informative forests. This eligibility uses the archived support, not a prospective prediction of the roster. For test forest \(f_0\), donor grid weights are

\[
\pi_{-f_0}(\theta)\propto
\exp\{-\theta^2/(2s^2)\}
\exp\left\{\sum_{f\ne f_0}\frac{1}{C_f}\sum_c
a_{fc}\log p_{fc}(x_{fc};\theta)\right\}.
\]

Here \(s=3\), \(\theta=-12,-11.75,\ldots,12\), \(C_f\) is the number of donor conditions for this dyad, and \(a_{fc}=1\) primarily or \(\min(1,30/(n_a+n_b))\) in the conservative cap sensitivity. The two predictions use
\[
p_B(x)=\sum_{\theta}\pi_{-f_0}(\theta)p_{f_0c}(x;\theta),\quad
p_C(x;j)=\sum_{\theta,k}\pi_{-f_0}(\theta)\frac{{8\choose k}}{256}
p_{f_0c}(x;\theta+(k-4)j/4).
\]
The shifts have mean zero and standard deviation \(j\sqrt2/4\). The grid is \(j=0,1,2,3,4,6,8,12\). The inner validation excludes both the outer forest and the inner scoring forest from the donor posterior. Require two other donor forests, at least four inner scoring forests and ten dyads, select minimum weighted loss (smallest tied grid index). Score \(-\log p(x)/(n_a+n_b)\), average conditions within a dyad/forest, then dyads, then forests. The extra-width reference B already includes finite-donor uncertainty under this specified discrete and tempered likelihood, not all observation or parameter uncertainty. Priors \(s=1.5,6\) are fixed sensitivity settings. EXT1 calibrates the grid using only the original archive, not its target table. See [VNV2b implementation](../../vnv2b.cjs) and [EXT1 implementation](../../independent_panel_20261206/ext1.cjs).

## S2. Multistratum model

Let \(h\) be ground-relative nominal height in metres, \(t=(h-17.5)/10\), \(L_s\) the row of the fixed 29-taxon Cholesky factor, and \(v_s=(\mathrm{FL}_s,\mathrm{PF}_s,\mathrm{D3}_s,\mathrm{D5}_s)\) the four standardized log traits (D3/D5 are digit/forearm ratios). For forest \(f\) and absolute 5-m band \(b\), let
\[
p_{fb}=\log(1+\mathrm{PAVD}_{fb}/0.1)
-\frac17\sum_{b'=1}^7\log(1+\mathrm{PAVD}_{fb'}/0.1).
\]
The full J design is the concatenation
\[
X_{sfb}(h)=(t,t^2,\ tL_s,t^2L_s,\ tv_s,t^2v_s,\
p_{fb},p_{fb}t,p_{fb}\mathrm{PF}_s,
p_{fb}\mathrm{D3}_s,p_{fb}\mathrm{D5}_s,
t(H_f-25)/10).
\]
This comprises 74 coefficients with the original 29-column kernel; the K sensitivity retains the first \(2+2(29)=60\). Here \(H_f\) is the archived canopy height. The phylogenetic basis and trait scale are externally fixed rather than estimated separately in each held fold; held capture allocations are not used. Let \(\eta(h,u)=X(h)\beta+ut\). In sampled interval \(I_z=[a_z,b_z]\), total nominal effort \(e_z\) gives
\[
m_z(u)=\frac{e_z}{b_z-a_z}\int_{a_z}^{b_z}\exp\{\eta(h,u)\}\,dh,\quad
P_z(u)=m_z(u)/\sum_{z'}m_{z'}(u).
\]
Split each integral at all 5-m absolute band boundaries and use three-point Gauss–Legendre quadrature on each piece. This is a relative recorded-intensity observation operator with an assumed uniform effort density within each nominal interval, not a calibrated detection model. For the unknown-effort BDFFP training sensitivity, add three condition-specific nuisance offsets relative to the first stratum. A shared latent shift applies across conditions of the same species and forest.

For primary width \(\sigma\), \(u_k=\sigma(k-4)/\sqrt2\) with weights \({8\choose k}/256\); the 17-atom sensitivity uses \(k=0,\ldots,16\), \(u_k=\sigma(k-8)/2\). For each known-effort species-forest row \(r\), with counts \(n_{rz}\) and total \(n_r\), the training objective is
\[
-\sum_r\frac{w_r}{n_r}\log\left[
\sum_k w_k\prod_z P_{rz}(u_k)^{n_{rz}}\right]
+\frac{0.05}{2}\|\beta\|^2,
\quad w_r=\frac1{F S_f}.
\]
Here \(S_f\) is the number of retained taxa at forest \(f\). In the BDFFP sensitivity use the joint product across conditions within each species-forest group and divide by their combined total; nuisance coefficients have penalty 0.001 rather than 0.05. The fixed baseline is \(\sigma=0\). Select the width from \(0,0.25,0.5,1,1.5,2,3\) by the minimum training penalized marginal objective, smallest near-tied index; all fits start from zero. This differs from VNV2b's inner-validation selection. Use the fixed L-BFGS optimizer and numerical tolerance checks in [VNV3 implementation](../../vnv3.cjs). The strict holdout excludes the entire focal genus and the forest. A stationary penalized optimum and finite grid do not identify a true biological variance.

Held score is the per-record negative log mixture of count kernels, without the common multinomial coefficient. Mean-allocation CE is instead \(-\sum_z(n_{rz}/n_r)\log E[P_{rz}(u)]\). These are different targets. Both are shown in Table S3; no model selection using one to hide deterioration in the other.

## S3. FD prediction and averaging

Normalize \(Q_z=g(P)_z\propto P_z(b_z-a_z)/e_z\) for the integrated sampled-union operator; rate-only and recorded proportion operators are separate sensitivities. The transform of a mean is not the mean of the transform. The layer-centroid identity in the main text follows by expanding the squared norm; the overall species trait centroid and variance are constant under fixed weights. For model scenarios, U independently draws an atom per taxon in the held forest, S shares the same atom across all taxa, and Z uses a fixed zero-width fitted allocation. F uses flat intensity so recorded probabilities are proportional to nominal effort. Each replicate samples multinomial counts conditional on the observed species totals, then recalculates the same FD statistic as for observed counts. No observed upper-layer counts are used for fitting or width selection. Each candidate gets the same roster/totals; U/S do not estimate a general dependence matrix. 8,192 primary replicates and 4,096 sensitivities, with fixed common-random-number design and independent-seed repeat, from [VNV5 implementation](../../vnv5.cjs). The post hoc direct reference is the empirical distribution of observed FD among the other scoring forests, not environmental regression. [LIT1 implementation](../lit1_direct_fd.cjs). See Table S4 for all scores and calibration diagnostics.

## S4. Reproduction scope

From repository root, run the three source-pinned build scripts using Node.js:

```sh
D=prospective/canopy_reference_height/integrated_synthesis_20261206
node "$D/figures/build_figures.cjs"
node "$D/figures/build_support_figures.cjs"
node "$D/supplement/build_supplement.cjs"
git diff --exit-code -- "$D/figures" "$D/supplement"
```

The referenced Git commits must exist in the local repository. The branch-specific workflow fetches the four pinned source commits and executes the commands with no statistical refitting. It checks exact tracked output reproduction and renders all five SVG files. Standalone model scripts and archived result JSONs are preserved separately. This is not a blind re-analysis of new observations or a reproduction of every original source extraction.
