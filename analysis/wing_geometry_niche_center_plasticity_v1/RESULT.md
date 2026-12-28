# Distinct trait correlates of niche position and forest-conditioned plasticity
2026-12-28. Parent PR142 cfa83f315596e893bd342cde700859f47ce55f14. PLAN committed before fit. All eligible canonical capture/acoustic panels screened; no new trait imputations, no canonical edits. Run `python analysis/wing_geometry_niche_center_plasticity_v1/run.py` from repository root with parent dependencies. Large generated CSVs stored gzip-compressed.

## Main results
Fruit capture: center 118 panel-species rows, 24 forests, 16 species; repeated GEDI 64 rows, 13 forests, 11 species. Aerial acoustic center 28 rows, 8 forests, 13 species; repeated GEDI only 13 rows, 5 forests, 5 species, below predeclared gate. Pooled capture 155 rows/24 forests/28 species for center and 76/13/16 for plasticity, not independent replication. Pooled acoustic center 35/8/19. Other guilds insufficient.

Forest-balanced panel×guild×family fixed effects for center; additionally species FE for plasticity, so estimated interactions represent relative differences in within-species response. Upper share in [0,1] response, signed log SD trait coefficients; plasticity per additional frozen SD of upper30 PAVD (30–35 m). Linear share model, not direct estimates of absolute height or probability constrained to [0,1]. Approximate max forest/species deletion SE; primary Holm family 20 tests including unavailable. 

| Trait | Fruit center beta [95% interval] | Fruit plasticity beta [95% interval] | Aerial acoustic center beta [95% interval] |
|---|---|---|---|
| Digit ratio | +.711 [.058, 1.365] | +.125 [-.613,.862] | +.124 [-.262,.510] |
| AR | +.092 [-.466,.650] | -.120 [-.723,.483] | -.158 [-.436,.119] |
| WL | -.222 [-.762,.317] | -.005 [-.868,.858] | +.064 [-.598,.727] |
| Body mass | +.154 [-.155,.462] | -.021 [-.542,.500] | -.148 [-.681,.385] |
| Peak F | +.059 [-.151,.268] | -.135 [-.412,.141] | -.233 [-.531,.066] |
| Bandwidth | -.161 [-.529,.207] | -.086 [-.709,.537] | -.293 [-.822,.236] |

Digit ratio center raw p=.03486, Holm=.697; all other primary interval estimates include zero and Holm=1 for other focal terms. Primary corrected evidence not established. Phylogenetic sensitivity (unweighted prior REML, iid species and full shared-history covariance, variance ratios fixed in deletion fits) fruit center digit ratio +.624 [.219,1.029], p=.005 (unadjusted sensitivity); other traits not resolved. No BDFFP +.720 [.108,1.331], forearm+mass +.641 [.046,1.236], all forest/species single omissions positive (.670–.746; .432–.820). Source-matched canonical and same-study Crane LSA geometry only 10 species, digit +.663 and +.364 respectively; both broad intervals crossing zero. Acoustic aerial center peak -0.224 [-.453,.005], p=.054 in phylogenetic sensitivity; direction negative for peak and bandwidth under every forest/species omission in primary but not statistically resolved. 

## Same-cohort functional contrast
Exact same 64 fruit capture panel-species rows, 11 species, 13 forests, for center and plasticity:
| Conditional partial R2 | Center | Plasticity |
|---|---:|---:|
| Digit ratio | .3659 | .0214 |
| AR+WL | .0393 | .0278 |
| Peak+band | .0696 | .2226 |
| AR alone | .0199 | .0253 |
| WL alone | .0087 | .000027 |
| Peak alone | .0097 | .0936 |
| Band alone | .0645 | .0142 |

R2 on FE-residual variation, full .561 center and .277 plasticity with different FE/residual denominator. Conditional deletion R2 descriptive, not directly comparable tests across models, two-term blocks vs one-term bone have different df. No causal or inferential claim of division of labor; matched center digit beta +.684 [-.444,1.811], phylo center +.545 [-.061,1.151]. Full all-forest center digit partial R2 .379. Critical distinction: strong descriptive contrast is NOT solely due to different sample selection, but matched sample is small and intervals broad.

## Which acoustic and wing signals?
Fruit plasticity peak and bandwidth negative in every single forest and species deletion. Peak forest deletion range -.198 to -.043, species -.200 to -.053. Band forest -.340 to -.001, species -.336 to -.001. Peak direction persists after forearm, BDFFP exclusion, upper20, near20 and lower adjustment (upper30 term -.136); band remains negative in those options. Lower density separate model gives positive peak +.109 and gap +.219, but broad intervals. AR upper30 -.120 becomes +.011 after lower density adjustment; direction not stable. Wing loading close to zero conditional on body mass, NOT equivalence. WL and mass VIF about 12 in fruit center and plasticity; likely difficult to separate mass from area. Digit ratio VIF 1.30–1.54. No exact rank deficiency in main fits, but WL parameter uncertainty is substantial. Phylogenetic slope covariance sensitivity gives fruit peak -.121 [-.403,.161], phylogenetic slope variance ratio on boundary zero; not evidence phylogeny unimportant. Same-source Crane fruit plasticity only 6 species; effort-known native multilayer center only 7 species and repeated plasticity 3; native unrestricted repeat 6. Aerial repeat cannot be inferred.

## Ecological synthesis and limits
Results support targeting different axes: digit morphology as strongest candidate for baseline position of frugivorous bats and acoustic response to upper-canopy structure as candidate for plasticity. The peak-frequency signal appears especially relevant to plasticity within fruit capture, distinct from the cross-species acoustic center relationship in aerial acoustic data. These associations do not establish a functional division or causality, and no primary adjusted result is significant. Species FE constrain time-invariant species differences but do not fully isolate detection, sampling design, environmental confounding or phylogenetic response structure; weight and covariance sensitivity differ. Effort-known true multilayer centers and width insufficient for this joint comparison. Source geometry is compiled, not same-individual measurement; precise wing-load interpretation especially conditional on mass, no evidence of absence. Next bottleneck: matched recorded acoustic aerial taxa across forests and same-source wing shape data, not more forecast models.
