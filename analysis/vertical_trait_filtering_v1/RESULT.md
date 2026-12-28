# Vertical functional trait sorting versus filtering (exploratory)
## Ecological question
Do the skeletal and acoustic axes differ among heights because trait means shift, or also because layers selectively narrow the range of functional strategies? This is a community-level observed-distribution analysis, not a forecast or SDM accuracy task.

## Data and outcome
Frozen PLAN was committed before fitting. Primary source-derived binary upper/lower profiles: capture 177 profiles, 39 taxa, 17 forests (18 panels); acoustic 32 profiles, 20 taxa, five forests. Same species weighted equally before allocating its observed relative profile. For each method, each trait residualizes other two traits, body mass and family using unique complete-case species. Layer weights normalized separately. Contrast is upper minus lower, divided by within-panel equal-species SD (means) or variance (dispersion). Permutations shuffle the residual vector within family globally, same assignment for repeated species. 4999 permutations; approximate exchangeability, not a phylogenetic model or causal filtering proof. Holm across all 12 primary endpoints. Equal forest means. Complete-case selection and observation biases remain; binary profiles not physical heights, methods and faunas differ. The local forest_species snapshot was unchanged by the later PR122 BDFFP correction (PR122 description); multi profiles use corrected PR123 frozen file. No imputed traits.

| Method | Trait | Conditional mean upper-lower | Forests with expected direction | Raw permutation p | Holm p | Dispersion upper-lower |
|---|---|---:|---|---:|---:|---:|
| Capture | Finger | +0.3924 | 15/17 upper larger | .0398 | .4776 | +0.2899 |
| Acoustic | Peak | -0.5116 | 5/5 upper lower | .0868 | .9548 | +0.1146 |
| Acoustic | Band | -0.4939 | 3/5 upper narrower | .1116 | 1 | -0.1117 |

All dispersion p >= .4356; none of the mean or dispersion endpoints meets multiplicity-corrected threshold. Direction survives deleting any one forest for these three means but does not supply independent tests; forest observations share species. Capture finger direction is consistent with prior findings, not newly independent corroboration. Acoustic complete-case finger also negative (-.4780, raw p=.126); cannot attribute contrasting trait roles to guild vs observation method. No claim of a universal constriction of functional space at either end of the forest. Acoustic upper/lower difference in peak and bandwidth may reflect detection as well as real utilization. Strict documented-effort multi-layer coverage only two capture forests (11 taxa) and one acoustic forest (six taxa) after gates; no inference for multi-layer here. No FD map over geography or absolute use.

## Interpretation for the paper
Functional composition shifts vertically, consistent with species sorting on distinct skeletal and sensory axes in the prior broader analyses. The new distinction is *trait composition versus variation*: directional sorting need not imply narrower functional diversity at a given height. Present the current dispersion estimates as inconclusive, not evidence of equivalence or absence. No fresh positive finding independent of existing DB; the next ecological question should focus on the mechanistic constraints on vertical composition within resource/foraging guilds, not predictive accuracy. CICRA/OMÉ exact species-layer tables still unrecovered (public catalog/abstract only); no forest additions.
 
Reproduce: OPENBLAS_NUM_THREADS=1 python analysis/vertical_trait_filtering_v1/run.py. Outputs all tests, forest panel contrasts, residuals and coverage. The direct overlay, scaling and corrected multilayer profiles are parent version inputs. No canonical changes.
