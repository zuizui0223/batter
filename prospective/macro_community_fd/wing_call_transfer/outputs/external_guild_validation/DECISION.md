# Decision — open versus narrow wing contrast passes; narrow guild equivalence support STOP

2026-12-01 JST. External classification design bb0c10bdadcd1b5600bafbdd4541227ef110ebdf, source admission and roster clarification a41c63aba6c8b622752389a32aade28d0259fcfd. Source run 46600843319, artifact 15463069010 independently verified ZIP SHA256 ec369e6aaaf4b6a75edf79ecab6e87018eed0ecd4f49ba981f5bdc0b2b725029; original Jung & Threlfall Table S2 file 12702617, SHA256 55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae, publisher MD5 verified, CC BY 4.0, doi:10.6084/m9.figshare.6931133.v1. Original continuous trait values not used.

Exact local execution of external_guild_validation.py archived at 2f2b4ec8a10bb3759b5df6d566dccfec581fa86b; Git blob 7796ee45e3bee7087df39b17ba966b714e020847 matches executed local file, SHA256 90ede707b833d3820c63ac916d8429fb0a211a0e6c8b03a45e2c146aad7328b5. Local JSON SHA256 c9da6750b88f78d651293338badc08ea119356c2f45916942e088549d829a005. All four input SHA256 and three binary member checks, exact join counts, positive traits, positive-definite covariance, direct GLS verification passed. 174 raw data rows, 166 valid strict binomials, 73 match fixed V55B 160-name roster. OA14, EA27, ET4, NG12, NF16. Seven source versus acoustic family label differences (six spelling Mollossidae/Molossidae and Murina suilla source Miniopteridae vs acoustic Vespertilionidae); retained source names, used predeclared acoustic family labels for deletion.

## Open versus narrow (OA14 vs NG+NF28; n=42)
PGLS log trait ~ open indicator + log BM, fixed lambda=1, mean 20-tree Brownian correlation, conditional t intervals. Percentage ratios, not raw mean differences.

| trait | OA relative to narrow | 95% CI | raw p | Holm p |
|---|---:|---:|---:|---:|
| AR | +12.2401% | +0.3142 to +25.5839% | .0442240 | .0442240 |
| WL N/m2 | +37.6828% | +12.6204 to +68.3225% | .00259113 | .00518227 |

Both primary gates pass. Sensitivity lambda 0/.5/1: AR +23.3416/+20.5998/+12.2401%; WL +48.8027/+43.0761/+37.6828%. All signs positive; leave-one-family-out lambda1 point estimate ranges AR +9.7402 to +40.1263%, WL +33.7735 to +51.5090%; not all deleted samples necessarily significant. PF and duration descriptive only (lambda1 -24.7447%, CI -48.0514 to +9.0186%; +88.6390%, CI +8.3126 to +228.5367%). No claim of causal selection, a new independent observation sample, or direct height use.

## Narrow flutter versus narrow gleaning
NF 16 species in 2 genera (Rhinolophus 10, Hipposideros 6), NG 12 species in 5 genera. Fails frozen >=3 genera per arm. No inferential NF-NG PGLS, TOST, repeated convergence analysis or endpoint substitution. The 108-species self-classified original code/roster/results are not present on the inspected branch; this 42-species comparison is external labeling on a different fixed roster, not exact replay. Its direction supports the coarse guild-wing association independently of the user's own assignment, not independence of trait measurements or guild definitions from morphology/calls. The user's reported original NF-NG wing confidence intervals are not evidence of equivalence. No general sensory superiority, no fine vertical partitioning claim, V55B FAIL remains unchanged. No main merge/submission.
