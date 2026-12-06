# B63B frozen protocol — regional transfer of food-taxonomic identity

2026-12-06 JST. Exploratory new empirical endpoint after B63A; freeze before scoring plant-genus/species/family intersections or correct-versus-swapped outcomes. Source-support census only has been inspected. Parent decision commit d2682c872f04bdf37fea7d1fb80185b90754a0fb.

## Question and relation to prior work

Does an externally documented plant-genus portfolio identify a bat's recorded foods better than another co-recorded bat's portfolio in a geographically held-out study site? The ecological object is transfer of food-taxonomic identity across regions. A plant genus is not an imputed functional trait, feeding stratum or demonstrated interchangeable resource.

B63A found incomplete species-level diet transfer. Merely aggregating species to genera must raise or preserve raw coverage; that arithmetic is not evidence for the present question. The primary comparison is correct versus swapped bat labels on the SAME two observed food sets at the SAME source/site, with the SAME two external lists. No tuning, fitted probability model, negative interaction labels, resource-loss simulation or trait imputation.

## Pinned data and source integrity

Reuse b63a artifact15984957610 SHA2562150444421fda1d58da629ad9571d15948624d0ed2810d7de9c635297c11aa55; b58f artifact15970516029 SHA256467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e; neobat artifact15970310725 SHA2569f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1; b59b artifact15978095178 SHA256dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90 for the fixed worldwide TDWG L3/L2 properties.

Reconstruct raw normalized bat/plant names, original IDCodes, strict binomial extraction, frozen accepted WCVP IDs, families, geography and whole-reference exclusions exactly as B63A. Plant genus is the first genus token in the accepted species name, with no extra genus-only raw records added. Reference component = exact normalized bibliography aliases. Exclude unsafe whole references and any test component alias overlapping external prediction references. Assert every admitted test reference is excluded from its focal L2 training set. Training uses all safe uniquely mapped sites (including Not precise); testing is Precision=Precise unless specified sensitivity.

## Fixed actual-observation support

This endpoint conditions on actual observed diets rather than B62 range-grid membership. Require exact mapped Phyllostomidae, Frugivory, uniquely assigned L3, safe reference, unambiguous accepted plant species, and the unchanged external training list gates after whole-L2 exclusion: >=3 distinct accepted plant IDs with native distribution information, >=80% original-name coverage, >=2 accepted external references. Do NOT require predicted local-native set to be nonempty or mapped multi-bat primary-cell support. Keep a B63A-support flag for a prespecified continuity sensitivity.

Source-only census before score: 389 original accepted rows,15 bats,52 sites,51 references,14 L3,6 L2,51 bat×L3 units. Same-site comparison support:90 bat-pair/site rows,26 sites,26 references,14 bats,10 L3,4 L2. These are conditional observed-source counts; duplicated records are not independent samples.

Each test food set O(b,r,s) is distinct accepted plant IDs for bat b at original reference component r and SiteCode s. Do not combine different sites in one L3 or paper to manufacture co-sampling. Require both bats to have at least one accepted observed food. Include pairs with identical external lists or identical observed sets; do not condition on a positive contrast. Neither recorded co-sampling nor diet-list overlap proves competition.

## Primary statistic: correct versus swapped genus coverage

Let L_a,L_b be the full external accepted species lists, formed outside the focal L2 and all references touching it. Let genus(L) be their accepted plant-genus sets.
r(O_b,L_a) = fraction of distinct observed accepted plant species in O_b whose genus occurs in genus(L_a).

For each unordered bat pair a,b in the same held source/site:
- correct = [r(O_a,L_a)+r(O_b,L_b)]/2
- swapped = [r(O_a,L_b)+r(O_b,L_a)]/2
- delta_genus = correct - swapped

The larger/broader list is used once in each direction; both models see the identical site and food observations. A bat-independent common genus pool gives delta=0 even if genus-level raw coverage is high. Positive delta describes source-conditioned transfer of taxonomic diet identity; it does not estimate preference after measuring all available plants.

Primary aggregate weights: equal held L2, then equal reference component within L2, then equal qualifying SiteCode within reference/L2, then equal eligible bat pair within site. Retain full group/source/site/pair tables and zero/negative contrasts. Compute leave-one-L2 and leave-one-reference summaries by recomputing these weights. Do not treat 90 overlapping pair appearances as iid replicates.

With only four broad held groups, this stage is descriptive out-of-region validation. No p-value, iid confidence interval, broad ecological-law declaration, causal mechanism, species-level evolutionary attribution, or recovery of any previously stopped hypothesis. The old B58R eight-group retention-effect gate remains stopped and is not replaced by this new endpoint.

## Prespecified diagnostics and sensitivities

1. On exactly the primary observed plant IDs, compute reciprocal delta at accepted species and plant-family levels, plus raw correct coverage. Family is a descriptive comparator, never a fallback if genus transfer fails.
2. Novel-species secondary: for each pair remove all observed plant IDs in L_a UNION L_b from BOTH observed sets. Require both remaining sets nonempty. Score the same genus contrast, separately report retained support and weighting. This tests transfer to species unseen in BOTH competing external lists, not a post hoc subset selected by success. It cannot support species-specific interaction transfer by itself.
3. Native-only observed food sensitivity: retain accepted observed IDs listed native in focal L3; require both observed sets nonempty. Keep external lists unchanged. Separately report resulting support.
4. Equal observed-genus sensitivity: weight each distinct observed plant genus equally within each bat's test set instead of letting genera with several recorded plant species receive more weight.
5. Require >=2 accepted observed species per bat as a source-completeness sensitivity; do not lower training gates.
6. Report same nominal bat-genus and different bat-genus pair strata with their own explicit support. Sparse same-genus support cannot establish species-level identity or absence of such identity.
7. Restrict to the original B63A primary portfolio support as a continuity sensitivity. Also report equal-reference rather than equal-L2 weighting, clearly as a different source-weighted estimand.

Secondary all qualified bat×L3 summary (51 units/6L2): partition observed accepted plant IDs into exact known species; species new to focal external list but genus known; genus new but family known; family unknown. Report raw species/genus/family coverage only as descriptive decomposition. Since coarsening mechanically raises coverage, never use this alone to support recurrent diet identity. Deduplicate accepted IDs within bat×L3; retain unresolved raw names/source coverage separately and never score them as mismatches.

## Outputs and decisions

Export raw admission/source audit, reconstructed external list membership and reference support, accepted reference-site-bat-plant evidence, all paired correct/swapped results and weights, source/group summaries, novel-species and other fixed sensitivities, all-area taxonomic decomposition, and machine-readable result with input/output hashes. Preserve link-back raw IDs, sites, references and accepted names. Verify B63A 47-unit species-level primary metrics on its exact support without rescoring or modifying B63A outputs.

The only biological conclusion admissible from a positive primary is that documented food-taxonomic affiliation transfers better under correct than swapped co-recorded bat labels on this support. Robust novel-species results could identify conserved food genera despite replacement of recorded plant species, conditional on observed diets. Without matched resource abundance/phenology, trait function and height, do not infer actual choice probabilities, functional substitution, redundancy, fruit height, vertical access, resource limitation, or extinction risk. Keep prior B62 and wing gates unchanged.
