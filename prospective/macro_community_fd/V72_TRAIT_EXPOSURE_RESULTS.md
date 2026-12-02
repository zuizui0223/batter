# V72 — reported foraging strategy and bounded fine-structure exposure (2026-12-02 JST)

Frozen design 06655020dd2a617aea66835975f822484fffe239; executed code/workflow f3160956e5f07e3068e3645a94725cb7638b596c. New trait diagnostic on the previously positive V71 endpoint, not independent ecological replication or actual flight-height data. [Actions run 46866142883](https://github.com/zuizui0223/batter/actions/runs/46866142883), job 143407918433 successful, internal COMPLETE. Artifact 15595657559, 333539 bytes, exact downloaded ZIP SHA256 f514cbdceb0af10e028268afc68339bf0e2d19376ab84f0d9844a0d9d294d29c, CRC pass. V71 archive 15596155258 and member hashes checked, 940 unique original rows. COMBINE reported and source files (DOI 10.6084/m9.figshare.13028255.v4; Soria et al. 2021, Ecology e03344) and PHYLACINE metadata verified against frozen hashes; 6263 matching unique COMBINE composite keys; no imputed traits or fuzzy matches. Original measured wing archive also verified. Direct local Figshare DNS lookup failed; pinned public-source Actions retrieval succeeded. No model, support or penalty changes.

## Fixed support
V71 original 159 species-region rows (157 species). Exact unique COMBINE matches 148 species; 9 ambiguous labels excluded; strict reported/source-valid mass, coarse diet and nominal stratum 143 species (145 rows), 72 genera, four regions. Excluding split-from source annotations 137 species/139 rows. Reported primary: Africa 30 rows/17 genera, 25 A/5 other; East Asia 39/17, 34/5; North America 41/31, 23/18; South America 35/24, 12/23. Both stratum classes meet broad support gate; only six genera have variation in coarse diet components, and no-transfer sensitivity fails the >=5 variable-genus diet gate (no diet models fit for that sensitivity). Actual combined wing/call roster matched only 11 original rows; independent wing archive joins 32 reported rows/22 genera (12 East Asia,10 North America,7 Africa,3 South America), below frozen >=60-row/three-region support; no wing or acoustic fit. A=nominal aerial; non-A pools arboreal, ground and scansorial categories, not actual flight altitude or fine foraging guild.

V71 original arithmetic weighted mean eta excess +1.058210 percentage points, reported-trait subset +1.040622, no-transfer +1.022914. All four regional signs positive in all three rosters. This admission audit preserves the V71 descriptive finding, not a new independent biological test.

## Held-out results
Y=100*eta_delta, B=global range extent, displacement reference eta_G, mean-derived D_O/D_G, region and family categories, log body mass. BS=B+nominal stratum; BD=B+plant/vertebrate diet fractions; BSD=B+both. N=training mean. Same normalized ridge .1, train-only transformations, equal region/family/genus/species weights. Coarse family adjustment is not a full phylogenetic correction. The reference eta_G is mathematically part of the response eta_O-eta_G; strong B versus N gains must not be interpreted as independent biological explanation.

Primary cell/primary reported, all 145 rows scored:
| model | held genus MSE | held region MSE |
|---|---:|---:|
| N |1.239353947|1.848021536|
| B |.402091088|2.013253147|
| BS |.408709392|2.025198738|
| BD |.400373082|2.014586352|
| BSD |.415261486|2.038738332|

| increment | held genus MSE reduction % | held region MSE reduction % | positive regions genus/region |
|---|---:|---:|---|
| BS-B | -1.6460 | -.5933 |2/4,2/4|
| BD-B | +.4273 | -.0662 |3/4,1/4|
| BSD-B | -3.2755 | -1.2659 |3/4,2/4|
| BSD-BD | -3.7186 | -1.1989 |1/4,2/4|

BSD-B absolute gain conditional whole-genus 95% reference [-.02386,.01141] and [-.03848,.00902] for held-genus/region; both contain zero. BSD-BD [-.02318,.00655]/[-.03174,.00223]. No primary trait generality screen passes. Across all six original weighting/reference designs, reported BS-B and BSD-B negative in both held-out types; no-transfer BS-B also negative in all 12 comparisons. BD-B small mixed signs; block10 outside regional +2.0189% relative to weak B but BD remains 132.57% worse than N. All six complete reported models fit; no-transfer stratum-only models fit separately, no diet rescue. Same-species rows/regions overlap across sensitivities. Direct mixed-family contrasts: only two strata with >=2 genera in each nominal class (East Asian Vespertilionidae +.557944 pp A minus other, 9 vs 2 genera; North American Phyllostomidae +.458363 pp, 2 vs 16 genera). No-transfer only the latter remains admitted. Limited, uneven, unadjusted descriptive comparisons cannot establish a general ecological mechanism.

## Numerical verification and custody
Independent local audit matched all 859 joined rows to exact original V71 records, numeric discrepancy 0. Explicit nested-group weights and augmented weighted least squares SVD independently reproduced all 108 folds, 324 non-neutral fits, 3364 held prediction rows, 96 global MSEs, 384 regional MSEs and 144 contrasts. Max prediction error 3.46e-14, MSE error 8.89e-16, contrast error 1.26e-13. The local audit uses exported joined data, not independent reacquisition of raw trait tables or bootstrap-draw replay; workflow checks raw source hashes. Artifact member hashes: held_scores.csv cdf578ac25bbe89212ffebbea4baa69554eeba19f6b737ba73ab4e6a59d621fd; joined_exposure_traits.csv 276d5a29290cad3e6ea232227c79fe3871c764b8655e59086460c589cc3524f2; result.json a5f94fc553ffa63e76dc0cf1e7b0f7c5cbd13fddb13b0558a35b7e465bc1419b. Verified local package batter_v72_trait_exposure_verified.zip, 526607 bytes, SHA256 d53eccae6d33b2189d328fa7508bedd6202871061e70cc04a7eecc0bdfc60152; includes original V71/V72 ZIPs, local audit.py 875c1b15bcb2a66e25717ec84e0257781ea7d5ac10accf85452d1b13a5765ee1, audit.json a81ca4c124b3628e4ce0796127bf0253694019962a2c71b85ca1fd1df9ec5c49 and README. Full package delivered in chat, not committed as ZIP.

Decision: V71 remains supported as a mapped-exposure result; coarse foraging category/diet does not robustly explain its among-species variation. Do not promote the two mixed-family comparisons or the mechanically coupled baseline as biological findings. Actual vertical use remains unmeasured; narrow wing and acoustic support must not be stretched. Parallel niche-complementarity branch already froze layer-use vs geographic/climatic overlap comparison, not completed by this V72 run. Do not retune V72 or treat separate V13/V14 endpoints as replicates. No main merge/submission.
