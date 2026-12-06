# MD4K — source-bridged donor augmentation, same held CT species pairs
2026-12-06 JST. Parent 092afd1835c008b359255c8ba79a51454a01c850. Protocol d6e92dee5e1d7cd69004e6fbe28f409c30fea787, implementation 1cb317bbd38bdf57a035752ba99e85dba941aa17, workflow 14b3d4edb2817a703b5c0d48dcd348cc762fd790. Run 47604390307/job145939586268 SUCCESS. Artifact 15969260071, 356791 bytes, ZIP SHA256 d835dc5a244b42ce6ec77a3a4f632d74ee921d1d4134c06eb408e7610a2ac7bf, result.json SHA256 34b43232a2e09015bf7c67955f95ddb0261746445651430438e0fb775149d887. Locally verified ZIP checksum and CRC, all 340 nonempty aggregate comparisons reread (maximum MAE difference 6.66e-16), all 6135 row losses maximum error 1.33e-15. Same previous ecological archive, not independent validation.

## Integrated roster and fixed held pairs
88 unflagged Castillo taxa plus 98 admitted CT, 17 exact overlaps; 169 unique species with dimensionless log D3/D5. CT priority for overlap (98 CT +71 Castillo), no inferred traits, no mixing forearm and CT-radius length, no alias guesses. Derived CSV SHA256 c6173cf3c81147eb442af90a9ff92d24e3b8a3d9cebc4cd1c8c952ec88880d9a. Replayed raw handwing array and metadata; pinned field, tree and source tables. Field eligible pool increased from 18 species/36 rows/9 forests to 43/107/13. Same MD4J test cohort, strict target genus plus forest excluded from every donor. Primary common support 5 forests/8 novel taxa/21 dependent pairs. Within those folds CT donor species 10–14, union donor species 31–39. Paracou is newly eligible (23 donors/11 forests) but excluded from same-pair comparison; report union-only extra support separately. Independent physical body mass is present for both taxa in only 1/21 primary novel pairs; no common-size comparison possible. C=CT-only training; U=union training; K=phylogeny only; R=K+log D3/D5; C_B/C_T are historical CT radius baseline and ratio+radius, not same-feature union models.

## Held-genus primary results (forest-equal MAE)
| Evaluation subset | Forests / pairs | C_K | C_R | U_K | U_R | U_R vs U_K gain % | U_R vs C_R gain % |
|---|---:|---:|---:|---:|---:|---:|---:|
| All common |8/38|2.169811|1.713746|2.141542|1.581641|+26.145|+7.709|
| Previously measured both |6/17|2.614728|1.932076|2.490312|1.551071|+37.716|+19.720|
| Novel-any primary |5/21|1.422876|1.423582|1.316796|1.461104|-10.959|-2.636|
| Mixed |3/9|1.336512|1.354817|1.156649|1.417191|-22.526|-4.604|
| Both novel |2/12|1.552421|1.526729|1.557017|1.526973|+1.930|-0.016|
Primary rescue gate FALSE. Union K vs CT K improves 7.455%, but wins only 2/5; the delete-one-forest mean gain range [.038114,.148308] positive. Union ratio increment negative in 3/5 novel forests, delete-one-forest range [-.214915,-.068163], and U_R vs C_R mean gain -.037522, 2/5 wins, deletion interval crosses zero. Difference in ratio increments -.143601 MAE units. Union all-pair ratio gain 7/8 wins (leave-one [.242988,.651035]), U_R vs C_R 6/8 wins (leave-one [.094959,.154885]). All-pair and prior-roster gains do not validate novel transfer. Rank novel U_K=.55, U_R=.586667; secondary rank improvement does not rescue magnitude MAE. U_R ratio slope positive all 9 held-genus fits (7.9285–14.506), all primary held novel target ratios inside training marginal range; range support alone not sufficient. Adding Paracou yields 6 forests/9 novel taxa/36 pairs, U_K 1.402678, U_R 1.506695 (-7.416%), 3/6 wins. Other strict splits U_R vs U_K ordinary forest -9.842%, forest+species -13.950%.

## Sensitivities
| Design, same held novel pairs | Forests / novel taxa / pairs | U_R vs U_K gain % | U_R vs C_R gain % |
|---|---:|---:|---:|
| Primary |5/8/21|-10.959|-2.636|
| CT adults only |3/4/5|+3.105|-2.358|
| Records>=10 |4/7/14|-10.107|-0.476|
| Non-pteropodid |0/0/0|NA|NA|
| Castillo priority, train overlap only |5/8/21|-10.451|-2.166|
| Training-only median offset |5/8/21|-10.713|-2.408|
| Union ratio fixed CT scaling |5/8/21|-10.834|-2.520|
Original-only donor route on common held pairs: O_K 1.303978, O_R 1.459763 (-11.947%); overlapping donors still CT priority, no novel donor taxa. Offset route stops in Paracou (<3 shared training taxa). Nonpteropodid union-only extends to 4 forests/3 novel taxa/24 pairs, U_R vs U_K -14.892%. Adult-only CT sample too small, and Castillo-only voucher age not harmonized. No rescue through fixed source or scaling variants. Exact prediction replay 1197 archived CT K/B/T rows maximum discrepancy 7.11e-15, 942 model fits, augmented LS coefficient maximum error 2.35e-14; covariance reconstruction max 4.44e-16. No failed runs or post-result threshold changes.

Decision: DONOR_AUGMENTATION_COMPLETE; NOVEL_TRANSFER_FAIL. Expanding the measured trait roster and donor pool did not rescue novel-species captured-layer transfer. Size-feature differences make C_B/C_T only historical descriptive benchmarks; U_R is 2.387% better than C_T but 2.740% worse than C_B. Donor expansion changes composition and conditioning, not only sample size, so this is not a causal sample-size manipulation. The shape contribution remains supported on prior-roster pairs, not as a universal new-species rule. Do not continue tuning these same folds or expand a seven-band atlas using unvalidated weights. Next main target independent height-resolved, species-by-stratum records with CT-novel trait support; if unavailable, pivot to a separate macroecological test of observed community/functional composition conditional on horizontal range and measured vegetation, with circularity controls. No calibration of actual altitude, abundance, detection probability, K or occupancy. MD3D/4A and main unchanged.
