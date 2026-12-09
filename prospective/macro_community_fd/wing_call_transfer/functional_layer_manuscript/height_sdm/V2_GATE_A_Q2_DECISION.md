# V2 gate A / Q2 execution decision (2026-12-02 JST)

Decision: **Q2 NOT ADMITTED as a general vertical model; H1 raw-pair/support gate remains open.** No v2 integrated cube generated or claimed.

Frozen design: 66d2c5491f867ebbd4442246dacf549fb4db9274, V2_SUPPORT_Q2_DESIGN.md. Executed replay code 2e6e301bbb0cac94f049b3641b54be4eeaf4bd87, full panel predictions c6e91a548726fa27bed78a639cb8bc6b74157dbc. The tree archive was read from pinned blob da1ca7f64e0633a12265c6dfad69e2f06e15d932; ZIP member CRC verified, names 123, ages 20 x 123 x 123; exact nine names, mean normalized BM, diagonal rounding <=2.3e-16. Fixed covariance and execution code archived in v2_q2_replay.cjs. 102 BFGS fits executed; largest gradient 9.999e-9; centered finite-difference error 2.638e-11; direct objective replay error 3.331e-16; inverse covariance error <=4.441e-16. No independent raw field-data re-extraction.

| cohort | holdout | evaluated roster/panels | Q0 | Q1 | Q2 |
|---|---|---|---:|---:|---:|
| 4 EU forests | forest |9/24|.895880|.995816|1.219659|
| 4 EU forests | forest + species |9/24|.895880|.939033|1.188634|
| 4 EU forests | forest |4 R50 overlap/11|.895880|.910812|.954475|
| 4 EU forests | forest + species |4 R50 overlap/11|.895880|.924293|.897165|
| 3 in-domain forests | forest |8/20|.828302|.881919|.886503|
| 3 in-domain forests | forest + species |8/20|.828302|.814178|.843263|
| 3 in-domain forests | forest |3 R50 overlap/8|.828302|.681460|.676729|
| 3 in-domain forests | forest + species |3 R50 overlap/8|.828302|.737090|.646659|

Forest-equal cross entropy, species equal within forest. All nine primary failure; Bavaria retained (Q1 1.697797, Q2 2.610694 in known-species forest holdout). Three in-domain R50-shared taxa all Myotis; secondary restricted cold-start loss reduction vs Q1 = 12.27%, not evidence for independent regions, trait effects or general transfer. This is a geographic support sensitivity and uses archived records for which earlier model scores were already known. Does not establish that R50 explains heights or that phylogenetic effects differ by latitude. Cold-start whole-roster Q2 fails, including in-domain. No post hoc rescue by dropping Bavaria or selecting Myotis-only primary. No Q3 fitting in this pass.

H1: verified metadata for all five archived inputs in eu/inputs.json at source 954712daf66579741ffc27b59f5c1e3da216a761: artifact IDs 15007174727, 15043808816, 15067409945, 15070306227, 15069484471; all nonexpired, reported SHA256 digests match manifest. Actual ZIP bytes, four-species filtered pair counts, block/provider support and fine-cell prediction domain have NOT been reconstructed in this pass. Exact roster crosswalk 4/9 is not a valid joint model support certificate. Next execute exact original paired-label reconstruction on the archive, freeze common four-taxon support and fold admissibility, and compare H1 baseline vs R50 at source grain. Retain full 14-species H1 as distinct reference; no model transfer to unmapped 5 taxa without validation. H1 conditional scores cannot determine absolute H(x) by themselves; scale bridge and horizontal availability calibration required before cube. Q0 is current default benchmark for unvalidated forest-height transfer, not a claim of actual equal flight-height use.

No main merge.