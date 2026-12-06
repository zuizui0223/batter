# EXT2 — original Trinidad source margins recovered; no FD admission

2026-12-06 JST. Source Clarke, Rostant & Racey (2005), Journal of Applied Ecology 42:409–420, DOI 10.1111/j.1365-2664.2005.01024.x. Publisher-indexed HTML Table 3 (https://besjournals.onlinelibrary.wiley.com/doi/10.1111/j.1365-2664.2005.01024.x), Tables 1–2 and Table 4. No PDF bytes/image inspection, no independent original raw data. All-method species counts and method totals transcribed at 4dc12855155aa51a1cf85f695906e1989a13814b and e1666a79954c566c9cd5aa40605d086a2f819d7e. Exact site capture totals 160,267,325,376,479,123,307, grand 2037, 38 taxa. 1831 ground,130 subcanopy,76 harp; 7 sites in a single forest landscape. Richness differs from positive capture count by one each at PB33/PB31 because Vampyrum spectrum is marked obs (escaped nets); not converted into captures. Initial assertion on richness corrected with explicit flag, no original capture value changed. Ground nets 2.6×6m, upper 3×12m; nominal area-hour ratio used (not calibrated detection). Closure 89.8–92.7%; not local vertical foliage profile or exact upper height.

Protocol 6295ae836930fa0e2d49f80b78741ed22185428e; executable 5cef0e26f5aafb816a8eccc216f5cae85eadc87d; result 5e904ef24a3d683392bdb512418fb64bcfb8bbb9. Actual JS calculation; one const reassignment error corrected before successful execution, no rule changes. All 40 completed full integer tables reproduce every original species and method margin exactly; 7,560 greedy roster permutations, 13,993 fixed-margin reference draws, no margin or FD-range errors. Standalone Node wrapper saved, not independently run under Node.

## Source admission
Primary pooled >=5 exact JDF29 trait-label taxa per site: 4,4,6,7,6,4,5. Guaranteed >=5 net captures even if all site's harp captures came from any one taxon: 2,3,4,1,4,2,4. Pooled >=10 candidate taxa: 2,3,4,3,4,2,4. Four sites potentially meet >=5 taxa on pooled counts; no site guaranteed >=5 net taxa, and no site can meet >=5 taxa with >=10 net captures even if none of the taxa were harp captures. No measured vertical trait endpoint, no structural model, no new independent forest validation. Historical exact name matching does not establish current taxonomic equivalence. The whole campaign is not 7 independent landscapes.

## Exact feasible counterexamples, not reconstructions or calibrated intervals
Carollia perspicillata and Glossophaga soricina both have >=5 all-method records at 6 sites. In each, two valid full tables place the taxa in opposite upper-rate ranks while preserving source margins and their own net totals. This does NOT say that observed ranks reversed.
For the four possible FD sites, choose the hypothetical completion with all harp counts assigned outside the matched trait roster and all upper net counts inside it, fixing each matched taxon's total net count and pooled matched upper count. Compare finite feasible allocations produced by the frozen greedy permutations and proportional allocation. D is the difference of skeletal and PF between-layer FD fractions, each minus its hypothetical same-margin randomized reference mean. Rate correction and raw count transforms are separate. Effort-corrected witnessed values in pp:
|Site|Taxa|D low witness|D high witness|
|---|---:|---:|---:|
|PB33|6|-79.680|+54.224|
|PB31|7|-63.415|+71.578|
|PB21|6|-69.706|+52.475|
|PB10|5|-46.738|+36.871|
All four also permit opposite signs under raw count transform. Excluding historical A. jamaicensis/S. lilium/P. parnellii names leaves three possible sites, all with opposite signs. These are NOT sharp min/max bounds, uncertainty estimates or likely capture allocations. No ecological permutation p-value. The examples prove missing joint cell information, not the occurrence of these functional communities. Different issue from VNV4: VNV4 showed nonidentification of unsampled heights given recorded layer table; EXT2 shows missing species-by-method cells even at sampled strata.

## Delaval and source recovery stop
Delaval et al. 2005 DOI 10.3406/revec.2005.1253, original methods in Persée indexed article https://www.persee.fr/doc/revec_0249-7395_2005_num_60_2_1253?pageId=T5_164 . Four ground habitat types sampled in Nouragues 2000–2002; elevated nets 8–10m and 15–20m placed at clearing edge, not crossed among all ground habitats. Table I image cells not obtained; direct open failed. Even obtaining its values would not make all pooled ground vs canopy comparable for forest structural inference; require same edge habitat and matching effort. Already archived Nouragues acoustic landscape, no new independent forest. No more retries on same inaccessible table. Recent 2026 drone-assisted acoustic source DOI 10.1038/s41598-026-73564-x, public dataset DOI 10.48441/41201.3385.2, concerns 104m and groups, not species-level 0–35m forest profile; not admitted. Reused Yoh, Hasan, Cistrone, Silva, Carvalho sources kept out. No new full vertically crossed trait dataset recovered.
## Decision / next
Keep VNV2b and EXT1 sparse external-table prediction, VNV5's partial skeletal FD gain, and matched roster VNV6a as the existing evidence. Do not re-tune FD models or add Clarke margins as if layer counts. No changes to main or operational maps. Close repeated acquisition of these marginal tables. Exact joint species/site/method count table and per-net geometry needed. Author-contact is a potential route, no message sent; draft below. If such data cannot be obtained, proceed with the narrower manuscript and explicitly qualify scope. Seven sites in this historical survey would still not independently satisfy the broad structure-transfer gate, and the strict trait-support census already stops.

## Unsent data-request draft (English)
Subject: Request for stratified bat capture data from the Victoria–Mayaro Forest Reserve study

Dear Dr. Clarke,

I am conducting a comparative macroecological study of vertical functional organization in bats. I read your 2005 study, “Life after logging: post-logging recovery of a neotropical bat community” (Journal of Applied Ecology). Its site-level sampling design and canopy measurements are particularly relevant.

Would it be possible to obtain the original species-by-site counts separately for ground mist nets, subcanopy mist nets and harp traps, preferably excluding recaptures? If available, information on the actual heights of subcanopy nets, site or station-specific sampling effort, and any measured vegetation structure at the sampling stations would be extremely helpful. An anonymized or aggregated species × site × sampling method table would also be useful; individual identities and precise sensitive coordinates are not necessary.

I would cite your original study and any data repository or data-use conditions you specify. I would be happy to discuss the intended analysis and appropriate collaboration if relevant.

Thank you for considering my request.

Best regards,
Ruiqi Zhang

Note: recipient and current contact details not verified; draft only. The article's historic correspondence is not assumed current. No outreach or permissions request has been sent.
