# Paired diet and resource intake, 2026-12-14 JST

## Wray Wisconsin: admitted for within-species held-site prediction

Public processed diet and blacklight-trap tables were retrieved from Figshare17267150 and24954366, with provider MD5 verification. The two publications use the same Wisconsin study series. Exact site/year/week keys connect240 diet samples to221 species/site/year/week contexts after excluding year/date conflicts. Diet identities come from the diet metadata, never from the trap site's static bat_sp label. The frozen DSEL2 protocol excludes control-labelled traps from the primary analysis; all-literal-match sensitivity is prespecified. No claim of three shared species-comparison sites is made.

## Hartke Eifel: DSEL3 temporal prediction completed

Article https://doi.org/10.1002/ece3.73509; data https://doi.org/10.5281/zenodo.17831245. The public4.4GB ZIP was read with standard HTTP Range responses;288695bytes retrieved, eight selected members individually CRC-verified. Whole-ZIP MD5 was not verified. Processed matrices contain603 samples and3623 taxa, all binary detections. Paired support is three colonies(BE/FL/NP), six rounds(2-7),181 guano samples(165 single-pellet,16 pooled), and370 trap samples(185 night samples).

WI has52 guano samples but no corresponding traps: exclude it rather than infer zero availability. BE round7 lacks the04-06 night interval; the other17 colony/rounds contain all six night intervals. Source metadata lists2024 in one paragraph but2022 in the explicit round dates and article. No date correction was imposed. Both species do not co-occur at common sampled colonies; austriacus has two paired colonies and auritus one. This supports within-colony temporal evaluation, not species-general site replication.

DSEL3 was frozen before scoring at commit `6485af0fb5e4190126170d02c3a152dee4b4dade` and is now complete. Primary support is 17 colony/rounds, 155 EP samples and 180 complete-night trap bottles; 8 future contexts across 3 colonies were evaluated with 335 fixed family categories. Diet history H lowers H2 by 58.1908% versus current trap composition A and by 13.5498% versus other-colony past diet P. The latter does not separate species from colony or geography because P includes the other bat species. Current-resource correction S fails the frozen incremental-value gate and loses to historical-resource correction S0 in all 9 family-level settings. All 10 declared settings and independent source/implementation checks are complete; no fitting remains running. See [the DSEL3 decision](hartke_dsel3/DECISION.md) and [state](hartke_dsel3/STATE.md).

The deposited taxon counts 3623/2534 differ from the paper's 3483/2382; removing WI leaves 3613/2523 and does not reconcile them. The deposited matrix was retained as frozen. SP pool size is 5 in metadata versus 5–10 in the article, so pools are counted as samples, not individuals. Original acquisition provenance and the failed access routes below remain unchanged.

## Acquired fruit and flower sources: no paired table admitted

Henriques2026, Zenodo18201800:854 capture rows,16 sites,five rounds; fruit availability and seed-type/name crosswalk absent. Most seed records belong to Carollia sp.; the multiple-species common-site support gate fails. Diniz2023, Zenodo7814619 and7567633: published archives contain marginal site/month resource tables and aggregated seasonal or habitat interaction matrices, not joint site/date diet and availability. Do not multiply marginal tables into invented observations. All five downloaded files from the three open records passed provider MD5 checks. These files are not fitted or counted as validation.

## Access stops

Earlier Novella-Fernandez and Vesterinen Dryad processed-file downloads returned401. Wray2021 publisher supplement and Jinan Mendeley cygrwppdj7 direct file downloads returned403. Those routes stopped. Wray2022/2024 Figshare deposits above are independently public records expressly cited by their respective publications. A failed download is not evidence of absent biological data.
