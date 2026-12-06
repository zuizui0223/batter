# RA1/RA2 — independently recovered paired forest structure; vertical resource-access model remains unestimated

6 December 2026 JST. Continuation of the biological-question reset at c69a1c82e65d1f6dec78cfbcb194c50cc6090e8f. The aim is an empirical multi-campaign comparison of food abundance and physical accessibility, not more proxy-based vertical maps. Prior analyses are not repeated. No change to main or the existing SDM; no new ecological fit or p-value.

## Reopened previously available source decisions

| Source | Actual support | Boundary |
|---|---|---|
| Italy, Cistrone et al. 10.1016/j.foreco.2026.124382 | Original 20 plots × two layers, 80 recorder-nights, 1,301 passes, 1,123 insects; archived `italy_structure_prey.csv` and `italy_passes.csv` at c46e2649c14f21c2d0d6cb54d215e82b8f0ccf11. | Already analyzed, no independent forest replication; trap openness not microphone free-flight volume, no exact uptime or synchronized hourly prey. Earlier common local-structure increment failed. Do not retune. |
| Amazon Yoh et al. 10.5061/dryad.0vt4b8h2d | Source documentation 164 points and four transects; previous verified FD edge analysis 99 paired point-seasons (45 primary,51 secondary,3 boundary). | No measured paired prey or local stratum-level clutter table in reviewed schema; prior context FD increment fails. |
| French Guiana Gomes et al. 10.5281/zenodo.4265167 | Earlier archive 156 candidate paired detector-hour events, two towers, nine nights. | Not measured prey/access join; previous effort-semantic issues. |
| Belarus Erasmy 10.5061/dryad.cjsxksn6m | Prior B50 recovered original source 388 sessions,8 plots,49 matched plot-nights/294 sessions; author guild indices. | Structure/gap context without measured prey; common and differential context held gains fail. |
| Hendel 10.5061/dryad.xksn02vr1 | Original 64 plot-level guild activity and moth/ground beetle surveys with structure variables. Earlier archived uploaded-source analysis found limited positive moth activity prediction. | Single-height/plot-level response, no height-conditioned prey/use matrix. Earlier source access and upload work not repeated. |
| Ducke 10.5061/dryad.9rb48c5 | Earlier exact source plot-date join 46 plots/103 plot-nights/810 captures. | Measured fruit counts but clutter unavailable in original workbook; captured guild composition, not height. |
| Salto Morato, Porto Supi 10.1002/oik.11609 | Prior three-layer fecal interaction matrices; pooled 324 occurrences exactly reconciled. | Same campaign as earlier Carvalho capture records; fecal plant occurrence not feeding height, no vegetation access/food supply denominator. |
| Krauel 10.1139/cjz-2017-0284 | Prior 10 complete nights/1,073 passes and ground pheromone trap counts; height and buzz prediction gains negative. | Ground resource proxy, not height-specific measured prey. |
| Adams et al. 2009, 10.1016/j.foreco.2009.08.002 | Published simultaneous three-height bat and insect surveys; forest vs track, old/young regrowth, 456 detector-hours. | Original per-site joint matrix not recovered; prior published resource × openness interaction already known. |
| Froidevaux et al. 2021, 10.1038/s41598-021-89660-z | 42 stands,21 matched stand pairs. Original vegetation workbook recovered here. | Both detector heights pooled in published response, different detector types and triggers; one stand-level moth trap within one week, no layer-resolved prey. No complete joint outcome table recovered. |
| Darras et al. 2023, 10.5061/dryad.vq83bk3zm | Public metadata lists Batscope, invertebrates, plots, climate, transmission tables. | Different agricultural habitats, no verified layer response; public API attempt404, not raw data. |

Prior source receipts: [paired structure audit](https://github.com/zuizui0223/batter/blob/d2c5cd72950225e32e5fd27b936d37399b3d9524/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/height_sdm/V2_PAIRED_STRUCTURE_SOURCE_AUDIT.md); [Italy resource validation](https://github.com/zuizui0223/batter/blob/c46e2649c14f21c2d0d6cb54d215e82b8f0ccf11/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/acoustic_resource_validation/README.md); [B50](https://github.com/zuizui0223/batter/blob/5c894f538de916cbe6c6b17bc1179a2916c745bc/prospective/macro_layered_sdm/STAGE_B50_GUILD_CONTEXT_DECISION.md); [Yoh original edge result](https://github.com/zuizui0223/batter/blob/870555f890a5e3f7fae930c539c71035d5eeb530/prospective/gedi_trait_macro_sdm/YOH_FD_EDGE_TRANSFER_RECEIPT_V1.json); [resource source registry](https://github.com/zuizui0223/batter/blob/d28ee6197d216ae729abdc112792a88f6430b286/prospective/resource_behavior_sdm/source_join_registry_v2.json). These are source admissions/readback, not a new meta-analysis.

## France source recovery and exact structural census

Original publisher S1 XLSX, 22135 bytes, SHA256 21b2934de8946658fa8e89949550541ab9176a966447ea8feb73fafdd0e4c280, ZIP CRC checked and opened in both runs. Local sheet literal SiteID, canopy openness, stratiscope cover four height bands, live basal area and dead trees. 42 unique stands, exactly21 pairs with matching suffix mix/res. Original source paper defines mixed/deciduous versus conifer-dominated; this is paired observational design, not experimental manipulation. Descriptive raw means of within-pair mix−res differences in percentage points:

| Variable | Height / definition | Mean difference (pp) | Positive / negative / tied pairs |
|---|---|---:|---|
| canOpenness | hemispherical canopy openness | -2.1818 | 6/15/0 |
| groundCover | 0–1 m | -6.3492 | 8/9/4 |
| shrubCover | 1–8 m | 37.0370 | 19/0/2 |
| treeCover1 | 8–20 m | 2.1164 | 9/5/7 |
| treeCover2 | >20 m | -4.2328 | 4/7/10 |

The 1–8 m contrast is measured structure, not bat response or access itself. Cover bands are not complementary proportions of one height distribution; no normalized foliage-profile reconstruction. No inference about prey effects from structure differences. No statistical significance claim.

S2 publisher returned HTTP200,3038 bytes without XLSX ZIP signature; Europe PMC fallback timed out. PMC instance file path returned HTML (HTTP200,1817 bytes) not the workbook. Bounded recovery stop, not proof original data unavailable. No response or prey values substituted; no fabricated zeros; no further attempts on the same paths. The paper records ground Batlogger and subcanopy AudioMoth simultaneously, but pools the one-minute records across detector types. Its published moth counts are one stand-level survey rather than a layer-specific supply field. Even acquiring the pooled response would only enable a site-level resource/access analysis.

Runs: [intake](https://github.com/zuizui0223/batter/actions/runs/47626324314) and [recovery](https://github.com/zuizui0223/batter/actions/runs/47626489742), both completed successfully. Artifacts 15977463360 and 15977663039 retain public original S1 and receipts. Source hash independently re-read, archive digests are registry values (no separate download of ZIP in this turn). Original S1 raw workbook not committed; attribution original Froidevaux et al. (2021), publisher CC BY4.0 article. Complete numeric receipt [RA1_RA2_RECEIPT.json](RA1_RA2_RECEIPT.json).

## Biological decision and next test boundary

The published access-vs-abundance hypothesis has direct precedent: Rainho et al. 2010 DOI10.1111/j.1365-2664.2010.01820.x experimentally held prey present while varying ground clutter, and Froidevaux et al. 2021 tested moth×shrub cover (negative interaction for B. barbastellus). These are prior literature results, not ours, not independently replicated here. A general resource-access model at vertical resolution would require independent campaigns with actual joint strata, prey supply, local access and detector effort. The checked archived inputs provide no new eligible multi-campaign joint panel. The Italy study remains a limited matching source, not a new independent test. **The unresolved connection is empirical, not lack of a more complex model.** Do not refit proxy models or claim a causal finding from this audit. For genuinely new data, prioritize original unpooled France Vigie-Chiro detector-level histories plus original moth/stand data (only site-level prey unless height-resolved prey obtained), or a fully crossed multi-height prey campaign. If only site-level data recovered, label it a distinct resource–access activity endpoint, not a vertical SDM validation. No email or request sent.

The earlier biological mechanism and conditional SDM scope remain unchanged. Figure production remains paused.