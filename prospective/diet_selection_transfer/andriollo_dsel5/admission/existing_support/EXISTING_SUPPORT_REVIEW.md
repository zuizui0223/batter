# DSEL5 admission: already-local source support

2026-12-14 JST. **Support audit only: no retrieval, prediction, loss, new fit or model selection.**

## Decision

None of the already-local Ghana/Wray/fruit candidates supplies a strong, previously untouched, species-matched external transfer test. Wray permits a new retrospective species-label contrast, but every primary target has already been scored. Ghana has one bat species at one colony. The unscored fruit and pollen sources have important support or identification limits. Do not create additional Ghana thresholds or Wray folds merely to relabel these observations as validation.

The coordinator's newly admitted Andriollo/Plecotus source is a more direct next target: two bat species match Hartke exactly, in a different field campaign. See `HARTKE_ANDRIOLLO_DESIGN_REVIEW.md`; Swiss admission is owned by the source-audit agent and was not repeated here.

## 1. Eligibility table

| Local source | Available response and exact support | Prior exposure | Species-matched transfer eligibility |
|---|---|---|---|
| Wray/Wisconsin, DSEL2 | Nine insect-order compositions; 211 samples / 194 contexts; EPFU 73 contexts at 4 sites, MYLU 121 at 7 sites; 9 physical sites because COO/HOR occur for both species | Admission, all primary target outcomes, spatial and forward losses already inspected/scored | A new SAME/OTHER contrast is executable as retrospective analysis. It is not an independent validation or new field source. Shared same-site/time/resource comparison has only COO at four weeks. |
| Ghana, DSEL1B | One species, *Epomophorus gambianus*, one Golokuati colony; 21 measured months; 18 eligible months in each of two streams; 13 fruit-label categories | Earlier NDT5 and DSEL1B; both year directions and purged quarters already scored | No second bat species or independent donor colony. Roost and captured-bat streams are observation modes, not independent colonies/species. No species-matched transfer test. |
| Henriques mining restoration | 854 capture rows; 300 rows with anonymous seed Type 1–11; 16 areas and five campaigns | Source structure/support inspected previously; no prediction scoring in prior audit | *Carollia sp.* has 222 seed-type rows across 16 sites, but is only genus-resolved. Named species are sparse: *A. lituratus* 25 rows / 10 sites, with only one site having ≥5; *S. tildae* 16 rows / 10 sites, with none having ≥5. No adequately replicated named-species test under the already-used support benchmark. |
| Diniz/Aguiar bat–flower campaign, two companion deposits | Habitat and seasonal interaction marginals; raw bat captures have site/date/species but no pollen identity | Both archives previously inspected; no prediction scoring | Three habitat matrices can support only a small descriptive habitat-level exercise. They are not physical-site/date-resolved diet records. Pollen is floral visitation; source plant abbreviations and resolutions vary across matrices. No clean held-site/temporal replication is available from these files. |

For Henriques, absence of resource measurements was the old selection-analysis failure. The present diet-only decision is based separately on bat identification, sparse support and anonymous partner labels. The source is not being rejected solely because resources are absent.

## 2. Wray: exact existing target and donor opportunities

The authoritative bat identity is diet metadata `Species`, represented by `species` in the admission tables. `trap_site_species_label` is a site-level trap annotation and must never replace the diet species. Context keys are `species|site|year|week`; diet sample IDs and literal dates are retained in `wray_exact_context_keys.tsv`. A shared resource requires the same literal site, year, ordinal week and `BL_sample`.

| Bat code | Site | All primary contexts | Early 2015–16 | Late 2017–18 |
|---|---|---:|---:|---:|
| EPFU | BAL | 28 | 15 | 13 |
| EPFU | COO | 9 | 0 | 9 |
| EPFU | HOR | 14 | 7 | 7 |
| EPFU | SWA | 22 | 13 | 9 |
| MYLU | COO | 24 | 16 | 8 |
| MYLU | GOV | 18 | 12 | 6 |
| MYLU | HES | 22 | 18 | 4 |
| MYLU | HOR | 6 | 6 | 0 |
| MYLU | KER | 9 | 5 | 4 |
| MYLU | SIL | 27 | 15 | 12 |
| MYLU | YEL | 15 | 14 | 1 |

EPFU = *Eptesicus fuscus*; MYLU = *Myotis lucifugus*. Source: `dsel2_admission/site_support.tsv`, `context_composition.tsv` and the existing DSEL2 protocol/decision.

The only four paired cross-species resource keys are **COO / 2018 / weeks 27, 28, 29, 32**, with **BL_705, BL_723, BL_743, BL_794**, respectively. Each supplies one context per bat species. HOR's MYLU records are from 2015, whereas its EPFU records start in 2016. Previously excluded year/date conflicts and absent OTU columns remain excluded. Shared-site codes over the whole campaign do not establish coexistence in the same sampling event.

### Spatial support, if a retrospective contrast were separately justified

Keep the original ≥5-context/site eligibility. Hold the target **physical site out of both species' donor sets**, including COO/HOR where both species occur. The eleven species/site targets then have:

- EPFU targets: 3 conspecific donor sites; 6 heterospecific donors at COO/HOR and 7 at BAL/SWA.
- MYLU targets: 6 conspecific donor sites; 3 heterospecific donors at COO/HOR and 4 at the other five sites.

This would compare species-associated prediction across sites, not chronological forecasting. Counts, exact donor context IDs and exact target IDs are in `wray_potential_spatial_same_other_support.tsv`. No such model was fitted. Donor counts and calendar coverage differ; an apparent species advantage could also reflect donor environments or sampling composition.

### Fixed forward support, without inventing a new window

The existing temporal window is train 2015–2016, target 2017–2018. Original admission requires ≥3 early contexts per training site and ≥3 late contexts per scored site. There are 3 early EPFU donor sites (BAL/HOR/SWA) and 7 early MYLU donor sites. Original forward targets are 38 EPFU contexts at four sites and 34 MYLU contexts at five sites; MYLU/HOR has no late observations and MYLU/YEL has only one.

If the target physical site were additionally excluded from both donor sets, the original ≥3-training-sites rule would leave **EPFU/COO only** (9 targets; no own early history) and **MYLU COO/GOV/HES/KER/SIL** (34 targets). EPFU/BAL, HOR and SWA would each have only two conspecific training sites and fail that rule. The exact potential windows are recorded in `wray_potential_forward_same_other_support.tsv`; this is a support ledger, not a proposed or frozen new protocol.

If an own-history SELF comparator is also required, EPFU/COO has no early history. Thus no EPFU target simultaneously supplies SELF and three other conspecific early donor sites under these original support rules.

There is **no common year/week key across all eleven species/site groups**, so Hartke's exactly aligned donor-round design cannot simply be copied. All **194** primary Wray context IDs are already present in the previously scored spatial folds, including all forward targets. A newly selected split cannot make these target outcomes untouched.

## 3. Ghana and locally inspected fruit/flower records

Ghana primary support is eight eligible 2014 months and ten eligible 2015 months in each stream, but the eligible months differ between streams. Exact original train/test month lists are copied to `ghana_previously_scored_primary_year_support.tsv`; no new forecast was computed. The 2014→2015 direction was already reported. The opposite direction is year holdout, not forward forecasting. Its raw workbook is absent from this local workspace; this audit uses retained derived support and the exact executed source-reading script, which explicitly asserts one bat species. No statement is made about unused workbook fields beyond what the retained script and source audit establish.

Henriques source strings have surrounding spaces; this audit trims those strings without removing any rows or repairing labels. It reproduces 300 named seed-type rows: 299 agree with `Presence_of_Seeds=Yes`, one records a seed type despite `No`, and three `Yes` rows lack a type. Four contradictions remain unresolved. The `Code` field is not globally unique, so row counts are not verified counts of independent animals.

At the site×campaign level, no named species has five seed-type records in any cell. *Carollia sp.* supplies 17 such cells across its 52 observed site×campaign cells, but the genus label cannot be treated as a known species or split into invented species. Anonymous seed classes also cannot be joined to Ghana plant identities; the pooled named bat×plant matrix does not establish a row-level seed-type crosswalk. A genus-labelled seed-morphotype exercise is conceivable, but it would answer a different, exploratory question and is not recommended as the main species-matched DSEL5 test.

Diniz's habitat matrices contain nine bat rows each, with only five bat codes common to all three habitats and with very uneven interaction totals. Exact matrix totals are in `diniz_habitat_matrix_support.tsv`. These are published marginal interaction counts, not numbers of independently sampled bats. Seasonal and habitat matrices reuse the same campaign and must not be mixed as independent donor/test data; without their joint keys, overlap cannot be resolved. The raw occurrence spreadsheet's date/site keys do not recover a missing pollen field. No missing species row or partner abbreviation has been converted into a biological zero or inferred synonym.

## 4. Model definitions and category compatibility

Let `close(x)=x/sum(x)` and `Tε(p)=(1−ε)p+ε/K`, with primary ε=.02. All three completed stages used U (uniform), A (current resource proxy), D (arithmetic historical diet), M=(A+D)/2, and S=close(A·exp(g)), where g is the weighted historical mean of log-smoothed diet minus log-smoothed resource composition. Common labels do not make the outcomes or weighting schemes identical.

| Stage | Endpoint/category universe | Historical weighting and held support | Additional comparators |
|---|---|---|---|
| DSEL1B | 13 plant-label categories, after 17 monitored fruit labels collapse five Ficus labels; monthly food-item incidence composition | Equal eligible months; hold calendar year out, or a quarter plus adjacent-month purge; two streams separately | No Hellinger centroid H in this executed stage. |
| DSEL2 | Nine specified insect orders; primary DNA reads closed within sample, then equal samples per species/site/year/week; OTU-incidence sensitivity | Equal contexts within each training site, then equal sites; leave physical site out or fixed early/late years | H=smoothed Hellinger centroid; C=season-bin historical arithmetic diet with an explicit fallback. |
| DSEL3 | Full 335 `Class|Order|Family` keys; primary taxon detections averaged before closure; 34 `Class|Order` keys as sensitivity | Same-colony rolling earlier rounds, equal rounds; evaluation equally within colony then across three colonies | H; L last round; S0 correction with historical resources; P other-colony past-only centroid, mixing bat species. |

All nine Wray insect-order names occur in the Hartke taxonomic dictionary (`wray_hartke_fixed_order_dictionary_support.tsv`). Thus an explicitly predeclared nine-order projection is mathematically possible. It would **change Hartke's endpoint** from all 34 arthropod-order keys to a conditional nine-order subcomposition, and source-specific excluded-mass coverage would need to be retained. Dictionary overlap is not biological equivalence.

It does **not** provide species-matched external validation: Wray's two bat species do not match Hartke's two *Plecotus* species. Wray DNA-read fractions and Hartke taxon-detection counts have different measurement meanings; Wray's OTU-incidence sensitivity is closer but still uses a different assay, OTU delineation and sample-normalization rule. The trap sides also differ (blacklight insect counts versus Malaise molecular detections). A fitted diet/resource ratio may encode those study-specific measurement biases. Ghana plant categories cannot be mapped into this insect-order outcome at all.

Therefore a cross-source fixed-order study could only address generic assay/domain transfer, after a new specification and with both existing datasets' prior exposure disclosed. It is not the next test of matched-species transfer and should not replace the newly available matching-*Plecotus* source.

## 5. Outputs and reproducibility

`audit_existing_support.py` reads local files and writes metadata/count support ledgers only. `source_receipt.json` records hashes, exact counts, code SHA256 and the no-fit/no-retrieval scope. The initial audit pass exposed whitespace in Henriques labels; trimming whitespace reconciled the prior 300-row count. No scientific cutoff, source exclusion or species label was changed. Original source and completed analysis files were not modified.

The Ghana original protocol is referenced by the existing README but not locally present in this partial repository staging directory. Model definitions above were verified directly in the retained executed `analyze_ghana.py` and recorded decision; no protocol was reconstructed or claimed re-read from missing bytes.
