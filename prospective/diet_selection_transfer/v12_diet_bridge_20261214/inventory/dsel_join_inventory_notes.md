# DSEL source-key inventory and pre-score DSEL4 support review

Audit date: 2026-12-14. Scope: actual source-key and admission-support audit. No new prediction, fit, loss, hypothesis test, or model ranking was calculated.

## 1. Decision supported by the inventory

The five canonical species in the completed DSEL source series have **zero exact species-key overlap** with the 24 taxa in BatVerticalDB v12's frozen 91-row numerical cohort. This conclusion concerns that fitted cohort, not every historical record in BatVerticalDB. `dsel_species_roster.tsv` and the verified v12 numerical CSV are joined by their exact `taxon_key`; the empty intersection is recorded in `dsel_join_inventory_receipt.json`.

The DSEL series also provide neither an individual-level vertical response nor an individual key that can link their diet observations to v12 capture records. The v12 plant-diet variable is a species-constant trait; the DSEL responses are conditional fruit-item or arthropod-taxon compositions at other places and times. Converting the DSEL categories to a broad feeding-guild label would not create a measured species/place/time/response join.

The corrected v12 `pair_id` structure is `landscape|method|condition|taxon_key`. Its campaign information is represented in `panel_id` and `campaign_id`, not the third `pair_id` component. The source CSV used for this audit is `source_artifact/extracted/capture_gedi_diet_n5.csv`.

## 2. Exact source support

`dsel_join_inventory.tsv` contains eight rows: Ghana capture and roost streams, the two Wray species, and four Hartke colonies. WI is explicitly marked as a deposited **diet-only candidate**, not an admitted DSEL3 paired cohort.

| Series | Species and geography | Source keys and units | Important limit |
|---|---|---|---|
| DSEL1B | *Epomophorus gambianus*, one Golokuati colony, Ghana | 21 measured months in 2014–2015; capture-record rows or roost food-item occurrences | Each stream has 18 primary months; streams do not create multiple colonies |
| DSEL2 | *Eptesicus fuscus*, southern Wisconsin | 73 primary species/site/year/week contexts, 81 pooled guano samples, four sites | Species comes from the diet metadata, not the trap's static `bat_sp` |
| DSEL2 | *Myotis lucifugus*, southern Wisconsin | 121 primary contexts, 130 pooled samples, seven sites | GPS is deliberately withheld by the source |
| DSEL3 | *Plecotus austriacus*, BE and FL, Eifel Germany | BE five paired primary rounds/48 EP; FL six rounds/51 EP | One species per colony; BE round 7 has incomplete nighttime trap support |
| DSEL3 | *Plecotus auritus*, NP, Eifel Germany | Six paired primary rounds/56 EP | Resource support exists for NP, but not the conspecific WI colony |
| Deposited Hartke diet | *Plecotus auritus*, WI, Eifel Germany | Five rounds 3–7, 48 EP plus four SP samples | No Malaise resource support; valid only for a separately specified diet-only question |

### Ghana provenance and response boundary

The current local archive contains the executed source-reading script and derived tables, but not the original `Ghana.xlsx`. The script asserts the capture species, reads the workbook's monthly fruit abundance and diet sheets, and preserves capture-row counts. It does not use capture column `r[2]`; without the workbook, that unused column cannot be certified as lacking an animal identifier. The retained analysis contains no individual identity or height key. This limitation is recorded rather than treating a missing workbook as evidence that all original identifiers were absent.

The capture stream has 370 source rows and 262 matched fruit incidences; its primary 18 months retain 353 capture rows and 256 matched incidences. The roost stream has 1,008 matched fruit occurrences, all in its 18 primary months; these are not 1,008 independently identified bats or samples. Both responses are conditional on 13 monitored fruit categories. Pollen, flowers and unmatched items do not support a measured whole-diet plant fraction.

The primary paper describes the single Golokuati colony, ground mist-net sampling, roost collections and monthly plant phenology: [Abedi-Lartey et al., DOI 10.1002/ece3.5150](https://doi.org/10.1002/ece3.5150). Ground-level mist nets describe sampling design, not an individual measured height response. Local numerical support comes from `dsel1b_recovered/coverage.tsv` and the retained source-reading script.

### Wray: four actual shared-resource keys

Exact matching of the already-admitted treatment-only cohort yields only these common site/year/week/resource combinations:

| Site | Year | Week | Shared trap sample |
|---|---:|---:|---|
| COO | 2018 | 27 | BL_705 |
| COO | 2018 | 28 | BL_723 |
| COO | 2018 | 29 | BL_743 |
| COO | 2018 | 32 | BL_794 |

Each has one admitted context for each bat species; `wray_shared_resource_contexts.tsv` records all eight context rows and their diet sample IDs. COO and HOR are both shared site codes across the entire campaign, but HOR's species switch is across years. A raw-metadata HOR 2016 week-34 MYLU candidate has a diet year/date conflict; a COO 2017 week-29 MYLU candidate lacks an OTU sample column. Neither exclusion was reversed.

Thus a contemporaneous, shared-resource species contrast has one site and four weeks. It cannot support a multi-site environmental control or isolate a general species effect. A new same-species versus other-species transfer design could use independently held physical sites, but would have to exclude that physical site from both species' donor sets and acknowledge site/environment confounding. No such score was calculated here.

The source descriptions are `paired_insect_data/README.txt`, `WRAY_METHOD_AUDIT.md`, the workbook's `table.s1.metadata`, and the admitted DSEL2 tables. The scientific name *Eptesicus fuscus* is verified against the [primary diet publication, DOI 10.1002/ece3.8978](https://doi.org/10.1002/ece3.8978); the trap README's spelling `fuses` is not used as a species synonym.

### Hartke: calendar and identity limits

`paired_guano/Metadata.md` identifies BE and FL as *P. austriacus*, NP and WI as *P. auritus*. Its opening prose says 2024, while its explicit round-date list and the article say 2022. The audit retains the explicit dates as source labels but uses round ordinals for admission and chronological splitting. It does not silently repair the year conflict.

The 603-sample, 3,623-taxon binary matrix and 603-row metadata file share identical sample-ID sets. `Sample_ID` and `Replicate` identify guano samples, not bats. There is no individual-height field. Single pellets can originate from the same unknown individual; counting EP as independently identified animals would be unsupported.

WI remains in the deposited curated matrix. The provider's late block headed `Guano Samples comparable to MT_Similarity` attempts to remove `-WI_`, which does not match the deposited `-WI-S...` names. Earlier code separately describes guano quality controls. This supplies retained diet observations; it supplies no failed or zero-valued WI resource observations. The old paired DSEL3 admission is unchanged.

## 3. Independent DSEL4 eligibility audit, before scores

Reading the source metadata and binary community matrix independently confirms 233 deposited guano samples: 213 EP plus 20 SP, across 23 colony-rounds. All four colonies share rounds 3–7, giving 20 contexts with 185 EP and 17 SP.

| Colony | Species | EP at round 3 | 4 | 5 | 6 | 7 | EP total, rounds 3–7 |
|---|---|---:|---:|---:|---:|---:|---:|
| BE | *P. austriacus* | 9 | 10 | 10 | 10 | 10 | 49 |
| FL | *P. austriacus* | 10 | 8 | 5 | 10 | 8 | 41 |
| NP | *P. auritus* | 10 | 8 | 10 | 9 | 10 | 47 |
| WI | *P. auritus* | 10 | 10 | 9 | 9 | 10 | 48 |

Every context has at least five positive EP samples. The prespecified exclusion of family Ischnopsyllidae and exact *Demodex folliculorum* affects one FL EP sample and eight WI EP samples; none becomes empty. Admission stays at 20 contexts/185 EP under that sensitivity. The source labels resolve to exactly two taxa, *Ischnopsyllus indicus* and *Demodex folliculorum*. No other exclusion was added.

`dsel4_prescore_context_support.tsv` gives counts, sample IDs, positivity after the fixed exclusion, and each context's role for target 6 and target 7. `dsel4_prescore_fold_support.tsv` gives the eight target folds, SELF/SAME/OTHER donor identities, common training rounds and target EP counts. These are support receipts, not scored results.

## 4. Methods review of the proposed frozen DSEL4 design

The proposed primary comparison is coherent: SELF and SAME each use one colony and exactly the same past rounds, 3–5 for target 6 and 3–6 for target 7. Restricting dates to their four-colony intersection avoids WI's missing round 2 and prevents different training windows among comparators. BE round 7 can be used for a diet-only target because its old exclusion was based on resource-night completeness.

The primary SELF-versus-SAME contrast evaluates the value of the recipient colony's history relative to a conspecific colony's history. It controls the bat species label, but not local habitat, shared seasonal dynamics, sampling batches, or unidentified individual contributions. Two conspecific pairs are evaluated in both directions; eight target contexts are not eight independent population replicates. Rolling histories reuse earlier observations.

SAME has one donor colony and OTHER pools two. Equal colony weighting does not equalize donor count or information volume. Consequently SAME-versus-OTHER remains descriptive, and any difference cannot be attributed uniquely to species. SPECIES_POOL versus GLOBAL_POOL also changes the number of donor colonies. This does not invalidate the matched primary SELF-versus-SAME contrast and does not require adding a comparator after results are seen.

Implementation should calculate each context's source-defined diet response, then form the Hellinger centroid from the square roots of context compositions with the frozen colony/time weights, square and close it, and apply epsilon smoothing exactly once to the prediction. Held responses remain unsmoothed. Empty responses must never be repaired with a uniform distribution; the source-only check confirms this issue does not occur in the fixed exclusion sensitivity.

No resource variable is part of DSEL4. WI's absent resource samples must not enter any predictor, denominator or inferred availability. The fixed 335-family source vocabulary is an offline, source-defined label set; it is not an open-vocabulary forecast. No independent field replication is added: the protocol is a new contrast frozen after DSEL3 outcomes were already exposed and must be described as retrospective.

## Files and reproducibility

Run `python v12_bridge/build_dsel_join_inventory.py` from the workspace root to reproduce the key inventory, shared-resource roster, two DSEL4 support tables and SHA256 receipt. The script reads deposited source matrices and existing admission tables only. It does not import a fitting script or calculate any loss or prediction.
