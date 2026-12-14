# DSEL3 state

Updated: 2026-12-14 (Asia/Tokyo).

## Completed

1. Source pairing, effort handling and fixed family/order universes were specified before scores in commit `6485af0fb5e4190126170d02c3a152dee4b4dade`.
2. All ten declared settings and nine models were executed: 80 evaluated context/settings, 720 model scores, 24,376 category/prediction rows.
3. Independent source reconstruction, time isolation and common-site recomputation passed. Reporting aggregation was independently recomputed from context losses. PNG/SVG figures and descriptive tables were generated from saved outputs.
4. [DECISION.md](DECISION.md) records the result, limitations, source discrepancies and interpretation boundary; compact outputs are in `results/`, exact independent review code/receipts in `review/`, and the descriptive script in `descriptive/`.

**No analyses are running. DSEL3 is complete.** No fitting or parameter search is queued.

## Current conclusion

Own-colony diet history H reduces future-round H2 by 58.1908% relative to contemporaneous traps A and by 13.5498% relative to other-colony past diet P. All three colony means favor H in both comparisons. Current-resource correction S fails the frozen incremental-value gate and has higher mean H2 than historical-resource correction S0 in all nine family-level settings.

## Unresolved questions and next boundary

- P contains other colonies, including the other bat species. The observed H–P advantage cannot separate species, colony and geography. A future species-specific test needs genuinely shared resource contexts for multiple species and enough independent locations; this source has no such contrast.
- The resource proxy does not identify true accessible prey abundance, causal selection or the reason NP differs from BE/FL. Family and order results differ, so do not replace the primary endpoint by whichever resolution favors an effect.
- Pellets do not identify individual bats. There are no individual-specialization or vertical-niche results in this stage.
- Published versus processed taxon-count discrepancies remain documented; WI exclusion does not resolve them. The stage uses the deposited processed matrices as specified.

Ghana DSEL1B, Wray DSEL2 and Hartke DSEL3 are completed stages. Do not rerun, tune, relabel endpoints, search new removal rules or reuse sensitivity settings as independent replications. Any next predictive analysis requires a distinct question/data contrast and a new protocol frozen before scores. Existing access stops and source provenance remain in [../NEXT_SOURCE_ADMISSION.md](../NEXT_SOURCE_ADMISSION.md). Manuscript and operational atlas files were not altered by this stage.
