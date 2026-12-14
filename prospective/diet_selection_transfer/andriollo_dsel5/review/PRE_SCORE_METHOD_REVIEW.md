# DSEL5 external-study transfer: pre-score method review

Status: design review completed before any DSEL5 score calculation by this reviewer. No target compositions, fitted centroids, model predictions, losses, or outcome comparisons were computed. The protocol was not yet frozen when this review was requested.

## Admissible primary question

The proposed comparison can test whether a fixed dietary composition learned from the German study transfers better to Swiss samples of the corresponding bat species than to the other species. Training uses only the already analysed Hartke 185 EP samples from rounds 3–7. The target study supplies no training diet. This is retrospective cross-study transfer: the German observations are from 2022 and the Swiss study from 2015, so it is not a chronological forecast.

The species label is supplied to MATCHED/SWAPPED; the task does not infer or classify the bat's identity. This remains a diet-composition comparison, not a test against measured local food availability or a vertical feeding mechanism.

## Source-only checks made in this review

The exact Swiss source is `dsel5_source_search/andriollo2021/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv`, from Zenodo 10.5281/zenodo.5076026. The metadata defines `Size` as read number, `ID_MOTU` as lowest taxonomic identification, and `Diet` as attribution to diet. The associated article is Andriollo, Michaux and Ruedi (2021), DOI 10.1111/mec.16073.

- Sample metadata are internally constant for each `Sample_name`.
- `Dataset=PooledStool` and the two matched species give 75 pools: 53 auritus at five colonies, 22 austriacus at two colonies.
- Six colonies have A–K sampling rounds; Sappey has nine, missing H and K. `Date` contains sampling-round codes, not literal calendar dates.
- `Diet=Yes` identification labels each map consistently to one Class/Order/Family tuple. Multiple sequence variants of one label must not be counted as multiple dietary labels within a sample.
- The source's Fannia/Fanniidae sequence-label conflict occurs only in excluded Replica records. No sample-sequence has two identification labels. It does not justify a new primary exclusion or sensitivity.
- Both Blank samples have rows labelled `Diet=Yes`, so selecting Diet alone cannot remove controls. Filter `Dataset=PooledStool` explicitly and keep the other two dataset classes outside the target cohort.

## Conditions to freeze before scoring

### 1. Sampling and counting unit

Within each eligible Swiss pool, count unique `ID_MOTU` identification labels per family key after the fixed Diet filter. Do not count `Size`, raw CSV rows, or unique DNA sequences. Call the resulting endpoint relative taxon-label detection composition: labels include unresolved identifications and need not be guaranteed biological species or independent MOTU clusters.

The training profile is based on repeated detections in separate German EP samples, whereas a Swiss pooled sample combines roughly 15–20 pellets. Pooling, primers and laboratory filtering can affect recovered composition. Record that protocol shift in the scientific interpretation. A different source/target sample size is not corrected by target colony weighting.

### 2. Fixed taxonomic dictionary

A metadata-defined union of the full fixed Hartke dictionary and the Swiss DietYes dictionary is acceptable if frozen before losses. Retain target-only families and unknown-family categories, extending source centroids by zero before the fixed smoothing operation. This is a known closed dictionary, not blind open-vocabulary transfer. Do not select keys by target prevalence or keep only the source-target intersection.

Use composite Class/Order/Family keys and make any unknown-label convention explicit. One literal hierarchy disagreement is present: Sminthuridae is `Entognatha|Collembola` in the Swiss source and `Collembola|Symphypleona` in Hartke. Retain the literal keys and flag the disagreement, or freeze a separately documented evidence-based mapping before scoring. Do not silently call the result a completely harmonized taxonomy or change mappings after viewing losses.

### 3. Training and target weights

Keep the DSEL4 source hierarchy: equal training rounds within a German colony, then equal source colonies within the appropriate donor set, then square and close the mean square-root composition. Smooth only the final centroid with the fixed epsilon. Both species have two source colonies, so MATCHED and SWAPPED have comparable colony/time support. GLOBAL_POOL uses all four source colonies with equal weights; U is uniform over the same fixed keys.

For target loss, first average observed sampling rounds within each Swiss colony, then average colonies within species, then give each species weight 1/2. A pool's final weight is `1 / (2 × n_colonies_for_species × n_observed_rounds_in_colony)`. This gives equal species weights despite five versus two colonies and accommodates Sappey's nine observed rounds without imputing missing samples. Do not average all 75 pools directly as the primary overall score.

Report both species-specific contrasts and all colony means. Fix the language/consistency criterion before losses so that an overall benefit cannot conceal a reversal in one species. No two-study comparison separates species identity from all geography, habitat, sampling, primer or laboratory differences.

## Necessary structural sensitivity recommendation

In addition to the already proposed author-defined Summer+Autumn target subset, predeclare one **source round union** sensitivity. Within each German colony-round, take the binary union of each assigned taxon across its EP samples before counting labels per family and closing the vector. Then apply exactly the same round-to-colony-to-species Hellinger centroid construction and the unchanged Swiss target endpoint.

This addresses the concrete frequency-versus-pool-union representation difference using only source data. It is a deterministic representation sensitivity, not an emulation of pooled extraction/PCR, and German groups still contain fewer pellets. It should not be selected or discarded based on whether the result becomes favorable. Additional combinations or arbitrary contamination filters are not required by this review.

The author-defined Summer+Autumn subset is useful for seasonal-domain sensitivity but should not be described as exact calendar matching to the German August–September rounds. Maintain the full-season primary endpoint and the same target weighting hierarchy within the declared subset.

## Interpretation and controls

Exclude replicate datasets to avoid counting extractions or subsamples of the same bulk as independent colonies or diets. Exclude Blank sample records explicitly; an otherwise eligible prey label appearing in a blank is a quality flag, not an automatic basis to delete that label from all real samples. Keep the deposited Diet annotations and any control overlap audit visible.

The endpoints do not estimate prey abundance, biomass, meal mass, feeding preference given availability, or individual specialization. The target study and its published ecological conclusions were already available when this retrospective question was designed. A positive MATCHED-versus-SWAPPED result would support descriptive cross-study transfer in these two species/studies; it would not establish universal species signatures or causal dietary mechanisms.

## Execution gate

After the root freezes the protocol/config and precise input/dictionary hashes, the primary prediction can be independently reconstructed from source inputs. Necessary checks are source-only training, target pool membership, unique-label deduplication, identical dictionary/smoothing across models, and the sampling-round → colony → species weighting. No scoring was performed during this review.
