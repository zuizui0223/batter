# B64A — source-qualified observed food and resource traits

2026-12-06 JST. Post-B63B data integration and source-quality correction. This is a
source/support audit, not a new effect test or a rescue of B58P/Q or B63B. It is
deliberately limited to the already admitted observations and already selected
trait values. No new matching model, p-value, inferred feeding-height profile,
food-availability surface, or niche-redundancy score is calculated.

## 1. Frozen source identities

- B63B canonical artifact 15985682256, SHA256
  `92ed76966a3f1253639a2f89620d77072e93dc4e98612bc2a72885cd617eb453`.
  Preserve its 296 bat × botanical-area × accepted-plant links, 386 distinct
  site/reference food-evidence rows, original record IDs, taxonomy, and exposure
  selection. These are positive source records, not absence observations.
- B58P expanded support artifact 15972673685, SHA256
  `36556223adb56c8d1ec31b9502014b25b77addcc8d389fe93260b9d29f45d6fb`.
  Preserve original natural-log values and frozen Pizo > Guerra > Manu > FRUBASE
  priority. No source averaging or fallback after a quality exclusion.
- B58O source artifact 15973510988, SHA256
  `b8f574471cbaad6b65ed59dc417ffa271315f589e5a04521036e647164beae72`;
  original Guerra S2 workbook SHA256
  `2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e`.
- B58F artifact 15970516029, SHA256
  `467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e`;
  NeoBat artifact 15970310725, SHA256
  `9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1`.

## 2. Qualification before export

Join accepted IDs as strings, with unique-key/cardinality assertions. Fruit and
seed dimensions are in millimetres; GIFT aggregated species maximum vegetative
height is in metres. The latter is not a crop, feeding, capture, or flight height.
Use `expanded_trait_provenance.csv`, not the older `*_sources` columns, to identify
the selected dimension source. Retain the original log and reconstructed physical
value and replay them against the selected source aggregate.

Attach Guerra's original `Source_Quality`, `Source_Continuous`, `URL`, `Notes`,
and `Based_on_GenusAverage` verbatim. The row-level genus flag must be interpreted
by trait: for Drymonia rubra (accepted ID 2778713), the notes explicitly identify
seed-trait substitution. Quarantine seed width and length in the qualified export;
retain the original numeric values in the audit, and retain its fruit values.
Any other affirmative or ambiguous substitution flag must stop for source review,
not be silently accepted. No genus, family, or nearest-species imputation.

Keep photograph-derived dimensions visibly flagged as such. Export the compiled
value and a separate value excluding documented photographs so that these are
never represented as unqualified specimen measurements. This exclusion covers
only the explicit Guerra Photograph source label; the retained Pizo/Manu methods
are not certified as non-photographic. Do not overwrite the historical B58P artifact
or silently recompute its original results. Pizo and Manu remain source-reported
compilations; absence of an imputation flag is not proof of original field sampling.

## 3. Products and support

1. An audit of all 594 selected fruit/seed dimension values plus available GIFT
   heights, with source receipts and explicit qualification status.
2. The same 296 observed regional food links with qualified dimensions, separate
   source classes, and explicitly missing actual resource/feeding height fields.
3. The same 386 site/reference evidence rows with original site sampling context
   and qualified traits. Keep unknown effort, season and dates literal; do not
   invent a common count denominator or treat NeoBat Weight as abundance.
4. Coverage by taxonomic-transfer category, bat, area and broad region; both link
   counts and distinct-plant counts. All source link rows remain present when
   traits are missing. These are coverage counts, not ecological effect estimates.
5. A machine-readable gate and verification manifest. Existing minimum 8 broad
   regions for macro geographic inference, 10 focal bats for disjoint functional
   portfolios, and all original coverage/reference gates remain unchanged. No
   inference is admitted merely because a trait can be joined to an observation.

Missing actual heights remain missing, never 0 m. A true 0 m resource-acquisition
observation from a separately verified video would be a separate record type and
does not license 0 m in this compiled list. Species traits are not site-season
measurements. Existing source-study overlap between interactions and plant traits
is possible; this joining operation does not create independent validation.

## 4. Verification and scope

Check source ZIP hashes/CRC, exact observation keys/IDs and source byte identity,
accepted plant/name hierarchy, source-aggregate replay, and no row multiplication.
Verify that substitution quarantine, photograph flags, all unknown height fields,
and empty support are represented explicitly. Retain historical negative/support
stop decisions. Any newly retrieved independent network source is audited
separately for original-study overlap and is not appended here.
