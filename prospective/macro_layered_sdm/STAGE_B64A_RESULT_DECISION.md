# B64A — qualified resource traits attached to observed regional food links

2026-12-06 JST. Protocol commit `3c7f18f870221216cf87fad894408a9752173898`;
initial code/workflow commit `a7366659afd8e3ed94c84b1659cd8ca3a654d858`.
Initial run 47647434490/job146075490345 succeeded; all seven outputs matched local
bytes. Independent review found that the label `nonphotographic` overstated the
available source metadata. Commit `d1efe037ac11d55f6552d31fc910e93744f24064`
renamed it to `excluding_documented_photographs` and documented the limited source
scope; no values or exclusion rule changed. Canonical run **47647800890**, job
**146076662787**, **SUCCESS**. Artifact **15986298340**, SHA256
`1b538c1ec42d8c63f14e255d79488f5feca86201a89d6a4b6e6ea717557330e0`.
All seven canonical remote outputs were independently downloaded, checked against
the artifact hash/CRC, and are byte-identical to the final local execution. The
independent source/identity review passed 14 checks including all 328 coverage
rows; a focused follow-up verified unchanged data under the corrected labels.

## Actual deliverable

The B63B positive-observation cohort now has a source-qualified resource-attribute
table: **296 bat × botanical-area × plant links, 136 distinct accepted plants,
15 bats, 14 botanical areas and six broad regions**. The corresponding 386
reference/site food-evidence rows preserve all 389 original record IDs and now
include the original site coordinates, years, sampling method, season, duration,
effort and elevation fields. These are literal source context, not a harmonized
observation-effort denominator.

| Attribute | Regional links / 296 | Distinct plants / 136 | Link coverage |
|---|---:|---:|---:|
| Compiled fruit width | 236 | 104 | 79.73% |
| Compiled fruit width excluding flagged photographs | 234 | 103 | 79.05% |
| Qualified seed width | 154 | 66 | 52.03% |
| GIFT species maximum vegetative height | 227 | 91 | 76.69% |
| Fruit and seed widths together | 152 | 64 | 51.35% |
| Fruit width, seed width and maximum plant height | 136 | 53 | 45.95% |
| Actual resource height at the food-record site | 0 | 0 | 0% |
| Actual feeding height | 0 | 0 | 0% |

The final two rows mean no measured height was attached from these sources. They
do not mean zero-metre feeding or zero ecological use. Missing numeric fields
remain blank with explicit unknown-status fields. Maximum plant height cannot be
used as a substitute. The three-trait complete cases are morphology/stature data,
not three-dimensional niche observations.

The dimensional coverage is not restricted to already known food species:
fruit width is available for 51/62 species-known links and 185/234 links absent
from the focal bat's outside-region species list. This is descriptive missingness
information, not successful functional-niche transfer.

## Source correction and qualification

All **594** selected dimensional values and **211** plant-height values are
audited against the exact frozen source artifacts. Natural-log values, physical
units, source priority, underlying references and source notes are retained.

The Guerra workbook contains a row-level `Based_on_GenusAverage` flag that the
historical B58P wrapper did not inspect. For **Drymonia rubra**, accepted ID
2778713, the original notes explicitly apply substitution to seed traits only.
The qualified export therefore quarantines seed width **0.25 mm** and seed length
**0.45 mm**. Fruit width **12 mm** and fruit length **17.5 mm** remain available
with the original flag and explanatory notes. The historical numeric values remain
visible in the correction audit; the original B58P artifact is not overwritten.
There are no Drymonia links in this 296-link observation cohort, but it occurs in
six outside-region list memberships for Sturnira ludovici. Observed coverage is
unchanged; all-roster available seed widths change from 110 to 109 plants, seed
lengths from 118 to 117, and fruit+seed widths from 107 to 106. The three-axis
roster remains 87 because this plant has no GIFT height. Prior seed/joint support
stops remain stops; no earlier primary fruit-width result is rescued or rescored.

Four selected Guerra fruit-width values are photograph-derived. Only
**Anacardium excelsum** appears in the observed cohort, in two Artibeus jamaicensis
links (Costa Rica and Panama). Its source notes describe dimensions of hypocarp
and drupe together, not an interchangeable universal fruit organ. The full
source notes are available in the audit. The compiled values remain flagged,
and separate columns excluding documented photographs are exported. This is an
exclusion of explicit Guerra Photograph labels, not certification that all
remaining Pizo/Manu records use non-photographic methods. Source-reported botanical
dimensions are not automatically original specimen measurements, nor are they
site-season measurements at the bat observation.

## Decision and use

**QUALIFIED_RESOURCE_LINKS_READY_ACTUAL_HEIGHT_UNOBSERVED.** Admit the records as
positive food evidence with source-qualified species attributes. Do not admit
food absence, availability, consumption frequency, functional substitution,
vertical response calibration or a new independent field dataset. This operation
does not repair B58P/Q failures or establish the geographically stable identity
transfer that B63B did not support.

The reproducible support audit retains both the original qualified-binomial name
denominator and a separately labelled all-raw-name denominator. Applying the
original >=3 known plants and >=50% qualified-name coverage to both external
training lists and observed lists leaves fruit-width comparisons at **16 paired
site appearances, seven bats, seven references and three broad regions**. The
observation-side condition alone permits 30 appearances/11 bats/11 references/
three regions; training support must not be omitted. Excluding flagged photograph
widths leaves 13 appearances/six bats/seven references/three regions. Seed and
three-axis complete domains yield no co-site pairs under both-side support. These
are support counts on the B63B cohort, not a replay or replacement of the B58P
effect analysis. The original eight-region macro gate and ten-bat functional gate
remain unpassed; no effect or p-value is computed.

The independent support script ran successfully at commit
`34620d538b90bd062a9f9b2b919d74173f2b5826`, run47648313872/job146078323175,
artifact15986893444, ZIP SHA256
`27f517569d81ff17a201d5c36bbe34876240e1eccd22b8c9d115cd3910206234`.
All34 CSV outputs are byte-identical to the earlier local portable replay. The
summary JSON's sole difference is the final added `warnings/nonimputed_scope`
qualification; all numeric values and other fields match exactly. Canonical
remote bytes are retained. `B64A_SUPPORT_ADMISSION.csv` has1210 site-bat/domain/
denominator rows and `B64A_PAIR_SUPPORT_ADMISSION.csv` has1340 candidate-pair rows;
these expanded audit rows are not new observations. `B64A_PAIR_SUPPORT_GATE.csv`
contains all ten domain/denominator support decisions.

## Durable files

- `B64A_OBSERVED_RESOURCE_TRAITS.csv`: the 296 regional links, with source classes
  and missing-height flags.
- `B64A_SOURCE_EVIDENCE_WITH_TRAITS.csv`: 386 source/site evidence rows with literal
  site sampling context and traits.
- `B64A_TRAIT_SOURCE_AUDIT.csv`: 805 source-audited attribute values.
- `B64A_HISTORICAL_SEED_TRAIT_CORRECTION.csv`: the two explicit seed exclusions.
- `B64A_COVERAGE.csv`: coverage by bat, area, broad region and transfer category.
- `B64A_RESULT.json`, `B64A_RESOURCE_USE_GATE.json`, `B64A_VERIFICATION.json`:
  exact results, admissible use and remote/local verification.

The source-retrieval and newly recovered network inventory are separate B64B/C
modules. A different compilation title does not make their records independent of
NeoBat/Aziz; original-study and campaign overlap must be resolved before any new
effect analysis.
