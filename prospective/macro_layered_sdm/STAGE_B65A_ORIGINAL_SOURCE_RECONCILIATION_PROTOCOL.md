# B65A — reconcile original source identity before external validation

2026-12-06 JST. Parent decision commit
`0ffa03373d2ce93cf7326c6b2f7f7a822d1d5b15`.

## Active objective

Resolve the provenance of the fixed B64C inventory (1917 positive-link candidates,
92 exactly mapped bats, 100 original network IDs, 62 study IDs) using the newly
supplied Fricke & Svenning 2020 original archive. This is a source/admission
analysis, not a new ecological endpoint or a retrospective preregistration of
the already-known B64C inventory. No effect is selected or calculated here.

## Received original and fixed identities

The user-supplied Dryad container is
`doi_10_5061_dryad_44j0zpcbx__v20200903.zip` (13162410 bytes, SHA256
`28f6ca6c8eb7db8ae46ffb329002ccfab9974db1dec4373807d3198b9992960c`).
Its single payload `metanetwork_data_and_code.zip` is 13162238 bytes and has the
catalogue-pinned SHA256
`9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033`.
Both ZIP CRC checks pass. The outer transport container and the original payload
are different files and their hashes must not be conflated.

Read data objects only; do not execute the original analysis scripts or stored R
functions. Preserve original member bytes and a manifest. The reference CSV is
MacRoman-encoded; use strict decoding and preserve accented names, quotation and
source year discrepancies. Original analysis code is documentation of object
semantics, not an instruction to rerun the published models.

## Source identity and observation integrity

1. Join the original reference catalogue on exact `Study ID` to S1 `study.id`.
   Resolve aliases and apparent year disagreements using the full citation, not
   the shorthand ID. Retain all 62 entries even when excluded or unresolved.
2. Inspect original network metadata and positive interaction objects. Verify
   joins of study, network, animal and plant identities to the S1 records; retain
   discrepancies and unresolved transformations. Source zero cells are not new
   positive links. Different network IDs, repeated years, coincident coordinates
   and republications do not create independent field campaigns.
3. Compare full citations and available site/campaign metadata with the complete
   fixed NeoBat and Aziz reference catalogues. A confirmed same-publication or
   same-campaign source is excluded from new independent validation. A missing
   string match is insufficient evidence of independence. Keep bibliographic
   resolution, publication overlap, campaign resolution and validation admission
   as distinct fields, with evidence for every nontrivial decision.
4. Where source metadata cannot resolve a consequential candidate, consult its
   primary publication or institution-hosted thesis. Retain uncertainty when the
   original methods, site or sampling period remain unavailable. Never infer
   effort, sample dates, coordinates, taxonomy or biological absences.

## Support before effects

Use only the fixed exact bat roster and previously frozen unambiguous accepted
plant mappings. Separate mapping failure from non-use. Preserve original plant
name denominators; source WCVP text alone does not supply a frozen accepted ID.
Use source-qualified B64A traits and keep its genus-substituted seed dimensions
quarantined. Actual resource/feeding height remains unknown unless explicitly
observed in a source. The S1 mixed dispersal-unit axis is not fruit width.

Audit potential support before source admission as an explicitly labelled upper
bound, then count admitted independent support. Report geography from actual
source coordinates/verified area assignment, with border and unresolved cases.
Do not map a country label directly to an assumed local TDWG area.

Keep prior estimands separate. B63B is correct-versus-swapped food-genus coverage,
with its own whole-reference/whole-L2 exclusions and external-list thresholds
(three accepted native-informed plants, 80% qualified original-name resolution,
two external references), and originally applies to Phyllostomidae. B58P is its
separate fruit-size/functional-portfolio analysis with its original trait
coverage and bat/reference/pair/genus gates. Do not combine their statistics or
invent a new endpoint. The eight-broad-region macro gate remains in force for
macro inference. A large source census does not itself authorize an effect.

Any subsequent external effect calculation requires a separate explicit
identification of which existing endpoint is being replicated, unchanged source
and support rules, and a frozen cohort before scoring. Insufficient support is a
support stop. Prior negative results and uncalibrated vertical scenarios remain.

## Durable outputs

Retain exact source member identities, decoded bibliography, original network
metadata, S1-to-original reconciliation, full source-admission ledger, excluded
and unresolved cases, fixed support counts and the executable reconstruction.
Record the received-file resolution in `RESOURCE_PROGRAM_STATUS.md` so later
turns do not request the already-supplied archive again.
