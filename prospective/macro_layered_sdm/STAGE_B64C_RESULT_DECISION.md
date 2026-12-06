# B64C — recovered external interaction inventory; original-study independence unresolved

2026-12-06 JST. Census code commit
`481df8507a9a166312ed8aa0b0fa205355fd8280`. Initial run47647918367 failed at
the official Europe PMC supplement request after a45-second response timeout,
before census execution. Exact original S1/S2/S3 workbook bytes had already been
retrieved locally. Commit `34620d538b90bd062a9f9b2b919d74173f2b5826` preserved
those originals, verified their Git blob and SHA256 hashes, documented source
attribution, and changed the workflow to use the fixed files. No taxonomy,
network, source-independence rule or score was changed.

Canonical run **47648313825**, job **146078323099**, **SUCCESS**.
Artifact **15987455171**, SHA256
`1bbe9843f314d348be85d54e6410f584d72e869d69b4428a409067f134833ddf`.
All eight remote outputs are byte-identical to the local census. Original
workbooks are durably retained under `sources/b64c/`, with author attribution,
source URLs and exact hashes; they do not depend on the30-day Actions artifact.

## Recovered data

Guerra et al.2025, DOI10.1111/ele.70274, supplements S1/S2/S3 were recovered through
the official Europe PMC supplementary-files endpoint. S2 is byte-identical to
the B58O trait workbook. S1 is an interaction compilation derived from Fricke &
Svenning2020, not a newly observed field campaign.

| Inventory | Link rows | Animal species | Original network IDs | Study IDs | Coordinate pairs |
|---|---:|---:|---:|---:|---:|
| All S1 |16090|1226|251|162|181|
| Exact matches to frozen1141-bat roster |**1917**|**92**|**100**|**62**|**74**|

The bat subset spans43 genera and20 country labels:1706 link rows belong to
Phyllostomidae and211 to Pteropodidae. Fourteen additional bat-genus candidate
names, accounting for271 original link rows, do not exactly match the frozen bat
roster. They are retained separately and not silently synonymized or scored.

These are compiled positive-link inventories. Coordinates, repeated networks,
multiple years and multiple records are not independent replicates. An absent
link does not establish non-use, and the inventory does not meet an ecological
inference gate merely by having many rows or species.

## The independent-validation gate

The original62 study identities are preserved and compared with the existing
NeoBat169-reference and Aziz311-reference catalogues. Limited normalized
author/year comparisons identify possible overlap for10 NeoBat studies and4 Aziz
studies. The other48 study IDs have no match under that limited rule; they remain
**unresolved**, not independent or novel.

| Provenance state | Studies | Admitted as new independent evidence |
|---|---:|---:|
| Possible existing-source overlap |14|0|
| No limited-match candidate, original bibliography unresolved |48|0|

All62 studies are therefore held from independent-effect estimation. The table
does not claim that all14 candidates are confirmed duplicates or that none of
the48 can ultimately be new. Complete original bibliography and campaign metadata
are required to make that distinction. B64B attempted the original Fricke ZIP via
the public landing link:HTTP403. Its catalogue-advertised API returned401 and
explicitly required a current bearer token. No authentication was attempted.

The Nature publisher fallback was also inspected. Its sole supplementary link
is a two-page Reporting Summary (96226 bytes, SHA256
`397a85a6f9a8cc48c4016f660d068fa750ebc48cd9c1bc649ce0313b5e2a63b3`), obtained
normally. It describes compilation methods but contains no original-study list,
network/study IDs, or joinable bibliography. Both data and code availability point
to Dryad10.5061/dryad.44j0zpcbx. No further listed public source resolves the
required provenance. The narrow necessary input is the original
`metanetwork_data_and_code.zip` (13162238 bytes, catalogue SHA256
`9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033`).

## What this source can and cannot support

S1 preserves original study/network IDs, plant and animal names, coordinates,
locality, country and year. It has no direct organ-height, feeding-height,
crop-amount or observation-effort fields. Its `Dispersal_unit_smaller_Axis` is a
mixed organ/dimension field and is not substituted for fruit width. S2's genus
substitution notes are interpreted per axis; no morphological values are scored
in this inventory.

Once provenance is resolved, a distinct legitimate use would be external
validation of a fixed existing estimand on genuinely independent observations.
The original plant-coverage, ten-bat/ten-reference/twenty-pair/five-genus and
eight-broad-region gates remain fixed. No new effect is computed in this stage,
and prior negative/support-stop results remain part of the scientific record.

Decision **SOURCE_CENSUS_COMPLETE_INDEPENDENCE_UNRESOLVED**. The result is a
verified1917-link candidate dataset with explicit study admission state, not a
positive taxonomic/functional/vertical niche finding.

## Durable outputs

- `B64C_EXTERNAL_BAT_FOOD_LINKS.csv`:1917 original mapped-bat links with source rows.
- `B64C_NETWORK_CENSUS.csv`:100 original network inventories.
- `B64C_STUDY_PROVENANCE.csv`:all62 study statuses.
- `B64C_NEOBAT_OVERLAP_CANDIDATES.csv`, `B64C_AZIZ_OVERLAP_CANDIDATES.csv`:
  auditable limited-match candidates.
- `B64C_UNMATCHED_BAT_NAMES.csv`, `B64C_UNMATCHED_CANDIDATE_LINKS.csv`:
  unadmitted name/link candidates.
- `B64C_RESULT.json`, `B64C_VERIFICATION.json`: exact counts and independent
  remote/local comparison.
