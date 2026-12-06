# B64B — public source access audited; no raw height source admitted

2026-12-06 JST. Code/input/workflow commit
`d1efe037ac11d55f6552d31fc910e93744f24064`. Run **47647800981**, job
**146076663120**, completed the source audit. Artifact **15987026264**, SHA256
`d978ecf3f5ba25d3fea304f7c0dfb35cc213c4d939c7b6bbc55f9860cc422407`.
Workflow success means that the specified retrievals and source-stop recording
executed, not that downloads succeeded. **Zero original files were admitted.**

## Verified source identity correction

The publisher's Data availability statement for Egert-Berg et al. 2021,
DOI10.1186/s12915-021-01060-x, identifies Mendeley **10.17632/brrpng6gzy.1**.
The earlier `bbrpng6gzy.1` was a transcription error. The correct public catalogue
contains 39 KMZ and one MAT file (22559840 bytes in total). Catalogue recovery is
not recovery of MAT/KML observations. Corrected source IDs, ordinary public URLs,
exact expected byte counts and catalogue SHA256 values are in
`B64B_PUBLIC_SOURCE_INPUT.json`.

Sources: https://link.springer.com/article/10.1186/s12915-021-01060-x and
https://doi.org/10.17632/brrpng6gzy.1 . The article describes GPS positions,
visited fruit trees and fruit-amount estimates; no directly measured crop or
feeding-height field was established by this intake.

## Executed retrievals

| Source | Expected original bytes | GitHub Actions ordinary GET | Admitted files |
|---|---:|---|---:|
| Bats_table.mat, corrected brr dataset | 21884 | HTTP502 | 0 |
| Shumi.kmz, corrected brr dataset | 82106 | HTTP502 | 0 |
| Fricke metanetwork_data_and_code.zip | 13162238 | HTTP403 | 0 |

Each fixed URL was requested once in this workflow, with no authentication,
alternative identity, bypass or repeated retry. Local ordinary retrievals had
also returned 502/403. The Fricke public catalogue advertises a second official
API download link; a separate normal local GET of that link returned **HTTP401**
with `Unauthorized, must have current bearer token`. No token was acquired or
authentication attempted. Its response is preserved in
`B64B_FRICKE_API_RECEIPT.json`. Public metadata remain accessible, including the
exact ZIP SHA256
`9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033`.

The four original Mt Wilhelm Dryad file-stream links were also checked locally
against the current public landing page and all returned403, preserving the B60I/J
original-data stop. The new script does not repeat those four downloads or fit
another GEDI proxy sensitivity. A technical retrieval stop is not an ecological
null, permanent unavailability, or evidence that all routes require authentication.

## Positive direct-event evidence kept separate

DePasquale et al. 2025, DOI10.1111/btp.70072, describes five camera-trap observations
of fallen-fruit acquisition at ground level by two Artibeus species, two plant
names and three trees in one study region. The five dated events were transcribed
from the primary article and stored in
`B64B_PUBLISHED_GROUND_ACQUISITION_EVENTS.csv` with source qualifications in
`B64B_GROUND_ACQUISITION_SOURCE_AUDIT.json`.

These are published narrative records, **not newly viewed or audited video
files**. The public video manifest was recovered (283468134 bytes; SHA256
e855946f34e50a5194ca3401c54335a843fc27f5de69c0227b719955143e6cc6), but its
ordinary local download returned502 twice. The workflow deliberately does not
repeat this large download.

Researchers gathered naturally fallen fruits in front of the camera. The records
identify fruit acquisition and departure, not the subsequent consumption height.
Individual IDs and a common effort denominator are unavailable. Numeric resource
and feeding heights remain missing, not imputed to0m. Ficus obtusifolia is ambiguous
in the frozen B58F name resolver, and Manilkara chicle is outside that resolver;
neither is forced into an existing accepted ID. These events establish limited
ground acquisition evidence and do not estimate species-wide vertical allocation,
frequency, coexistence mechanism or macro height coefficients.

Primary article: https://onlinelibrary.wiley.com/doi/10.1111/btp.70072 .
Public video catalogue: https://doi.org/10.17632/dv75d9hhfh.2 .

Decision **SOURCE_ACCESS_STOP_WITH_PUBLISHED_GROUND_ACQUISITION_EVIDENCE**.
Retain exact source failures and source-identity correction. No effect score or
change in any prior scientific support gate is made. The newly retrieved Guerra
S1 workbooks and their study-provenance census are handled separately in B64C.
