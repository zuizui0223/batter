# GEDI footprint preflight: first-run status (2026-12-03)

Workflow: https://github.com/zuizui0223/batter/actions/runs/47010357267 (head fe429583c876d1ffb18a29d9bfa7544cede3fbd7).

## Observed result

Phyllostomus 2023: reconstructed 2,576 candidate movement pairs from 25 candidate individuals. CMR resolved GEDI02_A.002 collection C2142771958-LPCLOUD, returned 10 granules in the prescribed spatial/temporal query, selected six under the frozen bounded design. Data access stopped with ClientResponseError before footprint-level matching. Bounded incomplete; reference-plane scoring NOT_RUN; no numeric GPS heights parsed. This is an access/QC stop, not evidence of absent GEDI overlap. Job success only indicates the receipt was written.

Artifact 15674012821, ZIP SHA256 2a6aecbc2c6ee92495dcb91ffe1876658e66bfbde7f361e8529e3a0cc0b25c59, independently verified ZIP CRC. The other two panels (Hypsignathus and Phyllostomus 2022) were still running at this status check; no result inferred.

Next gate: inspect all matrix receipts; distinguish catalog discovery, authorized file access and actual valid footprint coverage. Preserve original frozen radius/temporal rules; diagnose transport/access without assuming credential cause. Do not score the three altitude-reference models until vertical datum, bare-earth ground, RH98, and support are verified. No JAE or existing atlas changes.
