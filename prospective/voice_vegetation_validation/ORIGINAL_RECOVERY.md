# Original capture-model recovery

Date: 2026-12-06 JST. Updated after reconstruction and the additional source search.

## Current workstream

The user subsequently requested a standalone result. The original-source search
has been closed for now; no original conversation link is required for the
current result. The adjusted call-frequency × relative-foliage result from the
archived reconstruction is presented in
[`standalone_call_vegetation/RESULT_JA.md`](standalone_call_vegetation/RESULT_JA.md).
This does not retroactively verify the historical +0.84/−0.52 estimates.

## Result

The exact analysis described in the conversation—11 forests, 39 species,
aspect-ratio main effect +0.84, call-frequency × vegetation −0.52 and permutation
p-values 0.01/0.04—was **not recovered**. No capture analysis was rerun during
the initial source-recovery stage. A reconstruction was subsequently fitted
and committed as `f97d8e070eb8cf01b38bd92fba2f77bc80f0d124`, without reproducing
the historical numerical results. The
values are preserved in `reported_capture_result.json` as a conversation report.
This is not evidence that the reported analysis did not occur; it is a limit on
the artifacts available in this session.

The original model cannot be frozen as a reproducible computation until its
code, input roster, coefficient output and permutation specification are
available. In particular, neither the definition/scaling of "upper vegetation"
nor the covariance specification can be reconstructed from the four coefficients.

## Bounded search completed

- Related shared-workspace filenames and text were searched for the model's
  species/forest counts, coefficients, random-slope terminology and the reported
  84-entry summary.
- The bat project's saved-file inventory since 2026-12-04 contained 115 entries.
  Relevant file names, dates and text-file metadata were inspected. Seven
  temporally/name-matched candidate files were recovered and inspected. This was
  not an exhaustive inspection of every archived ZIP member in the account.
- The apparent `detection_robustness` candidate, Actions artifact 15926610344,
  was a different 28-species, 53,941-cell hypothetical-detection map sensitivity
  analysis. Its ZIP SHA256 was
  `fd96fb1607fa865f77957faccd4c3775cdb697db5a900caac7c4416ba0e40c64`.
  It was not substituted for the 39-species model.
- The related repository branches and the vegetation/directional-separation
  subtree at `bbf15da59772392fec4b9e4faf9153cabc586ff4` were inspected.

## Related result that was recovered

The repository contains a **different, 48-species, 11-forest conditional
species-pair analysis**. Its saved `frequency_slope.csv` contains:

| Training split | Forests | Estimate | SD | Conditional 95% interval |
|---|---:|---:|---:|---|
| All | 11 | −0.387081307365 | 0.169721576552 | [−0.719729487429, −0.0544331273001] |
| Five additional forests excluded together | 6 | −0.306411016666 | 0.245893937971 | [−0.788354282908, +0.175532249576] |

The eleven single-forest deletions all have negative point estimates. These
saved values do not verify the 39-species model or its permutation p-values.

Pinned result:
https://github.com/zuizui0223/batter/blob/bbf15da59772392fec4b9e4faf9153cabc586ff4/prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/pair_rank/vegetation/frequency_slope.csv

Result SHA256:
`ea58fa4adda9e36d33d1fd67c543ad7d376f39d34be15a6ae17c55f87049d33a`.

The related `directional_separation/observed.py` implements forest-structure
permutations and phylogenetically whitened conditional frequency-residual
rotations. That is also a different test from the reported complete-trait-vector
permutation. It must not supply the missing p-values by substitution.

## Additional search, closed after the standalone-result instruction

The new search inspected 18 previously unexamined saved ZIPs plus one CSV,
inventoried 163 members, and screened 150 text members. It also inventoried
309 remote branches and 600 Actions-artifact metadata entries, then read
specific candidate documents on four additional branch heads. Two targeted
past-conversation searches did not recover an original formula or execution
artifact. These counts describe bounded coverage, not an exhaustive search of
all file contents or proof of nonexistence.

The closest MD4M–R archives concerned historical capture assignment, California
recordings, or mapped trait combinations. The B58Q/B60A/B49/B63B repository
candidates were also different analyses. In B63B, "90" meant 90 species-pair/site
rows, not 90 positive findings; it did not identify the missing 84-entry summary.
The candidate names, hashes and exclusions are preserved in
[`recovery_followup_20261206.json`](recovery_followup_20261206.json).

The original response, standardization, covariance and permutation specification
remain unknown. They are not needed to restate the separate, fully archived
reconstruction result, but they would be needed to claim exact reproduction of
the historical estimates. No additional outcome model was fitted during this
follow-up search or the preparation of the standalone figure.
