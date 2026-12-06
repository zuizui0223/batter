# Pre-submission manuscript QA — 2026-12-06 JST

**TABLE_AND_FIGURE_REPRODUCTION_PASS / CORE_REFERENCES_AND_METHODS_COMPLETED / SUBMISSION_GATE_NOT_YET_CLOSED.**

Initial head 6e090613ebee168fafde27a8fe0456285c2fe0ed; QA workflow at 9b63a3a90d69939da30c8828933ed7f5a1d2106e. [Run 47604238901](https://github.com/zuizui0223/batter/actions/runs/47604238901) completed successfully. Actual standalone Node execution from pinned Git source objects generated all five SVGs and all machine-readable supplementary tables and reproduced tracked files exactly (`git diff --exit-code`); CairoSVG produced PNGs of each at native size. Read and visually inspected rendered images. Figs 2 and 4 had nearly overlapping paired markers; adjusted y positions by ±7 px for 22 and 10 pairs, respectively, without altering x data. Updated the source builder and SVGs at 120568605478ce88bd9d055b83adf21889c9cc8b. [Revalidation run 47604400108](https://github.com/zuizui0223/batter/actions/runs/47604400108), job 145939618690, succeeded. Exact readback and render markers observed in job logs. Revised Fig2/Fig4 images inspected and both markers visible. No model fits or raw field data acquisition. No claim of final print-size/journal-layout validation.

## Numerical claims

40 explicit displayed numerical tokens checked against frozen results and figure data. These are targeted readback checks, not an independent fit or proof of every manuscript sentence. Exact values and source identifiers saved in [QA_RECEIPT.json](QA_RECEIPT.json). Prior 138 aggregate-score readback checks and 486 archived capture-row census preserved. VNV5 combined-domain gate remains false; negative acoustic prediction result retained. EXT1 is one exploratory external table, not independent FD validation.

## Manuscript changes

- Added explicit dyad mixture grid, posterior weighting and repeated-archive admission caveat; full multistratum feature vector and nominal effort integration in [supplementary model specification](../supplement/MODEL_SPECIFICATION.md). Clarify common dispersion rather than an environment-dependent ecological variance.
- Complete core reference list with 18 entries (including the Conenna Dryad deposit). Checked public bibliographic records for cited papers, GEDI, PHYLACINE, Rao-related variance partition, CRPS. Added Pires & Fabián citation to the new-to-model table. Clarified two distinct Silva author teams in the survey ledger. No exhaustive original-source bibliography or priority claim.
- Recorded actual render/check run and offset captions. No change to statistical outputs, main branch, or operational atlas.

## Remaining blockers

Original-source complete bibliography and permissions, historical taxonomy and recapture details, and Conenna numbered PF/AR source references require completion. The Dryad metadata list confirms the references file exists but live opening failed. The Pires publisher record's reuse statement should not be treated as sufficient confirmation of unrestricted CC BY redistribution. Full independent replay of the statistical fits themselves has not been performed during this audit. Submission to a specific journal still requires formatting and reduced-size figure inspection. No journal submission or email has been sent. 
