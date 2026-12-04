# Pre-outcome implementation correction
FD28 initialization executes in FD29's globals and overwrites `src` with the FD26 path. Resolve FD28 summary-kernel source explicitly rather than using the overwritten variable. No change to frozen hypotheses, inputs, swap design, seed, thresholds, outputs or scoring. This correction is made before any FD29 results were inspected.
