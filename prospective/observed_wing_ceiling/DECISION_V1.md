# V1 observed wing ceiling support decision — 2026-12-02 JST

Frozen protocol e0e5904d7e8edbf9c944e1fc258651658d6df9cb; code 09e26e903bc1b25f89eb00ed36b804fd01b1f9ce; workflow d0f552886dc59a07706144dcadae1f4015f8356c. Run [46873366003](https://github.com/zuizui0223/batter/actions/runs/46873366003) completed successfully; internal FOREST_SUPPORT_STOP. Artifact 15599296887, 2660 bytes, GitHub-reported ZIP SHA256 dafba8764625ec2c04d22c2b88d1d5857cf8661d6a851da24cca2e4187c08142. Final machine-readable receipt recovered from actual job log, not independently downloaded/rehashed ZIP. Source files, wing trait artifact and environment source hashes checked by the executed script. No observed quantile or association fitted.

| Attrition | Forest | All vegetation |
|---|---:|---:|
| Joined detector-month units |122|366|
| >=80% exact-binomial menu trait coverage |62|98|
| >=5 detected matched species |34|55|
| At least one additional monitored non-detection and possible variable fixed-size Q90 |28|49|
| Sites |21|39|
| Native ~96.5km cells |9|21|
| 2x2 spatial blocks |8|17|
| Source-token components |7|11|
| Detected taxa |16|18|

Original pre-environment sample 381 unique units, 240 sites, 70 native cells; post-environment 366/233/68. Threshold >=10 detected yields 5 forest units in 3 sites, 2 cells/2 blocks/3 source components; broad 7/5/4/3/5. Frozen primary gate requires 100 units, 60 sites, 20 cells, 15 blocks, 10 source components, 8 detected taxa. Both primary and broad sensitivity fail. Selection of monitoring menu and detector is outcome-blind; detection count used only for endpoint eligibility. No lowering of trait coverage, minimum richness, coordinate guard or sampling-support gates; no inference of physical absence. No local obstruction measurement, standardized detection or verified nightly effort. Coarse forest designation is landscape-scale.

## Check already available alternative data routes

- NPS MIDN and GLCA (analysis/monitoring-network-intake-20261202, INDEPENDENT_READER_RESULTS.md): MIDN 12 forest-joined sites in only 3 tiles, exact classifier species unavailable; GLCA zero admitted forest tiles. Closed, no new threshold search.
- Multilandscape stratum data (analysis/multiforest-capture-strata-20261201, CONTEXT_PORTABILITY_DECISION.md): evidence of variable context portability of recorded height profiles; measured common physical gradient across landscapes and effort-linked exact detector/species table not established. Not a substitute for upper-tail test.
- BatAMP V17 species sorting: already tested a different wing-by-structure estimand and failed; cannot repurpose as independent confirmation.

Decision: close upper-tail fit on this archive. Next independent source admission must establish co-located, temporally compatible forest geometry (prefer measured gap width/free path or local vegetation profile), repeated monitored species with interpretable effort and classification, physical wing trait coverage, nontrivial within-menu detected richness, and multiple independent landscapes. Apply support gate before endpoint fit; if unavailable, advance the layered SDM separately as a potential-use model with explicit limits, rather than inventing physical exclusion or retuning the same archive. Main unchanged.
