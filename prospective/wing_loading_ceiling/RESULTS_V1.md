# V1 decision: mapped wing-loading upper-tail constraint (2026-12-02 JST)

Frozen protocol d6d789267545e7cd0928a0e53230abd7e7e2a5ba; code 22c3f15a7725b67a5027c13e2b56b0c3c40eb98c; workflow run [46871445702](https://github.com/zuizui0223/batter/actions/runs/46871445702), COMPLETE. Artifact 15598676502 SHA256 343ebb8e2eb693555e98a4755f5a5294aae6c965c4d56f5943ab88ecae4b02fa; source focal mean replay maximum error 1.3322676295501878e-15. Independent artifact audit run [46871797534](https://github.com/zuizui0223/batter/actions/runs/46871797534) SUCCESS: archive SHA/CRC, no cell reuse, calipers, region/block counts and ten endpoint block/region aggregates verified to 1e-10. No refit or gate changes.

| Design | Admitted regions | Admitted pairs | Q90 (95% conditional interval) | Q90−median (95% interval) | Negative Q90 / spread regions | Decision |
|---|---:|---:|---|---|---|---|
| primary24 | 2 | 3692 | not evaluated | not evaluated | — | SUPPORT_STOP |
| guard12 | 5 | 4517 | −.000756176 [−.002248405,0] | −.000759874 [−.002280261,.000179410] | 2/5, 4/5 | FAIL |
| ambiguity24 | 5 | 4666 | −.000766303 [−.001911205,.000211260] | −.000089460 [−.003112263,.003307216] | 1/5, 3/5 | FAIL |
| family24 | 2 | 3692 | not evaluated | not evaluated | — | SUPPORT_STOP |

Log wing loading contrasts, high vs low lower-half PAVD fraction. Both scored designs have median richness 17 and median distance 37.95 km. Median PAVD difference .05424/.05450, lower-half PAI proxy positive .83772/.83669. Q90 ≈ −0.076% on original scale. guard12 region Q90 Africa −.00368026, East Asia −.00010062, Europe/North America/South America exactly zero. ambiguity24 Africa −.00395891, East Asia +.00007826, Europe +.00000890, North America 0, South America +.00004023. Not a robust contraction of upper tail. Primary test unavailable, sensitivity tests fail; neither establishes absence of a biological physical constraint. Mapping uses expert range polygons and lower-half PAVD fraction, not local occurrence or navigable space; actual vegetation density, terrain and prey effects not identified. No causal exclusion, shape equivalence, or validated accessibility term. Do not promote any alternative threshold or conditioning on turnover into a new primary on these same data.

Next diagnostic (not a new hypothesis test): independently recover exact membership arrays and count identical versus replaced-species pairs, without altering comparison roster or reporting an outcome for support-stopped designs. Check whether map-scale species composition can respond at the environmental comparison scale. If almost invariant, shift to independent observed survey data rather than optimize map-matching thresholds. Sister-pair test independently stopped at 2 qualifying pairs, zero allopatric.

Main unchanged; no submission.
