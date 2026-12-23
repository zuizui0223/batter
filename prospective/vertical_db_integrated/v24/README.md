# v24 hierarchical validation frame

Preserve 31 Tier A landscape IDs unchanged; separate the new physical-site and habitat endpoints. A-site is not an independent landscape. Do not add these counts.

* A-site: Polillo P2 and P3 (two forest sites, net-nights, tunnel excluded) and Belarus E1 (one plot, two habitats, seven exactly common dates across all six detectors). 3 physical sites / 4 panels.
* A-site-rate: remaining seven Belarus plots, 14 closed-canopy/gap panels, exact per-layer archived active-minute counts and detector-night denominators. Pooled recording periods may differ; rate comparison only, not a matched-night claim. One study/landscape. Full raw nightly recovery is needed for strict matched support.
* A-habitat: 7 habitat/season panels across Madre Selva, Pinkaiti and Amana. Physical location identity unresolved; do not count as distinct sites. Missing Pinkaiti Glossophaga counts remain missing.
* B endpoints: 20 Apennines plots (18 exploratory nominal, 2 sparse), 9 Guadeloupe sites (detection only), 5 Redwood sites (rank-only, rounded layer composition), 2 Nouragues towers (sparse counts, no complete observation grid). Not primary quantitative Tier A.
* 2,652 registered source cells, including preserved zero records, not new observations or new independent forests.
* For all 18 quantitative site panels, a retrospective leave-one-physical-site-out pilot excludes both habitats of the held plot from training. Within Belarus compare same habitat; within Polillo train on the other forest. Only resolved concepts are used, no acoustic group expansion. Compute joint species×relative-layer distributions using effort-normalized rates, normalize each training panel then average with equal weight. Other-site marginal composition × uniform layer baseline vs other-site joint profile. No test-site composition or prior pooled A frame enters prediction. Bray-Curtis and layer marginal MAE (lower better); 2 studies only; no generalization or significance claim. Not a full 3D SDM.
* All panels remain retrospective; strict blind holdout is not implied. Keep geography, study and site ID together in any future blocked fold. For cross-landscape testing, leave all site/habitat panels in entire held landscape out.
* Target 200 genuine physical sites still unmet. Prioritize the BDFFP 164-point paired survey once raw data can be recovered (points nested in two sites; do not call each point a forest), Cévennes 42 stands, and actual effort verification in Apennines.

Build: `python build_v24.py BASE_V23.sqlite OUT.sqlite`. Result is in result_v24.json.
