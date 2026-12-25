# Terrain macro expansion — execution decision, 2026-12-03 JST
PR104 only. Design f745fb9bbe95ff94d1949fa68c7304b4b9e9cd3b; code cc8df5626f461b44594fab1160575000d581de5d; workflow 4e5c1f86b7ebf2bc439df0be950a7e0b29a44e9c; completed run 47026350252 (9/9 jobs success); all receipts/aggregate fixed loss curves 84d54de604a3b23db929ee854076381a37413874. Original support-gated synthesis code 31e1489a4bcbe10012208b0123256d35de670bc7. Separate whole-source diagnostic frozen before cross-taxon grid scores at e9689c7ff108e903564b6afa1b3a73ef37e68fb8, code d21122257f4aa469f0b451886816a2d1127bed18; executed identical grid aggregation in JS with results 9ed4b1e3c83d8e03d9f551a4ed2a40e151b4b05e (fixed 0/1 loss replay max 1.4211e-14 m). Python synthesis implementation archived but not independently run. Completed job logs parsed; artifact registry digests recorded, not all archive bytes independently rehashed. No raw points, biological IDs, or spatial block identifiers exported.

**Nine panels, seven taxa, 151,216 native mapped-surface pairs and 218 individual-panel units. No generalizable ground response established. Original strictly admitted cross-taxon transfer SUPPORT_STOP (3 taxa); separate six-taxon whole-source diagnostic weak, heterogeneous, not a rescue.** No new forest or canopy outcome in this expansion. All eight original Movebank source checksums and pair counts matched; Nyctalus exact Zenodo SHA and coordinate check passed. 151,768 candidate pairs; 151,216 eligible after finite map/height and individual gate. Observations across 2009–2023, retrospective FABDEM not necessarily contemporaneous; marine control not interpreted as measured ground or sea floor; positive elevation sensitivity is not a land mask. Motion proxy not classified flight state; 218 panel units not verified unique individuals. Individual count and support, not raw pairs, determine strength.
|panel|native pairs|individual units|full Huber betaG|joint coverage|joint gain Z0-Fg m|strict pass|
|---|---:|---:|---:|---:|---:|---|
|Tadarida|4345|8|.066362|.770081|+.061016|support limited|
|Eidolon|3015|41|.542390|.187065|+1.357042|support limited|
|Hypsignathus|1302|20|.799808|.807220|+7.102074|FAIL sign gate (26/33 <80%)|
|P2016|71881|19|-.006705|1|-.002187|FAIL|
|P2022|5570|47|.354204|.937702|-.608497|FAIL|
|P2023|2534|20|.796828|.865036|+.309442|FAIL|
|Myotis vivesi (marine)|6255|11|.016000|.859632|0|FAIL|
|Pteropus|53752|4|.214597|.033301|-.000863|support limited|
|Nyctalus|2562|48|.542507|.872365|+.154386|FAIL|
H favorable effect (individual +10.403546 [6.003773,15.611013], 18/20; joint [3.498051,10.930031], 26/33; neighborhood joint +7.242981), but strict 80% sign criterion fails native and neighborhood joint; do not round 26/33 up. E individual +2.063141 [.796261,3.595823], 33/41, neighborhood +2.127761 [.833535,3.696040]; joint +1.357042 [.423837,2.292225] only 18.7% coverage, no admission. N joint +.154386 [.037314,.278886] on all-surface support, 33/51 blocks; individual gain .036041 interval crosses zero. New endpoint distinct from forest-only N. Tadarida/Pteropus fewer than 10 test individuals (8/4); E and Pteropus spatial coverage low. P2016 and P2022/P2023 same taxon, striking panel difference (-.006705 vs .354204/.796828) cannot be assigned to species morphology. GPS errors, sampling intervals and geography confounded. Two very large panels (P2016, Pteropus) have 19 and 4 individuals. No model or thresholds tuned. 

Whole-source exploratory leave-taxon-out diagnostic (6 nonmarine taxa/8 panels, structural native full-fit support only; preserve original stricter stop). Fit other five taxa, equal taxa then panels; use exact fixed beta grid, all three P panels excluded together; held all source records on native support. 
|held taxon|other-taxon beta|gain vs zero m|
|---|---:|---:|
|Eidolon|.50|+2.227121|
|Hypsignathus|.22|+4.308080|
|Nyctalus|.51|+.046592|
|Phyllostomus|.51|-.003910|
|Pteropus|.51|-.016732|
|Tadarida|.73|-5.817497|
Equal-taxon MAE Z0 26.643713, G1 26.635534, fitted shared slope 26.519771 (gain .123943 m / .465%). 3/6 improve; leave-one-taxon score-omission range [-.712885,1.312230] m; H omitted mean -.712885. This is not an independent confirmatory test: previous within-panel outcomes known, same source sets and design changed only for distinct marginal transfer estimand. No species-level trait fit below preregistered 10 taxa, no causal inference. 
Next priority: expand genuinely new public tracking taxa with explicit altitude datum, event timestamps, individual ID and spatial support; no retrospective canopy match as a contemporary observation. Audit whether longitudinal flight context/sampling interval can explain differences before fitting trait effects. Preserve original three-taxon four-panel forest-specific canopy FAIL and Nyctalus result (1e9fb92264d2d0e4ec839c174c78c476f1d0538a). PR104's 89-taxon macro geography and 10-species atlas remain distinct; no main merge/JAE changes.