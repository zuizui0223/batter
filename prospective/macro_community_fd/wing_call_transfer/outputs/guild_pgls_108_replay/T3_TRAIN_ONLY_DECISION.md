# T3 train-only audit — COMPLETE, no sensory superiority

Frozen technical repair adc06d3eab6bf7df878998878ce65f5269a2692e; implementation 2fc1ac96f53838bbe85317ccfb287532164c9a55; workflow 3c3d0ba0268e91422e1078ed5b8ff1eed97b0b57. Run [46636469366](https://github.com/zuizui0223/batter/actions/runs/46636469366), job 142604156822 succeeded. Artifact 15480069847 (22410 bytes), independently retrieved ZIP SHA256 597ceb8ebb78e3790253ba801a8766fec5326a78f6c5b42eac1ed393ed92f566 matches registry, CRC clean; result member 274811 bytes SHA256 cca3922a3fcd69f09b85dc571f761cee7c24949468ae40c82930ea13e569dc3f. All source/code/table hashes and original per-sample T3 score replays passed in runner. Original analysis unchanged; this is a technical correction on previously analyzed mapped exposure, not an independent ecological test.

| cohort | endpoint | original A-W % | corrected A-W % | corrected conditional bootstrap 95% | A-B % corrected | W-B % corrected |
|---|---|---:|---:|---|---:|---:|
|108 primary|RH98|+.386719|+.386719|[-28.3467,+21.5338]|+2.495793|+2.117262|
|108 primary|PAVD|-9.523037|-9.523037|[-48.5371,+19.6289]|-9.014783|+.464061|
|85 no CF families|RH98|-.501268|-.501268|[-32.6699,+23.5848]|-.339292|+.161168|
|85 no CF families|PAVD|-12.323706|-12.323706|[-46.7969,+16.2482]|-13.669291|-1.197953|
|83 certain|RH98|+14.889356|+.119748|[-34.5077,+26.4270]|+10.401483|+10.294062|
|83 certain|PAVD|-18.007382|-18.007382|[-52.7263,+7.1286]|+.056058|+15.307043|

Every model/fold lambda = 0 in five of six designs, so original and repaired predictions are identical in those cases. In certain-only RH98, training-only lambda is zero in 20/33 B, 27/33 W, 18/33 A, 30/33 AW folds, compared with globally fitted lambda B .845357, W 0, A .827689, AW 0. Corrected MSE B .02877108, W .02580937, A .02577846, AW .02313119; joint AW improves relative to W 10.37677%, relative to A 10.26932%, but this is one already-inspected subgroup and endpoint and not evidence of sensory superiority, general complementarity or independent validation. Genus-level A better than W count changes 17 to 13 of 33. All corrected A-W intervals cross zero. Full and no-CF cohorts remain unchanged. Preserve original T3 FAIL, V55B FAIL and all prior support stops. Do not tune covariance or choose favorable subgroup after this diagnostic. No actual forest-use, detection-corrected occupancy or flight-height result. No merge/submission.
