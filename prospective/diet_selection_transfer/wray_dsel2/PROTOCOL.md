# DSEL2: predicting recorded bat diet at held-out sites

Frozen before predictive scoring, 2026-12-14 JST. This is a source-specific extension of DSEL1 using a different campaign from Ghana. It reanalyses existing Wisconsin data and is not independent replication of Wray et al. (2021, 2022, 2024). Their published outcomes are known; no DSEL2 prediction losses have been inspected when this protocol is written.

## Question and scope

Within each bat species, does local trap composition combined with a correction learned elsewhere predict recorded diet at a held-out physical site better than traps alone, diet elsewhere alone, seasonal diet history, and an equal mixture? The primary endpoint is DNA-read composition in nine matched insect orders. It is not consumed biomass, individual specialization, causal food preference or a vertical mechanism. The correction may absorb stable molecular and trapping biases as well as ecological effects.

The original DSEL1 gate for an interspecific comparison at three shared sites is not met and is not relaxed. Each species is evaluated separately. The experiment here concerns prediction within species across physical sites.

## Sources

Diet: Wray et al. (2022), https://doi.org/10.1002/ece3.8978; Figshare 10.6084/m9.figshare.17267150.v1, ee_supp_mat.xlsx, SHA256 2df3b3b1e10d020a3e9b845f5ec4ed7b12bb95bc34e48f57540b238d2bc97157.

Traps: Wray et al. (2024), https://doi.org/10.1111/ele.14437; Figshare 10.6084/m9.figshare.24954366.v1, blacklight_with_meta_final_2024.csv, SHA256 c9ff5014a53cb9d2e69fade062b6f73e1061234bcbecbb97b8ae5dec1139598c.

Both files came from the respective publications' independently public Figshare deposits; provider MD5 values were verified. The original 2021 publisher supplement was not obtained. These deposits extend the same study series, not new independent field observations.

## Admission and endpoint

Remove only identical metadata duplicates; conflicting rows for a SampleID are a stop. Intersect metadata with explicit VTE_ sample columns: incidence is not a sample. Exclude records whose year disagrees with Collection_Date without guessing corrected dates. Match literal site, year and ordinal week; do not guess site aliases such as ROS/RHO. Require consistent trap year/date, absolute date gap at most seven days, weeks20-36, and unique trap site/year/week keys. Never overwrite diet Species with the trap table's bat_sp site label.

Primary admission uses traps labelled treatment (near the known roost). ENG is labelled control despite appearing in diet metadata and is excluded pending spatial reconciliation. A fixed sensitivity includes all literal matches. Explicitly recorded diet identities at COO/HOR are retained despite site-level species differences; no inferred relabelling.

The nine orders are Coleoptera, Diptera, Lepidoptera, Hemiptera, Hymenoptera, Trichoptera, Plecoptera, Neuroptera and Orthoptera. Use the first five author-supplied order totals, checking their constituent-bin sums. Trichoptera/Plecoptera have dedicated columns; Neuroptera=Chrysopidae+Hemerobiidae; Orthoptera=Acrididae+Gryllidae+Other_Orthoptera. Retain all nine categories including zeros. Other arthropods are outside this conditional endpoint, not inferred absent. Save read/OTU/trap-count coverage.

Keep source-processed samples with positive matched counts; no extra depth or outcome-driven threshold. Primary: aggregate DNA reads to orders, close within each sample, then equally average samples within species/site/year/week. Sensitivity: each positive OTU contributes one detection before the same operations. These are different measurement scales, not independent replications. A repeated BL_sample is used once per context. Guano comprises pooled roost samples, not identified individuals.

## Models and validation

Species/sites need at least five matched year-weeks. Primary leave-site-out holds all years at the target physical site out and requires at least three other eligible training sites. Use equal samples within context, equal contexts within training site, and equal training sites. Score equal contexts within held site, then equal held sites; report each species separately. No held-site diet enters fitting.

For composition p, smooth(p,e)=(1-e)*p+e/9. Primary e=.02; fixed sensitivities .01/.05. U=uniform. A=smoothed current trap composition. D=smoothed equal-site training diet mean. M=(A+D)/2. S=close(A*exp(equal-site mean[log(smooth(d))-log(smooth(a))])) from training pairs only.

C is a seasonal-history baseline fixed before scores: use training contexts in ordinal-week bins20-23,24-27,28-31,32-36, weighting sites equally within bin. Require at least two training sites in that bin; otherwise fall back to D and record it. This checks whether seasonal diet history alone already supplies the predictive information.

Pre-score amendment, same date: add H, a loss-matched history baseline, to every contrast. H=smooth(close((equal-site mean(sqrt(d)))^2),e). The unregularized version is the training Hellinger centroid; the same fixed smoothing is then applied as to D. Arithmetic-mean D alone is not the loss-optimal constant predictor for squared Hellinger distance. H guards against crediting a different averaging rule to resource-dependent correction. No prediction scores had been computed when this baseline was added.

Prespecified temporal extension: train2015-2016 and test2017-2018. Require at least three training sites, each with at least three training contexts; require at least three test contexts per scored test site. Test sites may have occurred in training years. This is a temporal forecast within the region, not a new-site test or a causal WNS comparison. Site eligibility, support and exclusions remain explicit.

Primary loss: squared Hellinger distance, 1-sum(sqrt(observed*predicted)); secondary: total variation. Save actual predictions and train/test support. Compare S against A,D,C,M,H using mean-loss changes, held-site win counts and single-scored-site deletion summaries. Broad descriptive support requires at least five held physical sites within species, majority site gains, and positive mean gains after each such deletion against every comparator. These are not significance tests or independent-study replications. Deletion summaries do not refit the model; folds share training data and regional conditions.

Do not select measurement scale, epsilon, admission subset or thresholds after scoring. Preserve negative outcomes. Exact code, hashes, prediction rows, support and a state file are required. Separately acquired Hartke guano/Malaise data await their own temporal protocol and are not completed validation here. This work does not modify the integrated manuscript or operational3D SDM.
