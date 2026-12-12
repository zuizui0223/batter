# G20 / G20b: resource capture, substrate and profitability (2026-12-13 JST)

Status: SOURCE_ACQUISITION_PARTIAL; no new fitted empirical model, no operational atlas or manuscript changes.

## Source receipts

- Lin et al. (2023): G19 Dryad gate had failed. G20 publisher S1/S3/S4 requests returned HTTP 403; no capture/diet rows recovered. Li & Wilkins (2022) advertised Figshare DOI returned API 404. G20 Actions run 49033536524, job 150822914127.
- Stidsholt et al. (2023), DOI 10.7554/eLife.84190: original article and publisher supplementary workbook retrieved. Workbook URL https://cdn.elifesciences.org/articles/84190/elife-84190-supp1-v1.xlsx ; 36,552 bytes, SHA256 3a60e8236260e91e0c76d00bcaade5a1e7c764f190736f94a0ed86ea03f4e80a. Sheets 1a (34 bat metadata rows), 1b (laboratory condition summaries), 1c–1g (published model summaries), 1h–1i (detection summaries). No individual-by-strategy wild attack/success counts. Mendeley DOI 10.17632/smx7n93syw.1 public listing first returned JSON error 400, root-folder query returned empty array, not evidence that data do not exist. Intake run 49034225526, job 150825124862, artifact https://github.com/zuizui0223/batter/actions/runs/49034225526/artifacts/16641609173 .

## Bounded calculation from published condition summaries

Workbook 1b ground beetle trials: bowl 56 trials, reported success 0.85; natural substrate 67 trials, reported success 0.39. Descriptive change = -0.46 proportion points; natural/bowl = 0.4588, or 54.1% relative decrease. These are repeated trials with 2–3 bats, not independent animals, and no binomial counts were reconstructed from rounded rates. Do not infer a causal or population effect. Ground versus aerial wild success (published abstract 0.30 vs 0.76): conditional break-even ground/aerial energetic reward per successful attack is 0.76/0.30 = 2.533, assuming equal costs and time per attack. This is an algebraic sensitivity, not a fitted optimum or additional independent evidence. Original paper already establishes profitability and strategy switching.

## Next admissible test

Conditional on held-out bat observed attack composition, compare equal-success baseline to training-bat (and if possible training-night) mode-specific capture probabilities for predicted ground/air composition of successful captures. Require actual bat x mode counts of attempts/successes, recording effort and date; preserve zero-attempt strata and cluster at bat/night. Separate success composition from attack/height use, and do not infer energy intake without prey values. For a multi-species field test require independently observed prey supply by stratum and guild, accessibility and matched bat attack or activity data with observation effort. One-species result is a mechanistic boundary, not evidence of interspecific/vertical functional partitioning. No coefficients transferred to the SDM. 
