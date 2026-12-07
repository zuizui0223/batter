# Matched-height gap allocation: execution decision, 2026-12-07

Protocol e8c0b3134172f7c7889edbcc9ce7a8120052eb24; original run [47796365695](https://github.com/zuizui0223/batter/actions/runs/47796365695) failed with L-BFGS-B ABNORMAL, no output artifact. The objective is strictly convex with positive ridge penalties. Damped Newton replacement df59d4df794f340aa79d3636750d4d25485e05d4; rerun [47796538145](https://github.com/zuizui0223/batter/actions/runs/47796538145). All results below were actually independently calculated with equivalent JS damped Newton and pivoted linear solver on exact pinned CSV contents (1,888 nonuniform fits; maximum absolute final gradient 9.95e-10). Python rerun status should be checked separately; do not claim its success based on JS.

Same previously inspected E1 plot; seven dates, 42 synchronized structure-height records, exact species codes only. At least five recorded minutes across six cells: 11 species, 6 genera, 81 informative species-date-height pairs, 285 taxon-active-minute counts, 50 species-date combinations. These counts are not independent animals, nor necessarily unique minutes across species. Trait-complete: 10 species, 62 pairs, 173 counts. At least ten records: 6 species/60 pairs; trait-complete 5 species/41 pairs. Only same-height gap vs closed allocation, not six-cell total allocation or independent forest validation.

## Descriptive observed shares

| height | gap/closed counts | species represented | species-equal gap share |
|---|---:|---:|---:|
| low (3 m) | 26/20 | 7 | .420918 |
| middle (11 m) | 23/3 | 7 | .848739 |
| high (19 m) | 200/13 | 11 | .873060 |

Restrict to same seven species represented at low and high: mean increase .408176, five positive, one zero, one negative. Restrict further to same species and same night with records at both low and high: 17 paired comparisons, date-equal increase .407755, six of seven dates positive. These are descriptive, not independent-unit p values; inclusion conditional on records in both heights.

## Conditional model held losses (date/species/height equal)

| roster / holdout | common | common + height | species | species + height | species + varying height | traits main | traits interaction |
|---|---:|---:|---:|---:|---:|---:|---:|
| all / date | .559950 | .453146 | .501383 | .440217 | .454041 | -- | -- |
| all / genus & date | .635786 | .494123 | .627264 | .471709 | .506026 | -- | -- |
| all / season | .581750 | .462072 | .561572 | .508708 | .538272 | -- | -- |
| traits / date | .592116 | .456565 | .453063 | .409959 | .418530 | .420858 | .427403 |
| traits / genus & date | .724932 | .527332 | .700401 | .512079 | .554093 | .549511 | .527332 |
| traits / season | .621294 | .473029 | .537363 | .521007 | .546356 | .647999 | .648713 |

Uniform = .693147. Full all-species species+height slope +.952421 per standardized 8m increment (penalized point estimate; no interval; nominal heights). All 33 strict genus-date folds eligible, all 81 rows scored. Trait roster 31 strict folds, all 62 rows. Two season folds (June vs August), same seven dates. Main height candidate beats height-invariant species model in all primary and prespecified all-species sensitivity comparisons, majority of dates. Extra species slopes degrade mean scores in all three primary designs; trait interactions do not meet gate.

| all-species sensitivity | date gain / wins | genus-date gain / wins | season gain / wins |
|---|---:|---:|---:|
| primary | .061166 / 5/7 | .155556 / 6/7 | .052863 / 5/7 |
| >=10 records | .041166 / 6/7 | .128621 / 6/7 | .029515 / 5/7 |
| half penalty | .061143 / 5/7 | .175444 / 6/7 | .046074 / 5/7 |
| double penalty | .059010 / 5/7 | .133526 / 6/7 | .057784 / 5/7 |

Trait interaction vs trait main: date -.006545 (5/7 wins but negative mean); strict +.022179 (4/7); season -.000714 (5/7). At >=10 strict gain -.044411 (1/7); no generalizable modifier. On matched trait roster height main under >=10 season also worsens (-.028051); do not generalize across restricted subsets. Common+height outperforms species+height in all-species season evaluation; do not infer that species intercepts are universally necessary.

## Decision
WITHIN_PLOT_HEIGHT_DEPENDENT_GAP_ALLOCATION / TRAIT_MODIFIER_FAIL / INDEPENDENT_FOREST_UNTESTED. A separable allocation with height-independent gap preference loses information here, even when test dates/genera are held out. Do not interpret gap vs closed as measured vegetation-free volume, pure height-specific habitat preference, individual vertical movement or a causal interaction: acoustic propagation, microphone geometry and uptime, prey, temperature and other spatial factors remain. E1 is a selected publicly previewed subset of Erasmy et al. (10.5061/dryad.cjsxksn6m); full dataset and other plots not in analysis. No new ecological replication; no geographic SDM promotion. Existing BDFFP-to-Belarus edge transfer and Swiss-to-Belarus six-cell forecast were already assessed and are distinct endpoints. Next test: obtain genuinely independent replicated paired same-height recordings with measured local openness/detector metadata and fixed support; do not repeatedly tune E1.
