# Result (run once after commit 00816354, 2026-12-25)

**No test passes after the registered Holm correction (.082 each).** Taken one at a time, H1 and H2 pass all three nulls. H3 does not.

| Test | Statistic | P shuffle / tree / plots | Holm |
|---|---:|---|---:|
| H1 voice and openness, two regions | +.60 | .007 / .027 / .019 | .082 |
| - Apennines, 9 species | +.40 | .145 / .265 / .200 | |
| - Kilimanjaro, 9 types | +.80 | .006 / .018 / .018 | |
| H2 bone and openness, Kilimanjaro, 10 types | +.68 | .016 / .040 / .030 | .082 |
| H3 weaker height sorting under open canopy | Apennines -.98, Belarus +.28 | .003 and .71, combined .061 | .082 |

## Reading
1. **The direction of H1 holds in all four regions with measured or mapped openness**: Aargau +.92, Belarus +.60, Apennines +.40, Kilimanjaro +.80. The joint shuffle P in `posthoc.json` (.0005; three forest regions .004) includes Aargau and Belarus, whose results were already known, and uses the *P. kuhlii* bandwidth alone in the Apennines (+.28).
2. **Kilimanjaro is open against closed habitat, not gaps inside forest.** Within its forest plots the sign turns (voice -.43, 7 types; bone -.33, 8 types; both far from significant). Without molossids voice is +.37 and bone +.11. With canopy height in place of openness, bone is +.20 (P .29).
3. **Borneo points the other way.** Long-range types are recorded less in heavily logged forest than in old growth (rho -.56, 7 groups; totals per night, published Table 1). Logging class is not openness at the detector, but this is not support.
4. **H3 is seen in one forest only.** Apennines: voice sorts species by height in closed plots and less so in open ones. It holds without any one species (-.67 to -1.11, P .001 to .066) or plot (-.79 to -1.15), and when the 11 stands are shuffled instead of plots (P .004 to .006). It is absent with peak frequency (+.24, P .75) and in Belarus. Example: *Barbastella* upper share 91% in the closed half of plots, 40% in the open half.

## Use in the paper
- Supporting evidence for one sentence: narrow, low calls go with open space, sideways as well as upwards.
- Not usable as a main result: that canopy structure changes height sorting. One forest supports it, one does not.
- No bone claim inside forest from this source.

## After registration
`d.plot` was corrected to `d['plot']` before the run, after a trial on scrambled data. `posthoc.py` and `posthoc_stands.py` were written after the result was seen.

## Where public data stops here
Point-level lidar tables for bats exist for Borneo (Zenodo 7740421) and Switzerland (EnviDat 306), and satellite lidar for the unused netted forests, but these hosts are closed to this environment. The Swiss table is by guild, so it cannot test species traits.
