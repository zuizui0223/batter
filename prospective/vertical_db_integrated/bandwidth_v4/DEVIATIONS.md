# Deviations from PROTOCOL.md (written and pushed before the test is run)

Date: 2026-12-24 (JST). No association between traits and vertical position has been computed for the new source.

## Source accepted
- Kalko & Handley 2001, *Plant Ecology* 153: 319–333 (Belém, Brazil). Parallel ground and canopy mist-netting at three adjacent forest sites.
  - Ground: 1,102 individuals of 35 species in 1,110 mist-net hours.
  - Canopy: 769 individuals of 41 species in 845.5 mist-net hours.
- Belém is not a v9 landscape. The integration register listed this source as "pending, no open text".
- Text read from the chapter text of the volume page at academia.edu/23256329 (offset 1,100,000).
- Two independent passes agree on all 49 species rows (`extractions/`).

## Deviation 1: the table gives canopy shares, not counts
- Table 1 prints, for each species, the percentage of captures in canopy nets, a t statistic, a p value, the number of individuals (n), and a canopy/ground/none assignment. It does not print counts per stratum.
- The percentages are not always n-consistent (e.g. n = 3 with 96%). They are therefore read as the authors' effort-standardised canopy share, not as counts.
- **Score used:** logit((canopy_pct + 0.5) / 101).
  - This is rank-equivalent to the canopy share.
  - It replaces log((U + 0.5)/(L + 0.5)) minus the log effort ratio, which cannot be computed from this table.
  - All tests are rank-based, so only the ordering matters.
  - Species at 0% or 100% tie at their extreme.

## Deviation 2: totals check incomplete
- Six species have no readable n: Rhynchonycteris naso, Tonatia brasiliensis, Chrotopterus auritus, Ametrida centurio, Lichonycteris degener, Lionycteris spurrelli.
- The readable n sum to 1,847 of the printed 1,871.
- These six species are excluded, because the protocol's n ≥ 3 rule cannot be checked for them. No other row is excluded beyond the protocol rules.

## Deviation 3: input adapter in run_test.py
- A branch is added for sources given as (taxon, n_total, canopy_pct). It applies the n_total ≥ 3 rule and the score above.
- The count branch, traits, tests and decision rules are unchanged.

## Other candidates
- Ramlochan & Ansari 2024, Aarhus 2002 and Scultori da Silva 2010 remain inaccessible. Only a publisher page, a request-only page or catalog records were found.
- With one source, H1 is judged as the protocol specifies for a single source: Spearman ρ, a two-sided permutation p from 20,000 permutations, and the Fisher interval.
