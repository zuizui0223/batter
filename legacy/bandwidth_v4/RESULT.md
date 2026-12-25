# Registered test: result (2026-12-24, run after commit b4085001)

One eligible and readable new source: Kalko & Handley 2001, Belém. Thirty-two species entered, 29 of them phyllostomids with n ≥ 3. Twenty of those have D3/D5 and 18 have bandwidth.

| Hypothesis | Result | Judgement under the protocol rule |
|---|---|---|
| **H1** D3/D5 positively related to vertical rank in Phyllostomidae | Spearman ρ = **+0.50**, 20 species, permutation p = 0.028 (two-sided), Fisher 95% 0.07 to 0.77 | **Supported** |
| H1, REML slope (genus and species random effects) | +0.13 per SD [−0.10, 0.36] (one source, so df = 2) | Reported, not decisive |
| H2 D3/D5 wins the pairs where it disagrees with bandwidth | 11 of 12 pairs (92%), 7 species, species bootstrap 0.50 to 1.00 | **Not supported** (lower bound not above 0.5) |
| H3 bandwidth among aerial insectivores | — | Untestable (one source; too few insectivores with bandwidth) |

## Exploratory, not registered (exploratory_belem.json)
- Bandwidth among the same phyllostomids: ρ = −0.19 (p = 0.44, 18 species). The direction is as expected but the association is weak.
- On the 12 species with both traits:
  - D3/D5 ρ = 0.53, bandwidth ρ = 0.03.
  - Partial correlations: D3/D5 0.64, bandwidth 0.43.
  - The two traits correlate at −0.52.
- One species per genus (16 genera): D3/D5 ρ = 0.36 (p = 0.17). Part of the association sits within genera (Carollia, Artibeus/Dermanura, Phyllostomus), and the genus-level test lacks power.

## Reading
- In a forest and a study never used before, phyllostomids with a larger D3/D5 sat higher (canopy share).
- This is the first out-of-frame support for H1. It is one source with 20 species, and the model with taxonomic random effects is not significant.
- H2 (D3/D5 beats bandwidth within phyllostomids) points the same way but does not pass the rule.
