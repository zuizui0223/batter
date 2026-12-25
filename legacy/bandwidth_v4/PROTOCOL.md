# Protocol: out-of-frame test of the guild hypothesis (written and pushed before any new source is searched or scored)

Date: 2026-12-23 (JST). Status: committed before any source search, extraction or association is computed.
Background: bandwidth_v1–v3 (exploratory, post hoc). The v3 conclusion was:
- bandwidth predicts vertical rank in aerial insectivores (strong);
- D3/D5 adds information only within Phyllostomidae (suggestive; the guild contrasts were not significant).

## Hypotheses
- **H1 (primary).** Within Phyllostomidae, a larger D3/D5 goes with a higher vertical rank in forest sources outside the v9 default frame.
- **H2 (secondary).** Within Phyllostomidae, in pairs where D3/D5 and bandwidth predict opposite orders, D3/D5 picks the higher species in more than half of the pairs.
- **H3 (secondary, only if at least 5 aerial-insectivore species with bandwidth occur in at least 2 new sources).** Among aerial insectivores, narrower bandwidth goes with a higher rank.

## Eligible sources
1. Neotropical forest studies with species-level counts (captures, or individuals per species) in at least two vertical strata (ground/understory vs subcanopy/canopy, or a height series).
2. The campaign is not represented in `int_default_frame_v9` and not an alternative representation of a frame campaign. The v9 capture landscapes are Amana, BCI, BDFFP, Caparu, Carlos_Botelho, Catuaba, Dzibilchaltun, Guacharacal, Guaribas_SEMA3, Iwokrama, Madre_Selva, Mocoa, MorroSaoPedro, Morro_do_Elefante, Pakitza, Paracou, Paranapiacaba, PedrasGrandes, Pinkaiti, RioDoce, Rio_Itaya, SaltoMorato, San_Rafael, Tolima and Yurubi, plus the La Selva and Tiputini isotopes. The register's duplicates (La Bonetera margins, Pech-Canche/Dzibilchaltun, Rodriguez/Guacharacal, Carvalho/Pedras Grandes) are excluded.
3. Openly readable text with the species × stratum table printed.
4. Found by web searches with these query families:
   - "vertical stratification bats canopy understory mist nets" combined with Brazil, Peru, Ecuador, Colombia, Venezuela, Bolivia, Mexico, Costa Rica, Panama, Guatemala, Atlantic Forest, Amazon or Cerrado;
   - "morcegos estratificação vertical dossel sub-bosque";
   - "murciélagos estratificación vertical dosel sotobosque".
   Every candidate found is listed with its disposition (eligible / not eligible and why), whatever its content.

## Extraction and acceptance
- Each table is read twice in independent passes. A source is accepted only if both passes agree on every cell, and the row sums agree with printed totals where those exist.
- Taxon names are matched to the integrated DB keys with the same rules as v9 (current_key; genus transfers as in `int_species_current`). Labels at genus level or coarser are dropped.
- Nothing is changed after scoring.

## Traits (frozen now)
- D3/D5: `log_ratio_mix` exactly as in bandwidth_v2 (Dietz → v42 → integrated digits → Orkney CT).
- Bandwidth: `inputs/species_traits.csv` of bandwidth_v1.
- No trait values will be added after this protocol.

## Scoring and tests
- **Score.** Two strata: log((U+0.5)/(L+0.5)), minus the log effort ratio when the effort per stratum is printed. More than two strata: count-weighted mean relative stratum. A species enters only with at least 3 captures in the source.
- **H1.**
  - Per source: Spearman ρ between log D3/D5 and score among phyllostomids, requiring at least 5 species.
  - Pooled: Fisher z with weights n−3 and a 95% CI.
  - Support = pooled ρ > 0 with the lower 95% bound > 0.
  - Also reported: the species-level REML slope (genus and species random effects; within-source contrasts; t df = sources − 1, minimum 2).
  - If only one source qualifies, its ρ and permutation p (two-sided, 20,000) are reported, and H1 is judged on the same rule using the Fisher interval.
- **H2.** Share of disagreeing phyllostomid pairs (bandwidth differs > 10%, ratio > 2%, scores differ) in which D3/D5 picks the higher species, with a 95% species-cluster bootstrap. Support = lower bound > 0.5.
- **H3.** As H1 with log bandwidth and the sign reversed.
- Everything beyond this list is labelled exploratory.

## Outcomes reported regardless
- The number of candidates found and accepted, and the per-source species counts.
- All per-source ρ values, the pooled estimates, and whether each hypothesis is supported, not supported, or untestable (too few sources or species).
