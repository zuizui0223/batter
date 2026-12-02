# B4 executed results (2026-12-02 JST)

Design c7c344e5896f5153fbc67b49b777c5d6f39387e1; code 55c68f2893cec8384963d7de6f52604b8513b927; workflow 48e34b7d0761ec17a9f2cff47a0ab5593d28f3f2; run 46824522945 completed successfully, job 143266180148. Artifact 15576734757, upload SHA256 ee7443bf7a29c016383159cd03e6d064956700d9101639fedb9b8f3738db7bae (job log; artifact bytes not independently downloaded). 

## Finnish prey network

Official NCBI efetch XML for PMC6262732 obtained; SHA256 4576ba6c8c53711702857b549a13cc0f252f87a6225acc956e558d48cf790809. Table 2: 547 consecutive unique prey-unit IDs, all five binary predator totals exactly reconcile with Table 1 (340,301,329,105,277), 267 Lepidoptera rows, no unparsed rows. Source Vesterinen et al. 2018, doi:10.1002/ece3.4559. M. mystacinus is secondary because only one pooled sample. Matched EIDC CSV hashes verified.

| Predator | Prey units | Lepidoptera units | Exact resolved Lepidoptera names | Matched moth names | Equal unique matched prey forewing mm |
|---|---:|---:|---:|---:|---:|
| M. daubentonii |340|170|169|96|11.9922|
| E. nilssonii |301|132|131|69|12.2210|
| M. brandtii |329|174|173|88|11.3381|
| M. mystacinus (secondary)|105|72|72|36|11.3194|
| P. auritus |277|160|159|89|13.5281|

Primary pair results (all units Jaccard distance; Lepidoptera units distance; shared Lepidoptera units/union):
- Md–En .58499; .61468; 84/218
- Md–Mb .51002; .49123; 116/228
- Md–Pa .57176; .48624; 112/218
- En–Mb .55172; .54286; 96/210
- En–Pa .55138; .51777; 95/197
- Mb–Pa .57075; .52212; 108/226

Binary reported prey-unit sets, not incidence frequency, selection or effort-adjusted distance. Same study previously reported dietary differences and prey-size differences; current descriptive joins do not establish a new mechanism. Only two primary predators (Md, Pa) match European R50 roster; three including secondary Mm. Predeclared >=6 species >=3 genera gate fails. No R50 model.

## Plecotus activity annotation repair

3179 deduplicated sample-by-resolved-Lepidoptera incidences replayed, 2482 exact trait matches. Sample-equal within dataset-colony, equal colony groups. EIDC codebook RTF hash f20ec4aca5afda904cd734825a72b1663312400031def80e613d8ecb06e09942 verified in B3. Documented trait flags, not activity exclusivity; unflagged does not prove inactivity. Three flags can coexist.

| Predator | Diurnal flagged % | Nocturnal flagged % | Dawn/dusk flagged % | Night OR twilight flagged % | Forewing mm |
|---|---:|---:|---:|---:|---:|
| P. auritus |8.526|99.723|22.149|99.911|16.6464|
| P. austriacus |12.567|99.332|18.558|100|17.0997|
| P. macrobullaris |19.012|99.787|18.935|99.787|15.9668|

Corrected recorded-only cohort (macro x, micro 1) retains 1125/682/667 matched incidences and gives diurnal 8.542/12.661/19.039%, night-or-twilight 99.911/100/99.779%. All three show near-saturation of documented nocturnal/twilight activity. Diurnal flags overlap nocturnal traits and cannot identify prey taken while resting. Forewing reproduces prior all-matched estimates. No habitat response fit, no cross-guild inference, no significance test. Corrected prior coding issue, not an independent dataset.

## Decision

B3 EBI timeouts diagnosed by independent NCBI retrieval for Finland, not retried for Mata or Alberdi. Multi-genus descriptive network now established (three genera, four primary predators), but European R50 overlap still insufficient. Priority next: source-specific matrices with both Plecotus and Rhinolophus plus other roster genera; do not add more within-genus descriptions or use unweighted links as diet proportions. Main unchanged.
