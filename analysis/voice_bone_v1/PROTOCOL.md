# Reanalysis on the current database (written 2026-12-25 before any of these results were computed)
Data: Tier A of view int_default_frame_v9 (unchanged through v27 by the v10-v27 receipts) + vertical records added later:
Limousin (v22 Table 7, 19 species x 2 layers, equal simultaneous effort, 44 stands pooled = one forest) and the Belarus plots
of v24 (A-site-rate, 7 plots x 2 habitats; E1 on matched nights), which stay ONE landscape. v28 adds no records.
The v27 sqlite itself could not be downloaded here (network rule); parts are rebuilt from the committed sources.
Limousin's table was seen before this was written, but no statistic on it had been computed.
Position: q = upper rate / (upper + lower rate), lowest against highest layer. >=5 records per species and panel (Limousin: as published).
Every comparison is inside a panel, averaged to landscape. Captures and recordings never mixed.
Main set: all Tier A forests. Sensitivity: without Pinkaiti, Catuaba, Tolima, PedrasGrandes; >=10 records.
Traits: finger ratio D3/D5 (archive > Castillo 2020 > Kikwit adults > CT adults), call bandwidth (archive, then database). High duty cycle bats out of voice tests.
Q1 order: agreement across forests per dyad, species bootstrap; reference = fixed positions (beta-binomial .05).
Q2 voice, insect-eaters (>=90% invertebrates): (a) wider gap for different voices; (b) narrower band higher. Supported = P<.05 by species shuffling AND by Brownian traits.
   Limousin alone: (a) and (b), same rule. Without Limousin and with it are both reported.
Q3 finger, phyllostomids: (a) gap, (b) longer ratio higher; whole family and by food group; fruit-eaters with and without Carollia. Same rule.
Q4 food group: mean position and gap within against between groups.
Q5 forests: share of variance species / forest / species x forest; does species composition explain forest level (positions from within-forest contrasts only).
Nothing is dropped after the fact; failures are reported.
Fri Dec 25 12:20:51 JST 2026

Notes added after the coverage check and before any result:
- Greensboro (recordings) stays out of the main set as in v38: habitat and height are confounded there. Results with it are reported too.
- Species absent from the 247-species tree (Plecotus, Hypsugo, Nyctalus noctula, Myotis dasycneme, a few phyllostomids) are inserted by taxonomy:
  mean within-genus or within-family similarity of the tree.

CORRECTION 2026-12-25 12:3x: the statement above that no statistic on Limousin had been computed is WRONG. bandwidth_v1 (23 Dec, commit 1670d7f9)
had already used Limousin, the seven other Belarus plots and a redwood survey as replication sources for bandwidth ~ vertical rank
(pooled rho -0.64). Limousin was unseen by the 20 Dec discovery, but not new on 25 Dec. New on 25 Dec: the gap (spacing) result in Limousin.

# Is "voice and bone" final? Checks written 2026-12-25 12:3x before running decide.py
Rank model: within-panel rank, panel contrasts, REML with phylogenetic species + independent species effects, forest-random slope; t interval with forests-1 df.
D1 every available trait alone in each group (insect-eaters recorded; phyllostomids netted): bandwidth, peak frequency, duration, mass, forearm, aspect ratio, wing loading, finger ratio.
D2 bandwidth (insect-eaters) and finger ratio (phyllostomids) with each other trait added on the same species. Robust = sign kept and at least half the size against every one.
D3 with foraging group added as fixed classes (database guild, else food group), and order among pairs inside one group.
D4 interaction: (bandwidth slope insect - phyllostomid) and (finger slope phyllostomid - insect), pooled model. Difference "shown" only if the 95% interval excludes 0.
Decision: a trait stays a main claim if D1 interval excludes 0 and D2, D3 are robust. If D3 fails, the trait is reported as a marker of the group, not as an independent axis.
Addition before decide2.py: D2 for insect-eaters needs finger ratios of European species; Dietz & von Helversen 2004 (repo, bandwidth_v2) fills gaps only.
D3b order inside one database guild (panel split by guild). D4 as written; traits scaled on one common scale. Also D4 with insect-eaters from nets added.
