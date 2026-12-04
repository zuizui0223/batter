# Local context and fragmentation digit-shape diagnostic — 2026-12-04

Design: 704758d2929d5f9ee872fed48f1f48e6c7dbe964 (frozen before scoring).
Decision: SECONDARY_FOUR_LAYER_SIGNAL_NOT_ROBUST; LOCAL_MEASURED_STRUCTURE_JOIN_UNAVAILABLE.

## Amanã source support stop

Retrieved the original Marques et al. 2015 workbook via existing B47D artifact 15834807081. ZIP SHA256 d3d1dca00896b03121ba0a7d48db290bfcc21c6ad26da18fcf33a3775788a2c5; XLSX SHA256 a5ada47665050bf01eb8a915f23169c93d9d90a8ebf584d02140d8427f8c0a4a. Opened original workbook. Two habitats x 10 sites x three nominal strata, 18 complete sites. Eleven exact unflagged species overlap digit table. At >=5 passes and >=2 sites per habitat, only Eptesicus brasiliensis (5 forest/8 river), Myotis riparius (3/4), Saccopteryx bilineata (8/10), S. leptura (6/5) remain. Three genera, two families. At >=10 passes, three species. No new model fitted: insufficient support for held-species transfer and no measured site-specific foliage density.

## BDFFP pooled fragmentation diagnostic

Source Silva et al. (2020), DOI 10.3390/d12020067, Table 1 HTML. Archive literal rows in silva2020_table1.csv. Blank count cells encoded as zero reported captures, not biological absence. 46 source rows. Artibeus cinereus CF components sum to 29 but printed total 28; excluded rather than corrected. Full transcribed CF layer totals 1045/92/112/59 (1308 combined), versus printed 1046/92/110/61 (1309 combined), printed grand total 1308; sum of transcribed printed species totals 1307. Fragment totals reconcile 1316/170/238/45=1769. The full CF table is not fully reconciled. Use only row-consistent admitted taxa, no margin forcing or assertion of error-free transcription. Digit input exact names from archived Castillo-Figueroa table, blob dad26417db5402ef2dbfe41e6e4da4d38b3e62e6; retain previous suspect-value exclusion. Genus normalization for Dermanura as previously documented.

Primary eligible: 13 species, 10 genera, all Phyllostomidae, 872 continuous-forest and 1462 fragmented-forest captures. Use known CF count composition offset and equal-species conditional count-share cross entropy. Compare H shared habitat shift, T H+ridge genus/subfamily, S T+log FL, D S+log LD3/FL and log LD5/FL. T is taxonomic control, not a fitted phylogenetic covariance model. Fixed lambda 1, training-only trait scaling. Species-held and genus-held fits run; no independent landscape held out. BFGS and L-BFGS-B objectives agree to <1e-8, gradients <1e-6, as asserted in executed code.

Genus-held CE, H/S/D:
- Primary 2 layers: 0.3751983393 / 0.3807391523 / 0.3776744033. D-H gain -0.0024760640; primary fails.
- Primary 4 layers: 0.6803841348 / 0.6771196116 / 0.6677723159. D gains H 0.0126118189, S 0.0093472958; positive genus counts 8/10 and 9/10; minimum after removing a scored genus 0.0079025881 and 0.0060187365. These deletion sensitivities are aggregation of existing held-out scores, not refits.
- >=10 captures per habitat, 4 layers: 0.7319636764 / 0.7303827555 / 0.7211253216.
- >=2 morphology specimens, 4 layers: 0.6521852254 / 0.6565262419 / 0.6571430684. 8 species, 7 genera; no gain vs H or S. Both restrictions give same set.
- Hence the four-layer secondary endpoint passes the primary-roster score gate but is not robust to specimen-count restriction. No confirmatory causal claim; no promotion of overall interaction.

Post-score diagnostic, chain-rule decomposition of the four-layer predictions (no new fits): CE = binary understorey-vs-upper CE + observed upper share * conditional CE over 3 upper bands. Primary D-H improvement binary -0.0020957336, within-upper +0.0147075525, total +0.0126118189; D-S binary +0.0008973476, within-upper +0.0084499482. >=10 captures D-H binary -0.0048927252, within-upper +0.0157310800. >=2 specimens D-H binary -0.0084152745, within-upper +0.0034574315. This is exploratory localization of predictive score, not a new independent confirmation.

## Reproduction and limitations

Run python fragment_digit.py . in this directory with numpy pandas scipy. Archive of executed local inputs/outputs and decomposition created for user. SHA256: source CSV 069123c2f2140aef83bd8544722ba9bb46b15014b921072780cd0896dc314155; trait CSV df3dafc71e06e3b79dcbfd86d70a3780b7555983e71960eddab3bc0777a31d3b; script 23a487eaab6a913466319651c67ed2eca81818b561e27e0eed6551211ccdb777; detailed output 047692cecd62bc349908b53e9953db3ac464e131f9b917e5fdcfada520e46027; decomposition 1b3f19e6aab66024e549b7b79096c88dcc7ecc97cacf46df685c9d8d8e1a1d84.

Next admissible target: Almeida et al. 2019 BDFFP field LiDAR (DOI 10.1002/eap.1952; data DOI 10.5281/zenodo.3241782). Must establish actual common plot IDs/coordinates, dates, height bands and bat effort/observation counts. The present table is habitat-pooled, not plot-level, and contains no measured foliage density. Cannot use fragmentation treatment as measured structure, cannot infer causal redistribution of true flight heights, or claim external validation from this site. This diagnostic predicts recorded capture proportions conditional on observed CF profile. Do not modify existing SDM/main. Stop tuning this pooled table.
