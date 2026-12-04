# FD13: Context sensitivity of insectivorous bat diet

**Status: completed context/coverage diagnostic; no new calibrated vertical niche, global food map, or diet-to-height fit.** The FD2 height probabilities remain fixed. All dietary measurements here are detected prey-order compositions, not biomass or selection probabilities. Exact species matching only.

## Reproduction

Place the five pinned archives in the input directory (`/mnt/data` by default): `fd12-source-intake.zip`, `bat_vertical_fd_FD2.zip`, `global-acoustic-traits-329.zip`, `fd13-source-intake.zip`, `fd13-season-counts.zip`. SHA256 pins are enforced in the scripts. Dependencies: Python 3, numpy, pandas, scipy, openpyxl. Run:

```
python run_context.py /path/to/inputs
python parse_season_counts.py /path/to/inputs
python run_new_sources.py /path/to/inputs
python audit_fd13.py
```

The two intake workflows on `analysis/vertical-fd-sdm-20261204` contain the exact Zenodo acquisition logic. Original data are not redistributed here. All derived CSV/JSON files and scripts are in the user ZIP; compact outputs and code are mirrored to GitHub.

## FD13A: Held-context prediction

Frozen design: 9f09bc3614214264233a45c5ee9ac2982e29a34d. Alberdi: 263 paired samples, seven species, 38 site labels, five regions; primary eligible 59 site-region-species groups, 245 samples, 32 held sites. Andriollo: 96 pooled samples, three species, nine colonies, three seasons; primary 26 eligible groups/94 samples. Source study reused from FD12. Loss is squared Hellinger to the group-mean normalized order-presence profile; mean loss within site and equal site/region weighting. N=equal species training mean; O=other species mean; S=same species training mean; M=equal S/N shrinkage, fixed beforehand. Held region additionally purges shared site labels. Held season purges the entire target colony too. Primary group n>=3, training species n>=5; retain all supported sensitivity rows. Relative error reduction (N-S)/N:

- Epp site +4.2778%, region -10.5809%; Zeale site +9.0351%, region -4.4120%.
- Andriollo colony +2.9869%, season+colony -1.2872%.

Site-holdout does NOT imply verified geographic proximity. Primary and n>=5 target-group region tests are negative for both primers; Zeale n>=1 is positive, so not a universal failure. Shrinkage M improves primary region losses modestly, but has not been independently calibrated. Balkans/Iberia six exact common atlas+acoustic taxa: same-taxon cross-region Hellinger means .39418/.36452 (Epp/Zeale), different-taxon .45119/.46096. Pair-distance rank correlations -.01786/-.07857; no stable pairwise geometry. With fixed P3 q, trophic beta/gamma Balkans/Iberia 1.7665%/1.2063% Epp and 1.7745%/1.6977% Zeale. Both regions share identical six-taxon roster; all six P3 scenarios favor Balkans, but effect size marker dependent. This is deterministic sensitivity, not an empirical altitude effect.

## FD13B: Additional published data

Frozen acquisition 4c5ef502721f9e8db5258cb0e0363b841822f1b7; schema amendment 615f4a73238ea52bc12a3dd2c1177f5e895b1c43. Intake artifact 15789466556, run 47236716429, SHA256 9c6a5f1ddaa5859a984972ba6b1d706a725e6e9bf5d6cc289a49bf28c3948eae, nine source MD5/SHA256 and ZIP CRC checked. Seasonal denominator artifact 15790065278, run 47237488790, SHA256 c298c50cf0512797e848ca7ecefecff1407a57bf0eb3b040cd4c47efb4c1de40; workbook exact source MD5 and SHA256 verified. No inferred seasonal sample sizes.

- Tuneu-Corral Madagascar, Zenodo 12731904 (diet wPOO) and 12659505 (sample counts), 15 taxa, 454 prey-positive source samples (221 dry, 233 wet). 10 taxa >=5 samples both seasons: within-species cross-season Hellinger .305303 vs between-species .429875 (28.98% lower). Own dry-to-wet H2 .101443 vs equal dry-species mean .128250; reverse .101443 vs .102001. >=10 both seasons: 5 taxa, .278036 vs .385029. Season and sampling location confounded; random identity rank is descriptive, not independent sample-level inference. None of these 15 labels match FD2 or the acoustic dataset exactly; do not rescue by synonym guessing. Source wPOO and FD13A order-presence normalization not pooled.
- Lance et al., Zenodo 6631636 / Dryad 10.5061/dryad.n8pk0p2xz. Strict host assignment and >=5 positive samples supports Myotis lucifugus and Antrozous pallidus, each one locality, both exact FD2/acoustic names. Same positive samples between 16S and 18S yield TV .314286 (24 NY) and .222222 (18 AZ). Ambiguous hosts excluded. No between-species transfer or atlas inference with two supported taxa. No known-order-positive sample means missing target, not zero diet.
- BatPest 1.0.1, Zenodo 7821119: 2308 records, 94 reported exact-format bat binomials, 1945 unique reported bat/prey-label links, 95 reference strings, 51 FD2 and 39 FD2+acoustic exact joins. Apamea and Aphis genus-order conflicts; source order label for Chinavia hilaris also needs verification. Coverage only; no prey taxon harmonization or order profile fit. No missing-link absences, dietary fractions, or independent publications inferred from citation strings.

## Decision

Species-specific diet is neither wholly constant nor wholly context determined. A locally informative species average can lose transferability across regions/season+colony. Next gate is a context-conditioned hierarchical diet model evaluated on whole region/season holdouts, with independent prey/resource data if available. Do not promote the 146-taxon FD12 scenario atlas to a calibrated diet-dependent 3D SDM. Preserve all prior negative/uncertain results. No main-branch merge.
