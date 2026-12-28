# Source recovery: A. obscurus extended wing, A. fimbriatus identified search calls
2026-12-28, follow-up to #139 (head 52c17213d31bd0b579f3d1fe8d858eca893f3425).

**Both measurements remain missing. No admissible complete digit image or original species-verified search-call recording was recovered.** This pass retrieved actual source responses and original photos, rather than relying on indexed literature only. No fabricated values, congener proxies, partial indices, or new traits are inserted into the database.

## 1. A. obscurus
- AMNH MS-1334: [GBIF occurrence](https://www.gbif.org/occurrence/859384981) and [verbatim record](https://api.gbif.org/v1/occurrence/859384981/verbatim) retrieved. Catalogue currently reports A. jamaicensis, while verbatim type status names A. obscurus; catalogue remarks are qualified. [Marques-Aguiar (1994), p. 55](https://repositorio.museu-goeldi.br/server/api/core/bitstreams/2cc2fa23-d4d0-4290-8b24-713fcb712a74/content#page=53) describes spread-wing type AMNH 1334. Museum identity and preparation need curator confirmation. GBIF provides zero media, and direct museum request returned CAPTCHA; official indexed [types page](https://www.amnh.org/research/vertebrate-zoology/mammalogy/collection-information/online-types-database) states the online database is being upgraded and directs photo inquiries to Neil Duncan. This is the strongest targeted lead.
- GBIF preserved-specimen media query: 563 distinct occurrences, 608 media, including 553 USNM ledger occurrences, one NHMUK register occurrence, eight FMNH vouchers (52 media) and one Naturalis skull (two images). All 30 original ventral/dorsal live FMNH photographs and both original Naturalis skull images were inspected. The FMNH exposures do not permit tracing all segments of D3 and D5; the other 22 FMNH media have lateral/frontal/head labels and were not downloaded. Ledger/register images excluded by catalogue metadata, not visually inspected. This is not a screen of all GBIF records without media. 
- GBIF human-observation images: all 117 thumbnails for 75 occurrences screened; none establishes a full traceable planar digit pair with specimen identity. These were thumbnail screens, not original-file measurements. Sophia Point 2020 report p. 27: exact embedded photograph was retrieved; held folded wing obscures distal landmarks.
- MorphoSource: 12 media retrieved as catalog metadata; cranial/mandibular scans or meshes, with three unspecified mesh entries paired with skull scans. No wing media established; CT volumes not downloaded.
- BOLD: direct species query/download yielded 674 sequence records and 667 distinct process IDs (not necessarily 667 independent bats), no image or lengths field. A stratified follow-up of 29 record pages (including all distinct Los Amigos process IDs, with other institutions sampled) yielded 14 photographs; all 14 unresized original files were downloaded and visually screened. Frontal, ventral and lateral views show folded/cropped wings, and no complete planar digit lengths could be traced. ABECA002-06 itself contains zero photos. The individual page screen is not exhaustive across 667 IDs. Legacy specimen endpoint returned 404; MNHN catalog returned HTTP 403. This does not prove either repository lacks suitable images.
- Mottin (2011) fig. 3 credits Fernando Carvalho for an illustrative A. obscurus photo; repository PDF request failed with 503. Original file, voucher links and full landmarks unverified. Secondary lead only.

## 2. A. fimbriatus
| Source | Direct response | Interpretation |
|---|---|---|
| GBIF media type Sound | 0 | No species sound entry in this query |
| Xeno-canto exact taxon page | 0 foreground / 0 background | No publicly indexed recording |
| ChiroVox exact species AJAX | [] | Actual species result empty; full 256-label list contains no Artibeus |
| INPA Morcegoteca species list | target absent | Reference species list excludes target |
| SBEQ catalogue downloaded XLSX | 234 non-empty species cells, 36 labels including call variants, no Artibeus | No target in retrieved catalogue sheet (official description has different aggregate counts; snapshot is not a total estimate of holdings) |
| FNJV via speciesLink | target zero; genus 9 (A. lituratus and Artibeus sp.) | Positive control shows search works; no target |

Macaulay Library lookup was blocked by a bot challenge; no conclusion about holdings. SBEQ committee contact is the best lead for uncatalogued files/collector referrals; published catalogue is not evidence that no recordings have ever been made. FNJV curator is a secondary route. Archived rights and permissions apply; [SBEQ](https://www.sbeq.org.br/comite-bioacustica) requires committee and original collector permission for publication.

## 3. Reanalysis and gate
Replayed #139 frozen run and input/output validation using:
```
OPENBLAS_NUM_THREADS=1 python analysis/artibeus_width_recheck_v1/run.py
OPENBLAS_NUM_THREADS=1 python analysis/artibeus_width_recheck_v1/validate.py
(cd analysis/artibeus_width_recheck_v1 && sha256sum -c SHA256SUMS)
```
All 17 frozen artifacts passed byte-level checks (output not changed). Fruit guild, capture effort known, matched acoustic + mass vs mass-only:
- width: 3 forests, 10 species, 16 profiles; joint partial R²=.118023, conservative p=.7405, Holm p=1; equal-forest mean LOFO MSE +5.1%.
- feasible variance spread: same cohort; joint partial R²=.044063, conservative p=.9026, Holm p=1; LOFO MSE +3.6%.
- full digit ratio + acoustic sample: 3 forests / 8 species / 13 profiles; coverage fails prior 10-species gate. If both missing traits become admissible (holding current capture profiles fixed), 3 forests / 10 species / 17 profiles, still only three forests and not new independent forest replication.
No new-data model fit is represented here. Existing result remains exploratory; neither desirable positive nor negative ecological conclusion is established by zero archive results.

## 4. Admission and follow-up
- For wing: confirm catalogue identity; source-linked orthogonal or calibrated radiograph/photo with wrist, metacarpophalangeal joint and all interphalangeal joints including the D3 terminal phalanx and both tips. Trace all four D3 and all three D5 components; avoid perspective and web-membrane edge proxy; record length uncertainty and source/side. Ratio from a single type is an individual measurement, not a species mean; separate sensitivity before pooling directly measured multiple specimens. The n=49 Rubio partial segment average cannot be converted by substituting an unrelated terminal phalanx.
- For audio: original unmodified full-spectrum file, sampling and equipment metadata, independent species ID and search-flight context. Exclude social calls, distress, calls merely inferred by automated classification, clipping and insufficient Nyquist frequency. Define peak and bandwidth on the same call/harmonic and match compiled database measurement convention or report separately; record pulse/individual counts, aggregation, SNR and uncertainty. Only then update source overlay, rebuild cohorts, apply existing coverage gate, matched mass/wing adjustment, repeated-species/phylogeny dependence and forest holdout. 
- Drafts for AMNH and SBEQ in REQUESTS.md. Nothing sent; no fee or usage commitment. No raw photos, downloadable sound or restricted catalogue re-distributed in this commit.

## Provenance
`source_receipts.csv`: retrieved response URLs, state, size and SHA256 (live sources can change). `image_screening.csv`: specimen metadata, source URLs, visual/metadata exclusion and image digest; human-observation hashes are locally resized thumbnails. `morphosource_screening.csv`: media identifiers. `amnh_type_record.json`: selected public catalog fields. `summary.json`: counts and zero-admission flags. `build_audit.py`: rebuild metadata receipts from cache (response URLs for subsequent retrieval; BOLD query ID dynamic). Human visual screening decisions are documented, not computed by the script. Exact cached binaries remain outside version control; retrieval of live responses may not reproduce hashes. 
