# B59-EXT11 executed — original source access resolved; partial observations admitted

2026-12-06 JST. Follows EXT10 at924d08eff8d6949a37cdd71ff37ba77005d54546. The separate macro branch was read at21f0f15edb2006560996f4bc83e01f3ac9603180 and not edited. This is source admission after inspecting source schemas, example values and published results. It is not a preregistered ecological outcome test. No ecological model was fitted, no old successful run was repeated, and no failed contrast was retuned.

## Completed result

Recovered the saved originals for Hendel Black Forest (Dryad xksn02vr1) and McKay Marker windpark (Dryad x0k6djhrp). These resolve the specific original-file HTTP401 stops recorded in B59L/QRS. Six original file sizes/SHA256 values match official Dryad metadata exactly: Hendel XLSX file3563140 and all five Norway files in version266552. Both source datasets are CC0. No download access controls were bypassed. Previously downloaded Yoh/Erasmy uploads were also recovered but match exact already-analysed archive hashes; no independent observations were added from them.

The complete normalized release is in `ext11_source_admission/`. Independent standard-library CSV/gzip readback and six-file rehashing PASS. The release verifies22 data/code/document files; manifests and the verification receipt are additional files. A verifier initially confused the zero-valued clip-inclusion decision with an unknown observed-label count; it was corrected to check these different fields separately. Source data did not change to satisfy that check. A separate review checked the measurement units, event keys, missingness and readiness flags.

## Norway: useful height-specific observations, one tower

Source27516 exported acoustic rows become26742 site+canonical-WAV keys.774 keys occur in repeated exports:703 have identical relevant fields and71 contain conflicting labels/metadata.45 keys also contain automatic Noise versus a manual bat/NoID label;7 overlap the export conflicts, giving109 unresolved keys. Their label/guild/behaviour values remain NA. Affected session totals are explicitly labelled partial and excluded by count readiness. Original row references and competing labels remain in the ledgers.

| Support | Result |
|---|---:|
| Documented active site-nights |951=811ground+140tower|
| Active site-nights without unresolved count classification |929|
| Paired active tower nights |70|
| Tower pairs without unresolved count classification |69|
| Camera images |11420|
| Valid / invalid images |10644 /776|
| Camera site-hour windows |2045|
| Valid-image plus archived-acoustic event joins |845|
| Windows with verified full hourly acoustic uptime |0|

The tower is one location in one windpark campaign. The methods and author code map MetA to45m and MetB to95m, oriented north/east; the figure caption says90m for the upper microphone. Retain both provenance statements. These are above-canopy/rotor-zone observations, not matched forest understory/canopy observations. The unresolved pair is2020-08-03, MetB, automatic Noise versus manual LRE_EPNI. The197 MetA and35 MetB accepted label tokens are source-processing totals; the35 excludes the unresolved clip and is not a complete upper-recorder total. Do not infer actual height use, individual abundance, occupancy, species-specific detection or a cross-forest niche relationship from these values.

The four camera sites are C08,C11,P08,P11. Invalid images retain NA;67 camera-hour windows have no valid image.1169 camera-hour windows have no archived acoustic clip and retain missing acoustic counts. An active-night record alone does not supply every-hour recording effort. The original camera dates are MM.DD.YYYY, established by unambiguous raw values, despite the README describing DD.MM.YYYY. Clip DURATION is not monitoring exposure. Seven automatic Noise records occur in three site-nights missing from the active-night inventory; these are retained without adding active nights. Tower insect observations and the source's restricted weather data are absent.

## Hendel: source-verified plot resource data

Original XLSX15919bytes SHA256b550d9b2ed1448191dfee85caaa5f27321c6a78c65c8925816a340695513b5a3 contains65 unique plots×23columns. The publication analyses64plots; no arbitrary row is removed. The source retains mean active one-minute intervals per night for SRE/MRE/LRE and P.pipistrellus, not captures or individuals. The260-row response table is relational and still represents65plot aggregates.

The bat outcome averages nights1and3; the moth trap operates night2 for6hours. Protocol microphone height1.8m and moth-trap height1.4m are not per-row measured flight heights. Beetle abundance/richness are averages per available pitfall; approximate36-day collection periods start11–115days before the bat/moth campaign (median74). Some periods may overlap; do not call every comparison noncontemporaneous. Actual trap effort and recording uptime are unavailable by row. The paper discloses12plots with regression-imputed understory vegetation, but row flags are absent. Retain that uncertainty instead of treating all65covariate rows as measured. An ordinary public supplement request returned403; roster/imputation membership remains unresolved. There are zero paired bat-height events in this source.

## Duplicate and source gates

Yoh and Erasmy are exact previously-analysed archive duplicates. Gomes, Supi and Pounsin also have existing project analyses. The original24-forest B24 field inventory (blob e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d) contains no Nigeria/Tanshi/Okomu or Kenya/Rainho/Meru records. This is not an exhaustive all-branch novelty claim.

The new Nigerian candidate (Tanshi2019) supplies species-by-site counts pooled across ground/canopy, so separate sampling effort does not reconstruct layer-specific responses. Kenya Rainho2023 supplies paired20/35m mast observations in the article, but repeated raw records are available only on author request, not in the inspected public supplements. No contact was sent. Existing Makiling ground/upper observations differ in placement and sampling period. These sources are registered with explicit reasons, preventing them from being repeatedly proposed as new standardized validation. The bounded search does not prove no appropriate public dataset exists elsewhere.

## Decision and remaining boundary

**SOURCE_ACCESS_STOPS_RESOLVED_PARTIAL_OBSERVATIONS_ADMITTED_NO_NEW_SPECIES_HEIGHT_CALIBRATION.** New practical capability: provenance-checked source tables, a70-night paired tower archive with69 fully resolved count pairs, ground camera/acoustic event joins, plot resource covariates, and machine-readable exclusion/conflict flags. New independent species-level forest-height calibration campaigns admitted:0. No global vertical FD or occupancy surface is updated. EXT8/9/10 and B59T/U/S conclusions remain as recorded.

Further quantitative use should consume these readiness flags and source-specific units. Independent actual height calibration still requires comparable species-level repeated strata with measured effort/detection support across forests. The current ground resource tables remain useful for descriptive support or a separately specified study-level resource analysis; they cannot be silently promoted into the missing vertical calibration. Main remains unchanged.

## Primary sources

- https://doi.org/10.5061/dryad.xksn02vr1 ; https://doi.org/10.1111/1365-2664.14822
- https://doi.org/10.5061/dryad.x0k6djhrp ; https://doi.org/10.1002/wlb3.01168
- Norway author code commit3239b70c7034d42f2a161cee2a73e0e65904b1e4 at https://github.com/airmckay/Bats-Insects-BorealForest-WindPark
- https://doi.org/10.11609/jott.5294.11.14.14788-14801 ; https://doi.org/10.3390/biology12081116
