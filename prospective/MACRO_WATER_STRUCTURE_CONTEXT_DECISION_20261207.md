# Macro wet-context structural sorting — execution decision, 2026-12-07

Successful [run 47806143800](https://github.com/zuizui0223/batter/actions/runs/47806143800), commit 481ce25a2749aa24388dba1169aedc93662a823a; [artifact 16052588213](https://github.com/zuizui0223/batter/actions/runs/47806143800/artifacts/16052588213). Protocol 6da60addf737800d36fe3dfe0409c3de6f5fce9e fixed before scores. Original four source archives recovered, ZIP hashes checked; exact original setup and paired samples, 1587 cells/28284 comparisons/48 blocks/14 taxa, strict 20327 comparisons/44 blocks/28 providers/13 intersections. Both legacy baseline and joint structure scores reproduced within 1e-7. No new raw spatial coordinates/provider identifiers published. Endpoint is conditional geographic species-label sorting, not true occupancy, flight height or water-margin activity. Same previously inspected pilot; new covariates from existing pinned data; no independent replication.

## Support
WorldCover 2021 permanent-water and herbaceous-wetland fractions summed (W). Nonzero permanent water 641 cells, nonzero wetland 130, either 669; >=1% 330, >=5% 167, >=10% 96, range 0–.55025823. W>=1% at either comparison endpoint in 9,746 strict comparisons, across 32 strict blocks. All 13 strict training intersections have W variation. Support gate passed. W is landscape area fraction, not actual riparian length, gap geometry, volume of clearance, prey or water accessibility.

## Scores (negative cross entropy, higher better)
| Model | Spatial | Strict source + spatial |
|---|---:|---:|
| B adjusted baseline | -.639305507 | -.625884141 |
| S B+R50+PAVD | -.626081260 | -.626736606 |
| W0 B+W | -.645056905 | -.634751847 |
| SW S+W | -.631699516 | -.635034879 |
| I SW+W×R50+W×PAVD | -.635395165 | -.637692059 |
| control SW+W²+low PAVD | -.627574932 | -.633557553 |

Strict SW-S -.008298273 (20/44 positive blocks, 4/13 positive intersections), I-SW -.002657180 (16/44, 2/13), I-S -.010955453 (18/44, 3/13), I-control -.004134507 (22/44, 3/13). I-SW conditional block bootstrap interval [-.007253507,.002094499], delete-one range [-.003964748,-.001723758]. Spatial I-SW -.003695650 (18/48 blocks, 0/5 splits), I-control -.007820233 (16/48, 0/5), intervals negative. No promotion criterion passed beyond support. The same strict baseline already slightly outperforms S; do not claim the local vertical mechanism failed this geographic test because the endpoints differ.

## Decision
WATER_FRACTION_CONTEXT_FAIL / OPENING_GEOMETRY_UNMEASURED. Landscape water/wetland fraction and its structural interactions do not improve the frozen sorting prediction even though support is sufficient. Do not tune water thresholds, replace water by selected transforms, or alter the 3D SDM. The local opposite-direction associations from the prior cross-opening test remain observations of distinct field contexts, not a validated macro mechanism. Area alone cannot identify accessible edge or opening position. A next distinct test, if sufficient primary data are acquired, should define forest–water/forest–nonforest boundary length and gap geometry from native pixel adjacency, then verify temporal and vertical support. Boundary length is horizontal only; local co-located height-specific activity/effort is still necessary to validate vertical allocation. No new independent field site, no pixel adjacency extraction or canopy-gap height estimate performed here. 
