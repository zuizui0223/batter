# V51B decision — frozen geographic support STOP (2026-12-01 JST)

Contract 14ce7c23a229a6d8beda5926bdf6a860981a5ba6; geometry clarification bddacb23c8331d46e168eef4e6668ae7886d0da1; geometry implementation cb35f98888c5cf5cc1770ed12ea37ab4d144d2a8; census a0df19928dffb358a8c30944493ea32c7213faf5; workflow a2c49c06914db1a2bd00959ec0f7561149ddd020. Run [46526389173](https://github.com/zuizui0223/batter/actions/runs/46526389173) succeeded operationally; actual stage V51B_FROZEN_SUPPORT_STOP. Artifact 15431971976, 413102 bytes, independently downloaded and verified SHA256 7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7, ZIP CRC clean. Members: result JSON SHA256 c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b; CSV SHA256 33910f0462bb5bd90f13c268146ea676291881d25c6d906ba88055dc1baba7d9; membership NPZ SHA256 8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e. Membership matrix 160 x 167361, primary canonical SHA256 c99ce9589e80035cd0329a60d8ac83cbef78daaf9f12e9328f4e2487f5f455f1. V51A receipt member exactly matches admitted prior SHA256 2cb740a293cca14e32dcb80a541bde8036b3ecbe90689ec81c40ef35ac341a62. All 160 exact names present, one feature each, no invalid individual part repairs or unwrapped parts needed in this roster; two MDD versus acoustic-table family differences (Cloeotis percivali and Triaenops persicus). The frozen acoustic-table families and focal exclusions retained.

| Region | Forest cells | Any inside at 24 km | >=480 raw cells each side (before mixed-block screen) | Common 24-km species/genera | After exclusion | Secondary 12-km common species | After exclusion (12 km) |
|---|---:|---:|---:|---|---|---:|---:|
| Europe |7457|24|21|6/5|5/4|8|7|
| North America |28257|35|31|10/7|10/7|12|12|
| East Asia |36249|41|24|17/6|7/3|18|8|
| South America |55513|27|24|12/12|12/12|14|14|
| Africa |35895|54|28|16/12|13/10|20|16|
| Australasia |3990|21|14|0/0|0/0|0|0|

Primary common 61 species-region rows, 59 species/31 genera/11 families; excluded 47 rows, 45 species/28 genera/9 families. Both gates fail. Secondary common 72 rows, 68 species/36 genera/11 families; excluded 57 rows, 53 species/33 genera/9 families, both fail. In Australasia no species has >=3 qualified mixed blocks at either grain; maximum one block at either primary grain. Only North America, South America and Africa retain the prespecified regional minimum after exclusion. Recounted CSV and ternary membership against the verified forest-mask artifact. These diagnostics use geometry/support only, not the biological outcomes.

Fine geometry increases cell resolution but does not generate independent range-edge contrasts. No V51C ecological model fit or score, no acoustic-versus-wing conclusion, no rejection of biological hypothesis. Close V50/V51 map-edge design without choosing favorable regions, weaker guards, new block sizes or relaxed gates. A distinct observation-based question requires independent observation-method and effort support; do not use map-edge failure as evidence for either trait domain. No merge or submission.

Independent full mask replay: using the two verified membership matrices and independently indexed integer block/tile IDs, recomputed all 3,840 species-region-grain-guard rows. Every mixed-block count, inside/outside cell count, inside/outside tile count and pass flag agrees exactly with the archived CSV. Both membership canonical hashes match. The STOP is not a support-counter implementation discrepancy.
