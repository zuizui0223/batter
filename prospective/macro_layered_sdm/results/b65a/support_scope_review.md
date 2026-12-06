# B65A support-stop scope review

**判定：6 focal bats / 4 focal genera は条件付き上限として使用可能。固定 S1 だけという限定に加え、名前対応・trait/coverage 判定・network/reference portfolios を固定し、追加操作を reference unit の全体除外に限る必要がある。全 Fricke archive、今後の名前解決、部分行除外・site 再編まで含む無条件の上限ではない。**

Read-only review of `b65a_support/README.md` and `b65a_support/support_census.py`; no census rerun, effect calculation, gate change, or support-code edit.

## 1. Whole-study deletion に対する上限は成立する

証明に使う基準は `Phyllostomidae_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound`。この scope は raw `study_id` を reference unit とし、確認済み18 publication の全行を除外する。

コードは、固定された各 network/bat の distinct qualified-name 分母、trait を持つ accepted-ID 集合、3-ID / 50% gate と network 内2 eligible bats の条件から site lists を作る。それを reference/bat ごとに union して portfolio `P(r,b)` にする。その後、異なる references `r,s` の focal bat と `s` の alternative bat だけを使い、3-ID 条件と strict disjointness を判定する。

ここから追加の raw study/reference を**全体として**除けば、残る reference の site lists と `P(r,b)` は変わらない。残存 reference 集合を `R'` とすると、

`anchors(R') = {a in anchors(R): a.ref_a in R' and a.ref_b in R'}`。

新しい anchor は生じず、focal bats/genera も増えない。従って現行57 anchors / 6 focal bats / 4 genera / 13 reference units は、**この固定表現における追加の whole-study deletion** に対する上限であり、10 focal bats / 5 genera の固定 gate は回復できない。

Citation-collapsed scope について同じ証明を使うなら、既存 component を丸ごと除外する必要がある。component の一方の raw study だけを削ると、残る reference の union が変わり得る。現在の Castano/Lozano の collapsed/separate 結果一致は、その2通りの現行結果の確認であり、任意の将来の reference/campaign 再編への上限証明ではない。

## 2. Strict disjointness は record/site 変更に対して非単調

例えば `A={a,b,c,x}`, `B={d,e,f,x}`, `C={g,h,i}` は `A∩B={x}` のため不適格。B の1記録 `x` だけを除くと、3集合とも3 IDs以上を維持し、両方の交差が空となって**新しい strict anchor が生じる**。これは概念例であり、今回のデータへの追加分析ではない。

同様に、未解決名の除去は coverage 分母を減らして新しい site eligibility を作り得る。逆に追加の名前解決・原陽性行の導入は、既知ID数や coverage を増やす一方、集合の交差も変える。bat 名の分割、site/campaign の再割当、reference の pooling も同じ固定性を壊す。したがって「残る疑義を保守的に解消すれば support は必ず減る」という一般化は不可。

## 3. Source crosswalk と S1 分母の位置付け

原データ照合の50 raw rowsの多義な animal alias と7 raw rowsの未解決 plant label は、現 support census が採用する固定 S1 labels と別の検証問題である。現行ラベルを条件として計算した6種という数を無効にするものではないが、それらを修正・分割・行単位除外した後も6種以下だとは、この census から保証できない。

S1 は trait-selected derivative であり、S2 が報告する network plant names による分母は**固定 S1 内の分母**。全原 Fricke 観測の分母ではない。また source audit の未解決例が示すように、S2 の “Network_plant_species_name” を全て literal original RData labels と同一視してはいけない。原データを追加した場合の support について単調な上限関係は証明されていない。

1,917は raw S1 rows、unique network/study/bat/WCVP-plant keys は1,895。現コードは site の denominator を `nunique()`、portfolio を `set()` で作っており、この重複はその2演算を直接膨らませない。文書では “1,917 raw S1 rows” と記載するのが正確。

## 4. 推奨する停止表現

> 固定 B64C S1 の Phyllostomidae 表現について、現行の名前対応、S1 内の trait coverage 分母、network と reference ごとの食物集合を固定し、確認済み18 publication を全体除外した。残る raw study IDs を別 reference として保持した場合でも、strict fruit-width MMD の候補 support は57 anchors、6 focal bat species、4 focal genera、13 reference unitsで、固定の10種・5属 gate を満たさない。この固定表現から reference をさらに丸ごと除外する限り、この不足は回復しないため、この候補分析は support stop とする。原 Fricke archive 全体、名前対応の改訂、行/site 単位の除外・再編後の support には、この停止判定を拡張しない。独立性の admission と効果推定は行っていない。

README 冒頭の太字文と summary の “upper bound” にこの限定を接続するのが必要な文言修正。数値・gate・実装を変更する理由は今回の review では見つからない。Within-site matching は別 endpoint のまま保持し、この strict stop を転用しない。

## 5. Original-versus-S1 の成果は source validation / inventory

原 `value > 0`、原名、重複、未同定植物、site/year と引用を回収したことは、データ系譜と候補観測の存在を検証する成果である。原 exact-bat `net.long` の2,091 raw positive rows / 2,070 unique original ID pairs、109 networks / 70 studies は固定 S1 cohort へ追加していない。これだけで source independence、完全な観測 effort、site-season の同等性、全原 denominator、crop/feeding height、効果・外的妥当性を確認したことにはならない。

Evidence files: `b65a_support/run/support_upper_bound.json`, `b65a_support/run/citation_alias_support_guard.json`, `b65a_source_schema/output/reconciliation_result.json`, `b65a_source_schema/output/source_quality_report.json`.
