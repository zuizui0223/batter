# コウモリの森林鉛直利用データベース v2

公開研究の捕獲表・録音集計を森林、調査方法、条件、種名で照合し、翼・音声・体重・食性・森林構造・系統と結んだ研究用SQLite。調査ごとの記録は原著者に、原表の照合、層と努力量の整理、解析用の結合はこのプロジェクトに由来する。2026年12月7日版。[DB本体](./batter_vertical_db_v2.sqlite)

[広域マクロ解析用の第3版](./macro_v3/README.md) で、全球分布・年代付き系統1,141種、採餌戦略1,035種と、6地域の衛星植生を追加した。[広域の形質・森林比較と現地での順位変化](./macro_v3/RESULTS_JA.md)

## 何を数えられるか

| 用途 | 入り口 | v2の収録範囲 |
|---|---|---|
| 同じ方法・条件で上下層を比較する | `layer_ecology` | 24森林、27森林×方法×条件、594種×パネル行。上下とも計数値があるのは592行。捕獲17森林、録音9森林で森林は一部重なる。 |
| 捕獲の元の高さ帯を比較する | `capture_strata` | 捕獲のみ。同じパネルは一つの層区分で返す。3層に戻せた2森林は28種、39森林×種、117森林×種×層行。残りの捕獲パネルは二層で返す。 |
| 形質・採餌戦略の出典を確認する | `traits_long`, `traits_primary`, `foraging_strategy` | 出典別の形質5,807件、採用値5,403件。複数資料間で差が大きい42件は `trait_conflicts` に保存。採餌層と餌の3区分がそろう154種のうち153種に正の層別記録がある。採餌層コードと食性はCOMBINEの種別形質。分類の分割元の情報を使う3種には `split_source=1` が付く。 |
| 林内構造を付ける | `site_vegetation`, `gedi_profile_band` | GEDIの上下植生指数は14/24森林。録音9森林の照合状態と、照合できた5森林の0–80 mの5 m帯×16段階を保存。 |
| 系統を帰無モデルに使う | `phylo_bm_covariance`, `phylo_draw_archive`, `phylo_pairs` | 126種版と123種版各20回分の年代推定を収録。共分散は各樹の最大分岐年代で規格化してから平均し、種名順の上三角と対角を保持。2樹集合は別々に選んで使う。 |
| 観測種と参照形質だけの種名を区別する | `taxon_scope` | 1,194種名ラベルのうち焦点台帳255、上下層の台帳194、正の記録193。焦点台帳の残り61種と、形質資料だけにある追加939ラベルを識別できる。元の分類名・複合種名と対応表は保存。 |

上下がともに0の *Peropteryx trinitatis* はAmanaの録音台帳に載る。調査中の正の検出が必要な比較では `has_positive_layer_record=1` を使う。Pinkaitiの2行は上下とも欠測で `counts_missing=1`。捕獲と録音は取得方法が異なり、録音の記録単位も調査により通過数や検出時間などが異なる。

## 高さをどう扱ったか

| 森林 | 報告された網の高さ帯 | 各層の捕獲努力 | 種数 | 3層合計の捕獲数 |
|---|---|---:|---:|---:|
| Paranapiacaba | 0–3、4–7、8–12 m | 6,300 m²·h | 14 | 117 |
| SaltoMorato | 0–3、4–8、8 mから上限未報告 | 52,020 m²·h | 25 | 1,200 |

v1の `multistratum_counts` で帯の上下限を記した36行は、二層の29行と三層の7行（2森林・5種）からなる。v2では固定版の3D SDMの観測台帳から三層の調査を特定し、該当する全種の各層の数をリポジトリ内の原著転記表の行と照合した。例えばParanapiacabaの *Anoura geoffroyi* は下0・中3・上0で、v1の同森林の上下層表には現れない。SaltoMoratoの上限はNULL。網の高さ帯は捕獲装置の配置を表す。

`capture_strata` では、二層と三層の重複をパネル単位で除く。`layer_counts` は従来の上下比較を再現する表で、両者を足すと同じ調査が重なる。既存二層表の `effort_ratio` は上層努力÷下層努力。二層の `relative_effort` は下層を1とする倍率、三層の `effort_m2_hour` は各高さ帯に投入した総網面積×時間。後者は種ごとに同一値を表示するため、種をまたいで加算しない。二層記録のうち、元の高さ帯を種と条件まで照合できた29行に限り上下限を収録した。

森林の植生指数は12 km格子内のPAVD（植生の面積密度）の上下の偏り。録音5森林のうちAmanaとBDFFPでは既登録値が一致し、Aargau、Bavarian、Nouraguesの3森林で指数が加わる。座標粒度や照合不能理由は `acoustic_gedi_profile` に保存した。植生の各5 m帯は格子内の植生を記述する。各個体の飛翔高度、同じ夜の餌の高度、群集の占有確率はこの表から直接は得られない。

## マクロ解析用の取り出し例

翼縦横比、ピーク周波数、体重、採餌戦略、126種樹、森林構造をすべて使える正の観測は、両方法を合わせて244種×パネル行、55種、14森林。これは結合可能な観測の範囲で、各種対が14森林で反復されたことを意味しない。解析時には調査方法と森林×条件を保持する。

```sql
SELECT count(*) AS panel_species, count(DISTINCT species) AS species,
       count(DISTINCT forest) AS forests
FROM layer_ecology
WHERE records > 0 AND body_mass > 0 AND aspect_ratio > 0 AND peak_frequency > 0
  AND foraging_stratum IS NOT NULL AND in_tree_126 = 1 AND gedi12km_profile IS NOT NULL;

SELECT forest, species, stratum, count, height_lo_m, height_hi_m, effort_m2_hour
FROM capture_strata
WHERE forest = 'Paranapiacaba' AND species = 'anoura_geoffroyi'
ORDER BY height_lo_m;
```

`traits_long` の単位・出典ID、`native_capture_strata` の引用・原表行、`sources` のコミット・パス・SHA-256から各値を追跡できる。音響の周波数・持続時間・帯域幅は種の形質で、当該森林の録音から新たに抽出した値ではない。`species` の集約列、`sites` の旧指数、`panels` の集計と `qa`、`todo` はv1作成時点の値。v2の更新を使う際は上記のビューを選ぶ。

## 再構築と検証

DB本体はSQLiteで単独で開ける。再構築にはPythonとNumPy、固定入力を含むGit履歴を使う。ビルド時にはv1全13表の全列を照合し、追加CSVのSHA-256、原表行ごとの捕獲数、森林構造指数、系統の原配列を検算する。元の調査を増やす操作は行っていない。

```sh
git fetch origin analysis/wing-call-forest-transfer-20261201 analysis/integrated-3d-sdm-observation-ledger-20261205 analysis/voice-vegetation-validation-20261206 analysis/el-vertical-niche-turnover-20261206
python prospective/batter_vertical_db/build_db.py --output check-v2.sqlite
python prospective/batter_vertical_db/verify_db.py check-v2.sqlite
```

v2から、同じ採餌戦略の種対についてPR #104の全160件の森林別比較を再計算した。照合対象は種対・森林・方法、条件数、両種の相対上層利用率とその差。最大差は0.000000005パーセントポイント未満だった。系統共分散はPR #104の計算式を採用し、各樹集合の対角を含む15,627値を収録した。DBの整合性検査と外部キー照合は合格。SQLiteへ追加・更新する接続では `PRAGMA foreign_keys=ON` で外部キー制約を有効にする。

[構築スクリプト](./build_db.py) · [追加テーブルと解析ビュー](./schema.sql) · [独立検算](./verify_db.py) · [PR #104の種対比較](../el_vertical_niche_turnover/same_strategy_forest/)

[DB第2版を用いた同一採餌戦略の種対・森林構造・二層SDMの検証](../el_vertical_niche_turnover/dbv2_forest_structure/README.md)
