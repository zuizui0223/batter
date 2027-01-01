# コウモリ鉛直利用の種名照合と森林間比較
作業用スナップショット。このディレクトリで Python 3.12 と requirements.txt の依存関係を用いて OPENBLAS_NUM_THREADS=1 python run.py を実行。第三者資料の再利用条件は下記参照。元のDBは変更しない。

## 入力と更新
- analysis.csv は前版 BatVertical_Expansion の解析入力。layer_records.csv.gz、traits.csv.gz、trait_basis.csv.gz は zuizui0223/batter の database/tables 由来。原表には同じ調査の別表現もあり、全行の合計は使わない。registry は前版の調査候補。35地点37調査を28群にまとめた current.csv が今回の採用表。森林の空間的独立性は未確定。
- philippines.csv は各 Table 1 から採録。Duco https://ircf.org/wp-content/uploads/2023/11/Journal-324-94-PB.pdf 、Polillo https://philjournalsci.dost.gov.ph/images/pdf/pjs_pdf/vol150no6B/characterization_of_echolocation_calls_from_insectivorous_bats_.pdf 、Bulacan https://philjournalsci.dost.gov.ph/images/pdf/pjs_pdf/vol150_S1_Phil_BiodiversityConservation/toward_a_Phil_bat_call_library_.pdf 。calls.csv は前版のカメルーン Grunwald 表4。出典は provenance.csv。完全一致する二名のみ。FmaxE/PF と持続時間を項目別に欠損時だけ採用。別産地や録音環境の異なる値を含み、同一個体測定ではない。updates は欠損補完と未登録種の追加を含む。traits_extended の historical only は参考値。解析では旧解析表の既知形質を優先して全地点で統一。gaps は一部資料の種名照合段階。努力量、ゼロ、観測精度を判定する前の上限であり調査間で合計しない。
- https://github.com/zuizui0223/batter/pull/184 由来の miller.csv、humboldt*、totals。原典は source184.md。夜別の全行を原表の66セルと照合。録音高の時期交絡のため除外。#186 の中手骨長は全指長に代入しない。
- https://doi.org/10.5061/dryad.cjsxksn6m の収録済み原表を再集計。E1のみの表を置換。8区画の各々で林内とギャップの記録数/検出器夜を上下別に等重み平均して上層割合を算出。中層を除き、5区画が採用。全体で1群。

## 解析
同一調査内で上下利用、翼指比、ピーク周波数、持続時間、体重の揃う5種以上。ratio は ln(III/V)、lower_call は −ln(kHz)、long_call は ln(ms)、mass は ln(g)。上層利用は調査固有の上層側比率。種ごとに調査法で異なる捕獲・検出確率は未補正。前版由来の n 空欄は既存の採用セットであり、一部は公表比率のみ。カリフォルニアは丸め値の区間中点。新規の件数判定は上下計5以上。
- summary の old は前版、current は既存の広い翼資料基準、core は level 4 除外。historic は歴史標本を許容。sparse は一部 A 資料とベラルーシで少数記録も追加、rank_only はさらに努力量不明の Tolima を共通努力比の仮定で追加。これらは感度分析。count_check は採用候補中で A 系の上下表と Yurubi の重複のない上下件数、両努力量がある種を再抽出し、ベラルーシも含め再計算。努力量には相対値、名目上の等努力を含む。paired_counts に上下件数、ベラルーシは layer_records の erasmy 参照。
- effects は調査ごとの Spearman 相関、cluster_effects は current の群別平均。調査群を等重みとし、同一種と同一群の重みをそれぞれ共有する指数乱数4999回で固定順位の重み付き相関を算出、中央95%を記載。joint は調査内標準化順位の同時回帰。min_delete/max_delete は1群除外時の範囲。run.py の集計自体は系統や検出過程を補正しない。系統を考慮した検定は末尾を参照。調査法間で対象種が異なるため手法の因果効果を示さない。

## 再実行
リポジトリ直下から以下を実行する。入力 analysis.csv は前回の採用表を固定したもので、原論文からの全工程の再抽出は含まない。生成される中間表や欠損一覧 gaps.csv はローカルで確認できる。

```sh
cd analysis/paired_vertical_20270101
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python run.py
OPENBLAS_NUM_THREADS=1 python phylo.py
```

主解析では28群中26群で翼指比との相関が正、Rio Itaya はゼロ、Apennines は負。平均順位相関は翼指比 +0.493、低周波 +0.107、持続時間 +0.118。件数からの再集計では21群で翼指比 +0.475。旧版から加わった群はベラルーシ。重点3地域の追加資料は主に形質照合・感度分析用。60独立森林の目標には未到達。

## 符号の検証
Rio Itaya の7種では順位差の二乗和が56で、Spearman の ρ = 1 − 6 × 56 / (7 × 48) = 0。以前の 2.78 × 10⁻¹⁷ は浮動小数点演算で生じた誤差。観測値では平均順位を2倍して中心化した整数の内積を使い、厳密にゼロの場合だけ補正する。再重み付けした標本の相関は変更しない。28群の符号内訳を再実行時に検証する。

## 第三者資料
- philippines.csv の Duco 行は © Renz Angelo Duco, Anna Pauline de Guia, Judeline Dimalibot, Phillip Alviola & Juan Carlos Gonzalez (2023), [Echolocation call characterization of insectivorous bats from caves and karst areas in southern Luzon Island, Philippines](https://www.threatenedtaxa.org/index.php/JoTT/article/view/8597), Table 1, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。個体数・コール数・最大エネルギー周波数・持続時間を抜粋し、列名と順序を変更した。
- Polillo・Bulacan の2報は上記の原典リンクを参照。表の再配布条件は未確認。Duco 論文のライセンスは他の原資料には適用されない。

## 系統を考慮した独立再解析
元レビューのコード・帰無分布・検定の片側両側指定が取得できなかったため、同じ効果量に対する検定を独立に実装した。既報のP値の完全再現ではない。下表は探索的な両側検定で多重比較補正なし。全体と部分集合で種と調査が重なる。

|対象|統計量|推定値|今回の近似P|レビュー提示P|
|---|---|---:|---:|---:|
|全体|翼指比の平均ρ|0.4930|0.000813|0.0001|
|全体|翼指比 − 低周波の平均ρ差|0.3858|0.01264|0.026|
|Bavarian・Nouragues 除外|同じ差|0.4287|0.01129|0.016|
|録音|同じ差|0.1246|0.39080|0.46|
|捕獲|同じ差|0.4959|0.01041|未提示|

林冠上を含む調査の除外は上記2群と定義した。結果は全体の対応差を支持する。録音だけの差は不確実で、調査法による効果差自体は検定していない。系統を考慮するのは帰無分布であり、推定値は元の順位相関と同じ。

### 再現方法と仮定
- phylo.py は current.csv の全93種を database/tables/relatedness.csv.gz に照合する。85種が直接一致、8種は #134 の full_tree_aliases.csv を利用。対応表は phylo_tips.csv。#134 と同様に190種全体の共有系統行列の最小固有値 −0.06668 を含む 1e−6 未満の固有値を 1e−6 に引き上げ、対角を1に戻してから93種を抽出。個別の系統樹間の不確実性は伝播していない。
- phylo_tests.csv の equal_null_p2 が主な両側近似P。各パネルの平均順位を中心化して標本標準偏差で割り、Helmert 対比で切片を除く。目的変数は上層利用順位。群を等重み、群内の調査を等重みとし、各パネルの内積を種数−1で割る。元表のρとの一致を自動確認する。
- 単一形質の帰無平均はゼロ。2形質の等しい対応を検定する場合、両形質の標準化順位の和に自由な共通係数を許す。順位差は順位和とパネルごとに直交する。残差、反復する種、系統をそれぞれ I、ZZᵀ、ZKZᵀ の分散成分とし、Z は対比変換した種の所属行列、K は共有系統行列。帰無モデルごとに REML 推定した V に対し、重み付き順位または順位差 a から aᵀy / √(aᵀVa) の標準正規近似を使う。分散推定の不確実性、検出率、空間相関は別途モデル化していない。録音の翼指比と低周波の差では系統分散の推定がゼロ境界に達した。
- bm_global_p2 は別の帰無仮説の感度分析。系統共分散 K の下で種ごとに1つの正規乱数値を共有し、同一種は全パネルで同じ値を用いる。固定した組成内で順位を毎回付け直し、99,999反復、seed 199、観測を含めて両側確率を計算。全体の翼指比 P=0.00403、翼指比と低周波の差 P=0.12442。両形質がともに無関係という仮定では後者は有意でなく、差の解釈はモデルに依存する。末尾 upper の列は参考の上側片側確率。
