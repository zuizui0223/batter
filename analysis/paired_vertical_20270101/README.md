# コウモリ鉛直利用の種名照合と森林間比較
作業用スナップショット。このディレクトリで Python 3.12 と requirements.txt の依存関係を用いて OPENBLAS_NUM_THREADS=1 python run.py を実行。公開再配布前に各原資料の利用条件を確認。元のDBは変更しない。

## 入力と更新
- analysis.csv は前版 BatVertical_Expansion の解析入力。layer_records.csv.gz、traits.csv.gz、trait_basis.csv.gz は zuizui0223/batter の database/tables 由来。原表には同じ調査の別表現もあり、全行の合計は使わない。registry は前版の調査候補。35地点37調査を28群にまとめた current.csv が今回の採用表。森林の空間的独立性は未確定。
- philippines.csv は各 Table 1 から採録。Duco https://ircf.org/wp-content/uploads/2023/11/Journal-324-94-PB.pdf 、Polillo https://philjournalsci.dost.gov.ph/images/pdf/pjs_pdf/vol150no6B/characterization_of_echolocation_calls_from_insectivorous_bats_.pdf 、Bulacan https://philjournalsci.dost.gov.ph/images/pdf/pjs_pdf/vol150_S1_Phil_BiodiversityConservation/toward_a_Phil_bat_call_library_.pdf 。calls.csv は前版のカメルーン Grunwald 表4。出典は provenance.csv。完全一致する二名のみ。FmaxE/PF と持続時間を項目別に欠損時だけ採用。別産地や録音環境の異なる値を含み、同一個体測定ではない。updates は欠損補完と未登録種の追加を含む。traits_extended の historical only は参考値。解析では旧解析表の既知形質を優先して全地点で統一。gaps は一部資料の種名照合段階。努力量、ゼロ、観測精度を判定する前の上限であり調査間で合計しない。
- https://github.com/zuizui0223/batter/pull/184 由来の miller.csv、humboldt*、totals。原典は source184.md。夜別の全行を原表の66セルと照合。録音高の時期交絡のため除外。#186 の中手骨長は全指長に代入しない。
- https://doi.org/10.5061/dryad.cjsxksn6m の収録済み原表を再集計。E1のみの表を置換。8区画の各々で林内とギャップの記録数/検出器夜を上下別に等重み平均して上層割合を算出。中層を除き、5区画が採用。全体で1群。

## 解析
同一調査内で上下利用、翼指比、ピーク周波数、持続時間、体重の揃う5種以上。ratio は ln(III/V)、lower_call は −ln(kHz)、long_call は ln(ms)、mass は ln(g)。上層利用は調査固有の上層側比率。種ごとに調査法で異なる捕獲・検出確率は未補正。前版由来の n 空欄は既存の採用セットであり、一部は公表比率のみ。カリフォルニアは丸め値の区間中点。新規の件数判定は上下計5以上。
- summary の old は前版、current は既存の広い翼資料基準、core は level 4 除外。historic は歴史標本を許容。sparse は一部 A 資料とベラルーシで少数記録も追加、rank_only はさらに努力量不明の Tolima を共通努力比の仮定で追加。これらは感度分析。count_check は採用候補中で A 系の上下表と Yurubi の重複のない上下件数、両努力量がある種を再抽出し、ベラルーシも含め再計算。努力量には相対値、名目上の等努力を含む。paired_counts に上下件数、ベラルーシは layer_records の erasmy 参照。
- effects は調査ごとの Spearman 相関、cluster_effects は current の群別平均。調査群を等重みとし、同一種と同一群の重みをそれぞれ共有する指数乱数4999回で固定順位の重み付き相関を算出、中央95%を記載。joint は調査内標準化順位の同時回帰。min_delete/max_delete は1群除外時の範囲。系統や検出過程の補正は含まない。調査法間で対象種が異なるため手法の因果効果を示さない。

## 再実行
リポジトリ直下から以下を実行する。入力 analysis.csv は前回の採用表を固定したもので、原論文からの全工程の再抽出は含まない。生成される中間表や欠損一覧 gaps.csv はローカルで確認できる。

```sh
cd analysis/paired_vertical_20270101
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python run.py
```

主解析では28群中27群で翼指比との相関が正。平均順位相関は翼指比 +0.493、低周波 +0.107、持続時間 +0.118。件数からの再集計では21群で翼指比 +0.475。旧版から加わった群はベラルーシ。重点3地域の追加資料は主に形質照合・感度分析用。60独立森林の目標には未到達。
