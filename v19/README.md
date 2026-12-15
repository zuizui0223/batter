# BatVerticalDB v19 形質予測が外れる条件
2026-12-16 JST。既存の捕獲予測を使う探索的な事後解析。batter 29d5ae5a のv15・v16、v18と同一の森林＋評価パネル全属除外。73種×パネルの記録（19分類キー、13パネル、11森林）。各行は上下合計5捕獲以上。上層捕獲割合の差はパーセントポイントで表す。森林内パネル等重み、森林等重み。

## 再現
同梱した入力4表を使う。Python、numpy、pandas 2.2以上、scipy。v19内で次を順番に実行。prepare.py はリポから入力を再作成する場合のみ必要。
```
export OPENBLAS_NUM_THREADS=1
python test.py
python stress.py
python paircheck.py
python gaps.py
python deletion.py
```

## 種ごとの絶対誤差と共存種
前腕長、2指骨長比、AR、ピーク周波数の対数を評価19分類キーの種間SDで割った5次元の二乗平均平方根距離。標準化は事後の記述用。対象は同一パネルの適格種のみで全群集ではない。種・パネル固定効果、log捕獲数、v16の学習種への最近接距離（食性を含む6変数）を調整した重み付き回帰。最近接距離が0.1短いと絶対誤差は4.37ポイント大きい。調整後の距離SDは0.068。2森林または2種の行を同時に除く全組合せで方向は維持（距離は固定）。各種10以上に制限した回帰でも近隣種は元の構成を維持。種の形質ベクトルを一括で入れ替えた1万回の参照では、調整後の部分相関−0.276と同等以上の絶対値が22.5%。予測・共変量を固定した参照で正式な有意性検定には使えない。PFを距離から除くと傾きが反転。食性モデルでも負で、形質モデル固有の失敗とは特定できない。slopes.csvのcorrected_sqは独立二項を仮定した補助指標。

## 種対の差の過小評価
各パネルの距離中央値未満と超過で比較し、中央値一致を除外。2種のみのパネルは比較不能。v18では観測同率を除いたため同じ204対という件数でも内訳が異なる。paircheck.csvの順位正答率のみ観測同率を先に除く。絶対的な種間差の大きさと順位の正否は別の指標。基準努力量6/7で近い対の順位正答率56.9%、遠い対68.7%、差の記述的95%区間−48.7〜26.6ポイント。
各行の予測平均を固定し、実際の合計捕獲数で1万回発生。同一行を含む対は同じ乱数結果を共有。過分散rhoは0とv13 TD全体推定の下限・平均・上限を丸めた0.092、0.144、0.209。正のときはk=1/rho−1、Beta(pk,(1−p)k)から確率を取り二項生成。共有ランダム効果やパラメータの事後不確実性を含まない感度分析。過分散は生態的変異も含み得る。gaps.csvのadjustedは観測絶対差−発生した絶対差の期待値。contrastは近い対−遠い対、loとhiは森林復元抽出5万回の記述的95%区間。simloとsimhiは発生した生の近遠差の中央95%。deletion.pyはベータ二項確率の総和で別計算し、1種除外ごとに中央値と集計対象を再計算する。
5捕獲以上では10森林12パネル204対。近い対と遠い対で観測差28.66と29.81、予測差10.59と23.86。rho=.144で補正後の近遠差+5.98［−1.24,13.38］。Artibeus planirostris 除外で−1.89。10捕獲以上では対象と距離中央値が変わり、6森林8パネル58対。観測32.15と20.37、予測9.04と14.53。補正後の近遠差+13.24［7.67,18.42］。各森林で正。1種ずつ除くと+3.90〜17.13。高過分散条件では生の近遠差は発生範囲内。閾値変更は独立な再現ではなく、捕獲数だけの効果は識別できない。

## 森林と餌
context.csv は森林平均絶対誤差との順位相関。樹冠高8森林で−0.405（全順列両側0.327）。GEDIの0–10m割合は7森林で−0.214、植生重心は0。局所の網位置と同時期の実測ではない。森林平均最近接距離との相関は−0.091。森林間と同一パネル内を区別する。既存のRESOURCE_AMOUNT_POSITIONとFLOODPLAIN_RESPONSE_MECHANISMの資料では同時期・同一地点の層別餌量を揃えられず、餌による説明は未検証。競争や棲み分けの証明には使えない。

## Manuscript note
Trait-based predictions compressed differences in upper-stratum capture fractions among phenotypically similar species. Across ten forests, the contrast in underestimation between close and distant pairs was sensitive to overdispersion and to the inclusion of Artibeus planirostris. A subset requiring ten captures per species showed a positive contrast in all six evaluable forests. This exploratory result warrants independent testing with concurrent measurements of resources and detection effort.
