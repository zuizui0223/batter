# 相対指長と翼形状・飛行機能

前版32種に対する探索解析。第5指／前腕長の小さい種ではARが高く、体重に比べて翼面荷重が高い。比率に共通するサイズの影響や測定資料の異質性は残る。翼端形状や飛行行動を指長だけから推定する根拠は乏しい。

## 測定資料

- [RioDoce Table 2](https://www.researchgate.net/publication/266143075_Phyllostomid_bat_wings_from_Atlantic_Forest_bat_ensembles_an_ecomorphological_study) から対象4種の翼端形状指数TSIと個体数を転記。
- [Atlantic Tables 2–3](https://www.scielo.br/j/paz/a/tjyzdTSFm44yLBWfFzvXNsy/?format=html&lang=en) から対象5種のTSI、初期加速度IFA（m/s²）、各個体数を転記。IFAは静止から10 mの測定で旋回半径や最低速度とは異なる。種ごとの加速度測定は1〜31個体。2研究で重複するCarollia perspicillataのTSIは1.4と3.60、Sturnira liliumは1.1と2.65。値を合算せず各研究内でSpearman相関と全順列両側p値を計算。系統補正なし。データは異なる標本の種平均を種名で対応させたもの。
- [障害物試験](https://doi.org/10.1017/S0952836901001005) は翼の反りと体サイズを扱う。今回の種別回帰の入力には使っていない。

## 方法と結果

前版と同じ凍結DBと20樹の平均共分散。Fは前腕長、R5は第5指／前腕長、Sは第3指／第5指、D45は第4指／第5指、AはAR、Mは体重、Wは翼面荷重。対数変換し種別に標準化。Wはfunctionalを優先し欠測をConennaで補った。lambda.csv は系統共分散と単位行列をλと1−λで混合しREML推定。近似p値はλを固定扱い。models.csv ではλ=1、0.5、0、Molossus除外、functionalの翼面荷重のみでも検討。探索的で多重比較未補正。

体重調整後のR5とWはβ=−0.494（24種、推定λ=0.972、p=0.012）。AR追加後は−0.194（p=0.376）。同じく体重とARを調整したSとWは+0.357（p=0.049）だが、λ=0.5では+0.260（p=0.116）、単一資料16種かつλ=1では+0.170（p=0.329）。資料と系統仮定への依存がある。

上層割合のパネル内相対順位について24種16森林129行に絞り、パネル切片を除き独立種差と系統種差を調整した。前腕長とARを含むモデルでSの係数は+0.246、W追加後+0.262、さらにM追加後+0.265。最後のWは−0.008（p=0.946）。翼面荷重調整による減衰は見られず、因果媒介の検定ではない。前版の32種でFとSを同時に入れたSの係数は+0.24976。

## 再現

Python 3.11以上、NumPy、SciPy、pandas。python verify.py で7表を再生成して照合。external.csv は転記値、results/overlap.csv は対応表、external_tests.csv は相関と1種除外範囲。ages.npz は前版と同一。系統と森林別順位の詳細は前版参照。
