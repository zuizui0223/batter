# 欧州で見つかったR50の4種対を北方で検証

2026年11月29日。欧州の発見資料で *Plecotus auritus* よりR50の応答が高かった4種について、元資料と提供元・約200 kmブロックがともに重ならない北緯51.6度以北の森林記録を調べた。**3組で比較でき、欧州と同じ正方向の種間差を北方で支持した組は0。** 最も資料の厚い *Myotis daubentonii* では、同じモデルで推定した種間差が欧州から北方へ0.358低下した。北方だけで負の応答が確立したとまではいえない。

## 種対別の結果

各行は「相手種 − *P. auritus*」。傾きはR50が0.1増えたときの、対応する2種の記録割当て対数オッズの変化の差。R50は1 kmセルの植生反射高RH50の平均をRH98の平均で割った地図値。スコア増分は欧州で学習した14種モデルを北方の当該種対に固定適用したときの、R50ありモデルからR50なしモデルを引いた1比較当たりの対数スコア（nats）。大きいほど予測が良い。

| 相手種 | 発見時の傾き差・14種¹ | 共通10種モデル・欧州² | 共通10種モデル・北方² | 北方の直接比較数 | 約200 kmブロック／提供元³ | 北方のスコア増分 |
|---|---:|---:|---:|---:|---:|---:|
| *M. daubentonii* | +0.2348 | +0.2257 | −0.1326 | 3,580 | 28／12 | −0.01313 |
| *M. nattereri* | +0.2098 | +0.2021 | −0.0091 | 1,288 | 14／4 | +0.00210 |
| *N. leisleri* | +0.1939 | +0.2484 | −0.0195 | 58 | 3／1 | −0.02575 |
| *R. ferrumequinum* | +0.3084 | 対象外 | 対象外 | 0 | 0／0 | — |

¹ 元の欧州モデルは気候、土地被覆、地形、森林型、GEDIの高さ・植生量・被覆およびPAVD下層割合を調整。4組は発見地域で選定した。² 2地域を同じ条件で比較できるよう、両方に現れる10種、気候6変数、土地被覆5変数、RH98、R50、旧地域のばらつきによる尺度化、ridge係数0.1に揃えた。地域別に再推定したため、この列は予測スコアではない。³ 当該2種を直接比較した数。傾きの推定には他種との比較も寄与する。元地域25,849比較・39ブロック・36提供元、北方47,741比較・28ブロック・15提供元。

## 地域差と不確実性

- *M. daubentonii* の地域差（北方 − 元地域）は−0.3584。3種対に対する同時95%帯は空間ブロック再抽出で [−0.6489, −0.0678]、提供元再抽出で [−0.6276, −0.0891]。北方の傾き差単独の同時帯は [−0.3362, +0.0710] と [−0.2533, −0.0119]。希少種を含む全種の出現を求めず、2組の *Myotis* 対比を評価する感度分析では北方の提供元帯もゼロを含む [−0.2779, +0.0127]。欧州からの低下と、北方だけにおける負方向の確実性は異なる。
- *M. nattereri* の地域差は−0.2112。3種対同時帯は空間 [−0.4204, −0.0020]、提供元 [−0.4241, +0.0017]。2組の *Myotis* に絞る感度分析では両方式で上限が負になる。北方で推定した傾き差は−0.0091で、直接予測スコアの増分 +0.00210 のブロック再抽出区間は [−0.01327, +0.02018]。
- *N. leisleri* の地域差は−0.2679。北方の共通10種に限ると、この種が関わる293比較はすべて1提供元。北方の15種全体に広げれば424比較・2提供元だが、指定した2種の直接比較は1提供元に限られる。3対比のブロック帯・提供元帯はこの種を含む再抽出だけで算出される。他の提供元への一般化を評価できない。*R. ferrumequinum* は広い北方森林範囲では1セルにあるが、独立条件を満たす記録は0。
- 各地域・各抽出単位で999回復元抽出。10種すべてが連結する回は欧州の空間999、提供元986、北方の空間933、提供元669。地域差では独立に発生させた地域別推定値の経験分布を組み合わせ、推定値を中心とする標準化最大絶対偏差から同時帯を算出した。地域差は追加の探索的対比で、発見地域で4組を選んだ効果は補正していない。2組の *Myotis* に関する感度分析では、両種と *P. auritus* が同じ連結成分に残ることを求めた。欠落種の対比は出力しない。
- 欧州で学習した14種モデルについて、既報の北方47,741比較の2つのスコアを最大誤差1.2×10⁻¹⁶以内で再現。*M. daubentonii* では北方の提供元を1件ずつ除いた全12通りでR50追加のスコア差が負（−0.01807〜−0.00857）。空間ブロックでの条件付き95%区間は [−0.02579, −0.00029]、改善は8/28ブロック。R50ありモデルの他の係数を固定してR50項だけを有効にしたスコア差は−0.01629、条件付き95%区間 [−0.03205, +0.00071]。スコアの区間は種対ごとの記述値で、4組の同時帯ではない。

## 記録地点の単純比較と外挿

提供元・年・約200 kmブロックを揃え、該当2種の別地点の組を上限なしで数えた。相手種の地点の方が *P. auritus* の地点より高いR50を示す割合は、*M. daubentonii* で欧州43.1%・北方42.2%、*M. nattereri* で66.0%・49.6%、*N. leisleri* で51.6%・40.4%。比較数は北方で順に8,091、2,406、58。*M. daubentonii* の調整前の順位はすでに欧州でも50%を下回る。「北方で生息地選好が逆転した」という解釈はこの比較から導けない。

北方10種の比較端点1,535セルでは、R50の数値はすべて元地域の対応する範囲に収まったが、98セルは少なくとも一つの基準環境変数で元地域の範囲外だった。北方のR50は構造地図モデルの学習緯度外の推定値。測定GEDI下層PAVD・地形・森林型に対応する同じ調整値はそろわない。地理、観測プロトコル、構造地図の精度の寄与は分離できない。観測対象は記録された2種の地点割当てで、絶対生息確率、飛行高度、検出確率の推定ではない。北方資料を用いた全体予測はこの追試以前に報告済み。4組の種対別判定は今回追加。

## 再現

From the parent directory of north/, run:

```bash
python eu/prepare_inputs.py
python north/input/prepare.py
OPENBLAS_NUM_THREADS=1 python north/input/source_audit.py
OPENBLAS_NUM_THREADS=1 python north/transport/score.py
OPENBLAS_NUM_THREADS=1 python north/fit/network.py --draws 999
OPENBLAS_NUM_THREADS=1 python north/fit/support_sensitivity.py
OPENBLAS_NUM_THREADS=1 python north/fit/validate.py
OPENBLAS_NUM_THREADS=1 python north/regions/differences.py
OPENBLAS_NUM_THREADS=1 python north/audit/direct_ranks.py
```

To recompute the regional differences from the saved fits without raw data, extract `north/fit/result/cluster_draws.zip` into `north/fit/result/`, then run `north/regions/differences.py`. The frozen data sources, artifact checksums and exact repository objects appear in `north/input/input_manifest.json`. Reproducing the first stage requires saved archives or continued access to the GitHub Actions artifacts. The snapshot is GBIF download DOI 10.15468/dl.8yrbe7, for records dated 2019-04-17 through 2023-03-16. Only scripts and derived aggregates are included here.
