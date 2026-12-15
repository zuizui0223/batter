# BatVerticalDB v17　原稿統合用メモ・探索的比較
2026-12-16 JST。batter 29d5ae5a0aaf43a98accf510606bc13e6da1a2a6 に展開し、リポのルートから python v17/check.py を実行。NumPy、pandas、SciPyが必要。v1.1.0（59d7d777）への提案。v0.13の「森の中は骨、上は声」はユーザー要約に基づく仮説として扱う。

## 中心の問い
別の森林で、学習に含まれない属の上下層の記録比率を、形質からどこまで予測できるか。捕獲・録音を別々に示す。どちらも上下層を含む。録音高と林冠面の対応や周波数依存の検出率を識別できず、空間的な役割分担や連続飛行高度の推定には踏み込めない。

## 捕獲
v15の保存済み森林別予測スコアを森林内で対応づけた。元の109組から森林と評価パネル全属を除いた検証に使える73組・11森林が対象。森林等重み、森林の復元抽出5万回の百分位区間（記述的、学習集合の重複あり）。元の区間算出法と区別する。基準努力量比6/7で食性＋全形質は食性モデルより対数スコア+0.162（9/11で改善）、MAEは6.38ポイント減少。翼形態・サイズ4変数とPF単独を同じ植物食割合調整下で直接比較すると、翼側の対数スコア差+0.022［−0.237, +0.258］、MAE減少1.02［−4.01, +6.28］ポイント。他の努力量比でも優劣は不明。v16の形質距離との相関は事後診断として記載する。

## 録音
field_inventory.csvで上下合計5以上、正の努力量比の78組からJDF29と照合。15組7種5属3森林。全種植物食0。評価森林と評価属を外すと学習は最大1森林3種2属。v09の条件（評価2種以上、学習5森林8種5属以上）を満たす分割なし。
別の探索ではtraits.csvの体重・AR・PFがそろう39組9森林を候補とした。植物食0で食性差は検証不能。上と同じ分割条件で評価6森林27組。学習種別に対数形質を標準化し、種×森林等重みで上層記録割合をリッジ付き分数ロジットで予測。切片は罰則なし、log(上層/下層努力量)をoffsetとした。公称努力量を含む。森林内で平均した y log(p)+(1−y) log(1−p) を森林等重みで集計。v15の系統階層・ベータ二項モデルとは異なり、スコアの絶対値は手法間で比較できない。
体重＋ARへのPF追加で罰則0.1、1、10の順に平均差−0.090、−0.066、−0.020。改善はいずれも2/6森林。Nouraguesを学習候補から除いても同方向。録音のPF優位は示せず、音声全般の無効性は判断できない。今後は追加の独立森林で指骨長、前腕長、AR、PF、上下の実稼働時間と測定高を照合する。植物食が一定なら共通の切片基準として別途設計する。

## Manuscript wording
Across 11 evaluable landscapes, traits jointly improved predictions of upper-stratum capture fractions for held-out genera beyond plant diet alone. Direct comparisons did not resolve an advantage of wing morphology and size over peak frequency. Only three acoustic landscapes had matching traits, precluding equivalent validation. In a reduced exploratory analysis, adding peak frequency to mass and aspect ratio improved predictions in two of six acoustic landscapes.

## 証拠管理
227件の既存TSVは原稿付属文書のSHA256と一致。独立な発見数とは扱わない。属96.6%と外部地図AUC 0.86は元の分母・検証集合を特定できるまで保留。DSEL9の食性組成比較は鉛直方向の独立検証に数えない。
