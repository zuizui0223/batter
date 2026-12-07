# v4 追加診断（2026-12-07、探索的・未統合）
基準 commit 0de5d998f25408039b4de10434d4e8e4d3a4d38b。v4 SQLiteそのものは今回再構築していない。固定公開計数表から別実装で計算。主ブランチとPR #104を変更しない。

## 入力と検算
- reversal_v4/results/forest_rank_inputs.csv, Git blob 060c777d41d29513e6c17a541d49eeda6afedb6c: 176対×森林行、47対、18森林、127独立キー（種×調査条件、独立個体数ではない）。同一行を全種対で共有。
- Fisherの両方向確率を対数階乗による超幾何分布総和で別計算。元CSVとの差は最大1.27e-9。森林数補正とHolm補正後4録音対（すべてPeropteryx kappleri）、捕獲0対を再現。
- sdm_profile_scale/site_profiles.csv, Git blob 9ab6464b0bbaf9e6b20b734037cec374222500b9。

## 有限記録帰無（実行済み）
種別切片 a と同じ戦略×方法×調査条件の共通切片 b を用いる。logit(p)=a_species+b_panel+log(E_high/E_low)。両係数のL2 penalty 0.5、座標Newton更新と連結成分内の切片中心化、更新量1e-9で停止（full5 63 sweeps）。同じ戦略の種順位は全森林で固定。観測と同じnを保持して各種×調査条件のhighを5000回生成、各対で共有。rho=0は二項、rho>0はベータ二項(alpha=p(1-rho)/rho, beta=(1-p)(1-rho)/rho)。CDFを計算して逆変換サンプリング。LCG seed 20261207, a=1664525, c=1013904223, modulus 2^32, (state+.5)/2^32。上層割合=(h+.5)/(h+.5+(n-h+.5)*effort_ratio)。符号逆転、両側5pp超逆転、対ごとのmax-minの中央値を採点。p=(1+null>=obsの回数)/5001。検定後の感度分析であり、多重性補正した独立確認ではない。rhoは実測値でなく仮定。同一種・調査条件内の過分散を近似するだけで、種特異的な森林間検出変動を識別しない。
   
| 固定済みfull5行の部分集合 | 方法 | 観測逆転/全対 | rho=0帰無中央値 | rho=0 p | rho=.05 p |
|---|---|---:|---:|---:|---:|
| full5 | capture |22/30|13|.00039992|.01419716|
| min10 |capture|11/14|5|.00139972|.04979004|
| clean5 |capture|14/18|9|.00659868|.05838832|
| clean10 |capture|6/9|3|.03079384|.26114777|
| full5 |acoustic|6/17|3|.04279144|.84483103|
| min10 |acoustic|2/11|2|.57248550|.98660268|
| clean5 |acoustic|0/2|1|1|1|
| clean10 |acoustic|0/1|1|1|1|

full5 capture: rho=0 reverse 95% [9,18], 5pp 18 vs median9, p=.00119976; span 48.90548 vs median30.53694 [22.19164,39.71954], p=.00019996. rho=.01 reverse p=.0009998; rho=.10 p=.05458908. Span rho=.05 p=.10037992, rho=.10 p=.50229954. Full5 acoustic reverse rho=.01 p=.42791442. Clean excludes v4 FLAGS and Michuy2012 floodplain; sensitivity uses selected full5 rows rather than reselecting alternate panels. Fit same sample and simulate: plug-in diagnostic, not a prospective independent test.

## v4 2森林同時保留（実行済み）
12 km PAVD 16帯から葉群重心を計算し、v4計数表と結合。評価2森林を全種について学習から除外、残り森林のみで重心の標準化。各種に学習森林2以上を要求。3森林以上の反復対、各種n>=5または10。観測は種×条件を重複計上せず、重み min(n,30)、観測h/n、努力offset。種切片penalty .5、共通傾き1、種×重心傾き4、座標Newton。地図の水平適性は再適合していない。従って条件付き二層配分モデルの新規診断であり、全71種立体SDMのv4再実行ではない。全森林内の評価対象を取得せずfull5エクスポートに限定。録音は両種に学習森林2以上の条件を満たす反復比較なし。

| n | model | pairs | forests | transitions | observed switches | predicted switches | correct orientation | incorrect | gap MAE pp | signed MAE pp |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|5|static|20|10|194|53|0|0|0|19.57486|28.61291|
|5|common|20|10|194|53|0|0|0|19.84587|28.68131|
|5|species x centroid|20|10|194|53|13|2|11|21.42568|30.08871|
|10|static|9|10|79|20|0|0|0|19.83828|32.87643|
|10|common|9|10|79|20|0|0|0|19.80094|32.76920|
|10|species x centroid|9|10|79|20|2|0|2|21.48893|36.13231|

MAEは種対内の平均をさらに種対等重み平均。森林と種対が重なるので194を独立反復と数えない。5pp閾値両方向で逆転、正解は両地点の符号も一致。既存の系統・体重・翼・声＋16帯モデル（v2）の結果とは別の簡易診断。v2 11対100比較で局所モデルの幅変化MAE14.54→13.79、逆転23中正解1、偽陽性3。v4簡易診断は新規全形質SDMの代わりにはならない。

## 追加データ候補（隔離）
Catuaba Experimental Farm, Acre, Brazil, 10°04'53"S, 67°37'19"W, 2014-05 to 2015-01, 4 plots x 2 occasions, 8 nights. Silva, Silveira & Verde (2020), CC BY 4.0, DOI 10.3897/neotropical.15.e47641, Table 1 p112. https://ppbio.inpa.gov.br/sites/default/files/Silva_R_C_et_al_2020_Neotropical_Biology_and_Conservation.pdf
Table 1 extracted as catuaba_table1_staged.csv: 25 taxon labels, 143 low + 54 high =197. Carollia spp. (119 records) is pooled at genus; Dermanura cf. glauca uncertain. Neither assigned to a species. Methods 8 ground and 2 elevated nets, 12x3 m, 6 h/night; nominal low 13824, high 3456 m2 h. Table's effort cells: 13824 and 3456 but total 22464. Text reports 8640 high and 13824 low. Therefore high effort conflict (3456 vs 8640), and four plots pooled in species table. PDF text retrieved, screenshot attempt failed. Existing V4 full source ledger has not been exhaustively checked for duplicate Catuaba campaign. Staged only, not a newly verified independent forest in production database. No rank analysis after adding this candidate. Bamia Guyana DOI 10.1007/s12595-024-00539-z abstract reports 312 captures but full species-by-layer effort table not obtained.

## Decision
Across the eligible capture assemblage, observed rank turnover exceeds a fixed-order independent-count null, including nominal clean and min10 subsets. Support weakens under overdispersion. Specific pair-level adjusted capture evidence remains absent; acoustic evidence is sensitive to dependence. Neither present SDM predicts turnover reliably. Central hypothesis: relative vertical-use differences carry lineage-level persistence but observation-level turnover remains partly context dependent; actual ecological reversals, vegetation causality, competition, speciation and resource pathways are not demonstrated. No main-branch merge, no independent geographic replication claimed. Executed JS diagnostics in conversation; standalone script not yet committed.
