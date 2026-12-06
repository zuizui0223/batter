# MR12 — 地域固有の候補集合と、共通候補内の固定種による記録食物カバー率の損失
2026-12-07 JST. **MR12の凍結済み記述的分解を実行完了。**
固定仕様: 9f21f5a1d15f3ff090000760089e36ebb26690b7 / MR12_LOCAL_POOL_RESTRICTION_PROTOCOL.md。先行MR11の結果を変更せず、元の候補集合と共通候補、既存の重み・選択条件を継承した。新たな利用頻度、資源量、採食高さの実測は追加していない。独立地域の果実可用性と利用データによる再現性は未成立。

## 1. 定義
各 focal×L2 cohort 内の元の全source areasを保持。各L3地域rの元の適格候補を A_r、全地域に共通する候補集合を C とする。K=共有する記録食物植物数/焦点種の当該地域に記録された食物植物数。Jaccardも同じ固定コホートで別途集計。
- mA_r: A_r 内の最大K（全適格地域候補）
- mC_r: C 内の最大K
- F*: MR11で保存された C 内の最適固定種の平均K
- P=mean(mA_r−mC_r)（候補集合の制限に伴うスコア損失）
- I=mean(mC_r)−F*（共通候補内で一種に固定する損失）
- T=mean(mA_r)−F*=P+I
これは記録食物集合上の決定論的な最適化比較。実際の代替行動、補償、食物量、利用率、適応度ではない。候補適格性は分布域の重複・記録食物の支持を含み、翼ドメインでは形質データの有無も含む。Pを純粋な種分布や地域種交代の因果効果とは呼ばない。

## 2. 主要結果
resource domain、K、informative、focal-first。元の地域内全候補からのスコアに対する比較。ppは記録食物カバー率のpercentage points。
| Lineage | 対象コホート / bat / L2 | mA | mC | F* | P pp | I pp | T pp | P/T |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| New World | 52 / 20 / 6 | .780610 | .773737 | .770881 | .687307 | .285618 | .972925 | 70.643% |
| Old World | 8 / 5 / 2 | .478751 | .463669 | .459582 | 1.508174 | .408654 | 1.916828 | 78.681% |
New Worldで候補制限により損失があるコホート重みは10.083%。全体平均Tが小さいことと、一部に大きい例があることを両立して報告する。New World geography-firstではP=.976036 pp、I=.180229 pp、P/T=84.413%。元source weight retained=60.0%。52反復を独立な地域とはみなさない。
事前指定representativeではNew World 36 cohorts/12種/5 L2、元重み31.0%。mA=.697943、mC=.683525、F*=.682237、P=1.441855 pp、I=.128808 pp、T=1.570663 pp、P/T=91.799%。Old World 2 cohorts/2種/2 L2、元重み10.417%、P=I=T=0、比は未定義。全体の比較でP>Tといった不整合はない。Old Worldの全informativeでは元重み23.611%で、PとIの正値はCynopterus sphinx/L2=40の一例に依存。旧世界全体への反復とは扱わない。
全64要約に元のMR11支持数・重みと新規指標を保存。wingは測定翼がある候補に限定した別支持で、resourceとの差を翼形態効果としない。

## 3. 共通候補に制限した最適性の変化
New World主解析ではMR11の共通候補内のjoint optimumは49/52コホート、重み93.0%。各地域の元の適格候補を全て含めると42/52、重み83.9167%。7コホートは共通候補制限下でのみjoint optimum、重み9.0833%。元から共通候補内のjoint optimumが存在しない3コホートは重み7.0%。元のjoint-optimum重みに対する喪失率9.767%。旧世界の8コホートでは7/8（重み90%）が維持されたが、支持の少なさは解消していない。
New World代表性subsetでは共通候補内96.667%→全適格候補79.167%、失われた重み17.5%。元重み31%だけが残る部分集合なので強い一般化はしない。

同じcommon_informative 52 New WorldコホートでJaccard（追加食物も分母に含む）ではP=.014499、I=.011028、T=.025527 Jaccard単位、P/T=56.797%。Kの70.643%と同じ損失単位ではない。Jaccardでのjoint optimumは63.25%→44.75%。KとJの定義により結論の強さが異なるため、Kだけを機能代替性と呼ばない。いずれも現在の食物記録での記述。

## 4. 生態学的に注目すべき例
- Chiroderma villosum, Mexico (L2=79): 5 L3の全地域固有候補を許すと平均92.0%、共通候補4種に制限すると67.238%、最適固定候補Artibeus lituratusの値も67.238%。P=24.762 pp、I=0。地域固有候補のArtibeus jamaicensisはMXC/MXG/MXS/MXTで100%、しかしMXEには適格候補として残らない。これは分布・記録支持の条件付き結果で、A. jamaicensisが生物学的に不在と断言しない。MXEでの地域最大はA. lituratus 60%。
- Cynopterus sphinx, L2=40: 8 L3、mA=47.156%、mC=32.074%、F*=27.987%、P=15.082 pp、I=4.087 pp。C. brachyotisが5 L3で地域最大だが共通候補から外れる。旧世界の大きい損失はこのコホートへの依存が強い。
- Carollia perspicillata, Brazil L2=84: mA=31.529%、mC=30.165%、F*=23.299%、P=1.364 pp、I=6.866 pp。固定候補内でも地域間で最適が変わる。全平均と逆の内訳を持つ例として保持。

## 5. 検算と制約
元MR11 bundle 1,432,383 bytes SHA256 d8abb7b9b45e9ea179d245d0d9ef571778901f9aac2bc035a0f667c50b21ca8a と凍結9入力全SHA256一致。50 ZIP membersの展開とCRC検査を実施。1,620原pair-area行の適格性と、214 source cohort、762 source area、4,134適格候補-area行、3,021共通候補-area行、6,042指標別pointwise分解、428 metric cohort、1,850候補平均、64要約、552焦点種別要約を保存。106 metric cohortで共通候補が空のとき固定損失をNAのまま維持。先行支持・重み・スコアを再生し、独立実装で54,584項目一致、最大絶対差3.89e-15。独立計算は同じ保存データを使った数値検算であり、別調査による再現性ではない。No model refit, no inferential p-value, no main merge.
初回ZIP展開は画像をUTF-8として扱おうとして停止、CSV/JSON/MDのみテキストとして扱い、全バイトのCRC、必要な生バイトのSHAを照合するよう修正した。推定量・対象・重みを変更していない。今回の実行はJavaScript接続環境。Node CLI自体は端末未実行。
Source inputs: MR11_MULTI_AREA_RESOURCE_COVERAGE_BUNDLE.zip pinned at 9f21f5a1d15f3ff090000760089e36ebb26690b7; MR12 result JSON provides exact input hashes. Exact originals remain in that archive; do not replace them with derived CSVs.

## 6. 未成立の新規実測資源データと次工程
Ghana Amponsah-Mensah et al. (2019) https://doi.org/10.5061/dryad.8sk41pc は利用と季節別成熟果実・花の推定数を持つが、環境のDNS/network制約でExcel実体未取得。元研究は既知の食物植物を対象としており、全候補植物の可用性を測る設計ではない。Vleut et al. (2013) https://doi.org/10.1371/journal.pone.0077584 は結実個体数と群集の食物利用の集計を持つが、必要な種×地域×植物の完全な対応が未取得。Oliveira 2022 https://doi.org/10.5061/dryad.0rxwdbs29 は季節別相互作用行列だが同単位の植物量未確認。Tremlett et al. https://doi.org/10.5061/dryad.tht76hfb5 とCordero-Schmidt et al. https://doi.org/10.5061/dryad.v9s4mw6w7 は花粉相互作用の時系列候補で実測果実量の検証ではない。Amazonの層別食物研究のPDF原本取得は失敗。これらをスコアの分母へ混ぜず、新地域としてカウントしない。
主線: 局所の実測資源可用性を必要とする外部検証と、広域分布・食物リストからの条件付きpotential nicheを明示的に分離する。MR12の結果は後者の地域依存性を定量化したもの。食物高さ/真の代替利用を検証する証拠は未追加。
