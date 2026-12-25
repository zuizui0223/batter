# 同じ森林の姉妹種を、平面と高さでどう見分けられるか

2026年12月3日、PR #104 のコミット `a80227dc385ec0dbed58e0ac5f9056c9ddb5d19d` に保存された観測表と予測結果を照合した。論文の中心質問は「同じ森林に現れる近縁なコウモリのうち、どの組合せで高さを加えると繰り返し生態差が見えるか。その差を系統や形質で説明できるか」。既報の野外調査は観測を提供する。ここでの独自の比較は同じ規則で分岐を選ぶこと、観測努力を合わせて未知森林へ予測すること、同じ範囲について平面と立体の重複を比較することである。[PR #104](https://github.com/zuizui0223/batter/pull/104)・[全分岐と形質](../sister_species_layers/sisters.csv)・[外部森林の一次資料と表](../functional_layer_manuscript/guianas_layer_forecast/README.md)

## 系統樹の159対をすべて照合した結果

PHYLACINEの枝を剪定する前に、1,000樹中800樹以上で同じ二叉分岐の直下にある現生コウモリ2種を採った。1,149種のうち重複しない159対が条件を満たす。うち両種の現在分布域に正のセルがあるのは156対、共通セルを持つのは91対、系統資料で両種に分子マーカーの記録があるのは62対である。両種にマーカーと分布域がそろうのは61対。マーカー欄は系統樹作成時の資料の有無を示し、今回の森林で両種から標本を得たことを意味しない。[抽出法](../sister_species_layers/extract_sisters.py)・[159対の照合結果](sister_coverage.csv)

13景観の音響・捕獲は同一森林・同一方法で両種が記録された組合せを数えた。独立なParacouとIwokramaも159対すべてについて再照合した。特定の網・時刻まで一致することを森林単位の照合条件に加えていない。音響は通過記録、捕獲は捕獲件数である。

| 両種に必要な最少記録数 | 13景観の姉妹対数／該当する森林×方法の延べ数 | 外部2森林の姉妹対数／該当する森林×方法の延べ数 |
|---|---:|---:|
| 1 | 3／5 | 3／5 |
| 5 | 3／5 | 1／1 |
| 10 | 1／1 | 1／1 |

両群を合わせて4分岐・10森林×方法の行になる。同じ種対の地理的反復が含まれる。両種について上下それぞれで正の記録があるのは *Phyllostomus* のCatuabaとParacouの2行。片層の検出ゼロも、対を除外せずに情報として残した。Iwokramaは部分期間の丸められた割合から保証される最小件数で判定し、上下両方の記録は公表割合が0%と100%の間にある場合に数えた。[各種の分母と各森林の記録](sister_observations.csv)・[Iwokramaの可能な分母](../functional_layer_manuscript/guianas_layer_forecast/iwokrama_denominators.csv)

| 姉妹種／1,000樹中の支持 | 森林の捕獲・録音が示すこと | 形質・標本が説明できる範囲 |
|---|---|---|
| *Phyllostomus elongatus–P. hastatus*／915 | 後者の上層捕獲割合がBDFFPで86.8、Amanãで81.0、Catuabaで19.5ポイント高い。固定した3景観平均62.5に対し、Paracouは77.6。Iwokramaも同順で、取りうる分母に0.5件補正を施すと61.0–86.8ポイント。 | 前者の翼縦横比・翼面荷重および声3形質は本解析の表に欠ける。食性構成は両種にあり、体重・系統、食性から予測した種間差は順に+4.1、−4.6ポイント。 |
| *Diclidurus albus–D. ingens*／1,000 | Amanãの上層で両種の全通過を記録（9/9、28/28）。同じ側への偏りも姉妹対の実例になる。 | 食性表では両種とも無脊椎動物100%。両種の翼と声の一式は欠ける。補正上の3.6ポイント差は、片層に集中し記録数が違う両種に0.5件を加えて生じる。 |
| *Chrotopterus auritus–Vampyrum spectrum*／1,000 | Amanãの下層に6/6、5/5。Paracouでも下層に5/5、4/4。Iwokramaの公表割合は後者が上で、少ない方は部分期間に1件しか保証できない。 | 両種の翼縦横比は5.46と5.41、翼面荷重は14.9と18.4 N/m²。食性構成は得られる。ParacouとAmanãでともに下層のみという一致を、翼による因果予測と解釈するには独立な分岐が必要。 |
| *Noctilio albiventris–N. leporinus*／1,000 | 今回全159対を調べたことで拾えた。Paracouで1/1、3/3が下層。 | 元の系統資料で両種のマーカー数が0のため、既存の「両種にマーカーあり」の外部名簿からは外れていた。上層記録ゼロで分母も極小。この対の順位は評価できない。 |

出典は[13景観の実測値](../functional_layer_manuscript/acoustic_resource_validation/expanded_sister_coverage.csv)、[Paracou原表の転記](../functional_layer_manuscript/guianas_layer_forecast/paracou_t69.csv)、[Iwokramaの原表の転記](../functional_layer_manuscript/guianas_layer_forecast/iwokrama_appendix.csv)、[形質資料](../functional_layer_manuscript/traits.csv)。捕獲割合は上下努力を同じとしたときの推定値。網への入りやすさ、飛行の目的や反復個体を直接区別できない。原著にも *Phyllostomus* の高さ差の記載がある。

## 平面で失われた情報と、未知森林で確かめられた情報

*Phyllostomus* の常緑広葉樹条件を満たす686セルでは、正規化した水平気候適性の重複Dは0.958。ブラジルの観測から得た各種一定の上下配分を加えたDは0.375だった。同じ二層配分を両種に与える対照では0.958を保つ。種ごとの配分を認めると、各セルで上下の共通分を先に足す値が上下を合算してから取る共通分以下になるため、Dは数学的にも上がらない。差の0.582（丸め前の差）は隠れた高さ軸の表現量であり、競争の検定統計ではない。樹高を使える同一68セルで比べると、水平のみ0.959、種別一定配分0.375、樹高依存配分0.380。樹高を足すことで分離がさらに大きくなるという結果は得られていない。[全条件の地図比較](../functional_layer_manuscript/guianas_layer_forecast/spatial_overlap.csv)

未知森林で生態的に確かめられたのは、ブラジルの上層捕獲割合から予測したこの2種の順位と差である。Paracouでは *P. elongatus* は下157・上1、*P. hastatus* は下34・上22。上層の網の努力が下層の10.9%であることを補正し、その差の予測誤差は15.2ポイント。Iwokramaは9地点のプール観測で、全調査の個体数と上下割合の期間が異なる。別の森林の同位体資料では下層の網に多い *P. elongatus* にも樹冠由来の採餌が記録されており、捕獲層だけから専食・絶対採餌高を割り当てられない。[外部予測と検出上の制約](../functional_layer_manuscript/guianas_layer_forecast/RESULTS_JA.md)

16種の別の立体SDMは2–24 mを2 m刻みにした音響活動の条件付き配分を出している。同じ地域内の57対では、*Myotis bechsteinii–M. myotis* はD=0.534、*Saccopteryx bilineata–S. leptura* は0.920。森林を外しても相対順位がそれぞれ3/3、2/2で再現した。前者は最小Dから事後に選んだ例で、後者では両種の活動の多くが上層に重なる。57対のうち1,000樹の過半数で姉妹種となる対は0（最大494）。この地図と *Phyllostomus* の二層予測は対象種、方法、観測した高さとも異なる。[57対の分布・高さ・系統支持](../functional_layer_manuscript/height_sdm/pair_evolution/map_pairs.csv)・[森林別の照合](../functional_layer_manuscript/height_sdm/pair_evolution/RESULTS_JA.md)

## 機能形質の分化と、系統から引き継がれる成分

- 全159姉妹対中、両種に翼縦横比と翼面荷重がそろうのは14対、声の最大エネルギー周波数・持続時間・帯域幅がそろうのは15対、両方そろうのは4対。両種にマーカーのある主解析では、年代・体重を考慮し、同じ科の中で比べた分布域重複と形質差の関係は翼8対で r=0.133、声7対で r=0.027（いずれも片側Holm p=0.792）。既存の森林用形質表に食性が揃う対は3対で、この限定名簿から世界の食性資料の有無を判断できない。[姉妹対の測定被覆](sister_coverage.csv)・[地理重複と形質差](../sister_species_layers/geographic_contrasts.csv)
- 122種に翼・声・体重がそろう名簿に絞った別ブランチの20樹の照合も確認した。16/20樹以上で合意するのは *Myotis blythii–M. myotis* と *Rhinolophus euryale–R. mehelyi* の2対。各科に1対ずつで科内比較の条件を満たさず、形質差の検定を行っていない。名簿が違うため159対や4対との数の矛盾はない。[照合規則](https://github.com/zuizui0223/batter/blob/1dedd5f5579d244f740d97548a2d9dcc2b81a904/prospective/sister_niche_axis/PROTOCOL_V1.md)・[保存された計算結果](https://github.com/zuizui0223/batter/actions/runs/46870607396)
- 広い実測名簿での高さ利用には、音響44種・9森林（種間独立に対し p=0.046）、捕獲51種・6森林（p=0.002）で系統的な似かよりがある。単一最適値のOUがBMを上回る証拠は音響 p=0.410、捕獲 p=0.300。16種の立体地図に対応する形質比較では声は近縁種ほど似る（13種、r=0.400、Holm p=0.0288）が、声の異なる種ほど高さが離れるという関係はBM帰無に対し r=0.398、Holm p=0.163。形質の保存性、森林内での分化、別森林での予測成績はそれぞれ異なる問いである。[高さの進化モデル](../functional_layer_manuscript/acoustic_resource_validation/expanded_evolution.csv)・[系統信号と形質―高さ関係](../functional_layer_manuscript/height_sdm/pair_evolution/trait_phylogeny.csv)

## 多種共存と種分化までの論文上の射程

1. **複数種がいる森で隠れる差。** Paracouの27種351対ではブラジルから予測した上層割合の種間差の平均絶対誤差が、全種同層の32.6から30.7ポイントに減少した。焦点2種を両方取り除くと残り25種300対では31.3から32.1へ悪化した。1分岐で見えた強い差を、群集全体に同じ強さで仮定することはできない。[外部群集成績](../functional_layer_manuscript/guianas_layer_forecast/community_scores.csv)
2. **競争と類似限界の予測。** 13景観・89種・異なる821対で「水平で重なるほど実測の上下重複が減る」という予測への偏相関は分布域・気候と音響・捕獲の4比較で−0.081～+0.008、系統を考慮した片側Holm p≥0.919。上層割合の最近接種間隔がBMより広いかも、音響 p=0.0992、捕獲 p=0.566。これらは全種が同じ高さで活動するという結果でも、個別の競争を否定する結果でもない。群集として一様な競争的すみ分けの証拠は弱い。同時刻の出会い、餌、捕食成功、競争相手の増減に伴う行動・個体群の変化は別途測る必要がある。[ニッチ相補性の検定](../functional_layer_manuscript/niche_complementarity/RESULTS_JA.md)・[類似限界の検定](../functional_layer_manuscript/spacetime_niche/spacing_summary.csv)
3. **種分化へ結ぶ位置。** *Phyllostomus* の分岐年代中央値は152万年前（支持樹の5–95%点は16万～627万年前）。Iwokramaでは同じ地点名・2 km以内・同じ1997年のCOI標本が *P. elongatus* 16個体、*P. hastatus* 3個体。Cowfly CampとPakatau Fallsに両種がいる。さらにPakatau Mountainで同日に両種の標本があり、最寄りの調査地点まで0.37 km以内だが地点名が異なる。標本の網高・繁殖接触・核ゲノムの遺伝子流動は対応づけられていない。独自に示せたのは、比較的最近に分かれた姉妹種の生態差が、分布の重なる複数の森林に持続すること。生殖隔離までの仮説は「距離・分岐年代・集団史をそろえた接触域で、繁殖時期・場所・高さの重複が小さいほど核ゲノムの現代的遺伝子流動が小さいか」。同じ姉妹対の5地域は1分岐であり、独立な適応・収斂・平行進化の回数には数えられない。[一致した標本](../functional_layer_manuscript/guianas_layer_forecast/matched_vouchers.csv)・[同日標本](../functional_layer_manuscript/guianas_layer_forecast/shared_voucher_dates.csv)・[他種の接触域との不一致](../integrated_layer_transfer/genetic_coverage.csv)

## 再集計

このフォルダで `python -B sister_coverage.py` を実行すると、同じ159対を分母にした名簿と全該当観測行を再生成できる。種名は各原表で採用した名前に完全一致させた。全年・全地域での種の不在を欠測から推定しない。Iwokramaの観測行に記す `q` は丸められた上下百分率の努力補正値であり、他森林の0.5件補正値との比較には前掲の分母感度を併記する。
