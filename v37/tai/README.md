# Taïの上層捕獲率の年差と前腕長・食性

[v37層別分解](../rates/README.md)と[Amanã](../traits/README.md)の探索的追跡。Taïで両年5捕獲以上の6種を照合した。[出典別の値](sources.csv)と[捕獲との対応](joined.csv)。

## データ

- [Henry et al. (2004) Table 1, p.24](https://doi.org/10.1017/S0266467404006145) の原表から前腕長平均、標準偏差（mm）、測定数を転記。捕獲データと同じ調査の2年合算値であり、将来予測用の独立標本ではない。Epomops の測定数46は捕獲数45と異なるが原表を維持。翼サイズの代理で、指比、翼面荷重、アスペクト比の代用とはしない。[Mande et al.](https://doi.org/10.1111/btp.13242) Table S2のコンゴの Hypsignathus の翼開長は参考列のみ。Epomops franqueti の転用は避けた。6種に対応する翼形状・荷重の比較は未達。ConennaのDryad原表は取得できず、未収録とは判定していない。
- [Wilman et al. EltonTraits 1.0](https://doi.org/10.1890/13-1917.1) の [RS-eco配布版](https://github.com/RS-eco/traitdata/blob/5560f5a609e2c891c23c36ae0cc25c56c81c64ac/data/elton_mammals.rda)。MSW3_ID、Diet.Fruit、Diet.Nect、Diet.Certaintyを原名と照合。果実と花蜜は種別の食性スコア。現地での摂食割合や餌供給の観測値ではない。
- [西アフリカの旧 M. torquata](https://scispace.com/pdf/annotated-checklist-of-bats-mammalia-chiroptera-of-mount-205ao92yqk.pdf) は M. leptodon に分割。旧 S. zenkeri も [S. occidentalis](https://www.mammaldiversity.org/taxon/1004551/) の可能性があり標本再同定なし。原名での感度解析に限定。N. veldkampi は veldkampii に対応、原著の主に果実食という分類とEltonの果実0が食い違う。no_Nで除外。legacy_strictではこの3者を除いた。属別除外は原著の属でまとめた。

## 判定

順位維持組で一度でも下側だった4種を各1回採用。1997年から1996年を引いた100網時間あたり上層捕獲率差を、1種除外の単回帰で予測。捕獲率の分母は上1080、1800.75、下972、1201.25網時間。平均だけのRMSE 3.430に対し、対数前腕長4.375、果実割合5.329。Amanãの下側種（前腕長6種、果実割合7種）で学習してそのまま適用しても各訓練平均より37.7%、8.1%悪化。前腕長はAmanãの範囲を超える外挿を含む。季節差と年差、調査法、系統の違いも含む試行。

補正上層割合の差では果実割合の使用で4種のRMSEが21.11から14.78ポイントに減るが、D2のMyonycterisを外すと改善は2.4%にとどまる。全6種の前腕長と下層率差は r=−0.796、両側p=0.0319。全6種の2形質×4応答だけでもHolm補正後0.256。最大のHypsignathusを除くと r=−0.495、p=0.392、RMSEは6%悪化する。標本数が少なく、上下層は設置地点も異なる。個体の移動は識別できない。

[結果](summary.csv)と[予測](predictions.csv)。speciesは種、genusは属を丸ごと除外。transferはAmanãだけで当てはめ、各訓練平均と比較。gain_pctは正でRMSE改善。訓練形質一定なら平均に戻す。shareは補正上層割合差、logRRは上層率の対数比。rとp_absは各Taï部分集合のPearson相関と種ラベル全順列での絶対相関の上側割合。予測改善の検定ではない。探索的な追加比較を含む。

リポジトリ直下で python v37/tai/analyze.py を実行。v29と同じ環境。rdataを追加し上記elton_mammals.rdaのパスを第1引数に渡すとGit blob SHAと6行の食性を再照合できる。
