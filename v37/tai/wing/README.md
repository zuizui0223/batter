# Taï 6種の翼形質を外部標本で照合

[捕獲率の年差](../README.md)に外部形質を追加した探索。前腕長からの換算、同属種による補完、未確認の旧学名の統合は行わない。[測定値](measurements.csv)・[対応表](coverage.csv)・[個別予測](transfer.csv)。

## 標本と定義

[Jentink 1888 pp.50–52](https://repository.naturalis.nl/pub/508562/NLM1888010001001.pdf) のリベリア標本について各指の中手骨、第1指節骨、第2指節骨を合計（mm）。第3指と第5指の合計長の比を算出した。前腕長は標本照合用。いずれも1標本であり、関節や軟組織を含み得る全指長の直接測定、Taïの種平均とは区別する。

- Epomops buettikoferi は p.50 の右端mm列。旧同定のため [Matschie 1899 p.46の再録](https://www.academia.edu/37214322/African_Chiroptera_Report_2018_Appendix_3_Synonyms) で Junk River のタイプ標本、前腕長101、6骨の値を照合した。188/143 = 1.31469。
- Nanonycteris veldkampi は pp.51–52 の Epomophorus veldkampii、Bulumaの成雌。93.5/68 = 1.375。順位維持組の下側にならないため全種解析だけに使用。
- [Norberg & Rayner 1987 Table 1](https://doi.org/10.1098/rstb.1987.0030) の Hypsignathus monstrosus は翼面荷重36.3 N/m²、アスペクト比6.7。表の丸め値から Mg/S と B²/S を再計算し近似一致を確認。別標本の体重と翼面積は組み合わせない。E. franqueti は対象外。

## 検証

python v37/tai/wing/verify.py をリポジトリ直下で実行。pandas、numpyを使用。Amanãの低水期に対する高水期の差を、対数変換した各形質で切片付き単回帰し、Taïの1997年と1996年の差に移した。upperとlowerは100網時間あたり、shareは努力補正後の上層割合のポイント差。訓練種平均を基準とした。lowerは順位維持組で下側になった種、allは順位制限なし。異なる地域・分類群・時間比較の事後診断で、因果効果や個体の行動変化を示さない。

## 追加照合と感度分析

- [Andersen 1912 p.510](https://archive.org/download/catalogueofchiro01brit/page/510/mode/1up.jpg) の H. monstrosus 成雌2頭の各骨の最小・最大の中点から、平均指長の比449/329.5 = 1.36267を算出。2頭なので各骨の中点は平均に等しい。個体ごとの比の平均ではない。翼面荷重・ARとは別の資料で、前腕長122.5もこの標本群の値。p.509の雄6頭は範囲しかないため平均に変換しない。
- [p.583](https://archive.org/download/catalogueofchiro01brit/page/583/mode/1up.jpg) の M. leptodon 成雄タイプで107/80 = 1.3375。西アフリカの旧 M. torquata に対応すると仮定した場合だけ使用。旧名の捕獲個体は再同定できない。 [p.573](https://archive.org/download/catalogueofchiro01brit/page/573/mode/1up.jpg) の S. zenkeri と bedfordi は西アフリカ個体への転用を保留。S. ophiodon は必要部位が揃わない。
- [Craneら公開資料](https://zenodo.org/records/4309199) の wingReview_global_availability_wm.csv と wingReview_wm_data_speciesLevel.csv を[取得ログ](https://github.com/zuizui0223/batter/actions/runs/50212707607)で照合。Taï 6種のうち両翼形質が揃うのはH. monstrosusのみ。1987年の同じ値なので独立反復に数えない。ZIPのSHA256は9392e65d18fbe2e355ac0d67fb1e29d0f1f04d794408223ff0ae09b18b3b640e。ConennaのDryad原表にはアクセスできず、未収録とは判断しない。public_sources.py --crane は約648 MBを取得する。目録の[前半の照合](https://github.com/zuizui0223/batter/actions/runs/50213633098)と[追加の照合](https://github.com/zuizui0223/batter/actions/runs/50213819099)はスキャンを目視した。

[感度分析](sensitivity.csv)のprimaryは上記3種。AndersenではE. buettikoferiもp.510の成雌2頭の平均長比、N. veldkampiもp.573の同じタイプの再測定値に変更。Lagosでは後者を別の成雄に変更。include_leptodon=True は西アフリカ旧名に対応させた追加試行。p_labelはTaï内で予測を全順列に並べ替えてRMSEが観測以下の割合。

上層率差では全3種で平均予測1.544から指比1.412へRMSEが減ったが、6通りのうち4通りで同等以上。旧名対応を含めると2.576から2.772へ悪化。下側2種でも2.118から1.893になったが2種の並びは逆。下層率差と上層割合の予測はいずれも全3種で悪化した。翼面荷重、ARは訓練範囲外の1種に限られ、種間検定不能。線形予測の範囲外の値も診断用に保存した。特に翼面荷重からの割合差−138.8ポイントは物理的に成立せず、外挿の破綻を示す。
