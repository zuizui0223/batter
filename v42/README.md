# v42　標本と旧名を追加した翼指比の検証

v13の729行に [v41](../v41/README.md) を重ね、[対応表](links.csv)で旧名を照合。元DBは保持した。coverage.csvの行は元のキーで、canonicalは今回対応させた範囲での集約名。全分類群の再同定は行っていない。MDDの確認先は https://www.mammaldiversity.org/taxon/ の後にmdd列を付加。[gnoma と gnomus の照合](https://mammalsociety.org/image-library/artibeus-gnomus-1609)。同一パネルの種重複がないことを確認。別パネルの同種は別種に数えず森林間変動でも同一森林同士を比較しない。

## 出典と区別

- 既存の cinerea 対応を維持し、別の6キー25行を旧名で追加。追加の実測種数とは分離。原資料に疑義フラグがある値は復活させていない。
- [Wood & Cousins 2022](https://doi.org/10.17043/wood-2022-bats-1) のWingシート。[2023論文 Fig.2](https://doi.org/10.1002/ece3.9695) の定義から、第3指長＝前腕長×Tip_index、第5指長＝（前腕長＋第3指長）/Aspect_ratio_index と個体別に逆算。Area_index との代数的一致も照合。これは独立な形態測定による検証ではない。種平均同士の比を使用。元データ照合は python v42/wood.py （requests, openpyxl）。分析用の集計を wood.csv に保存。
- [Start 1974 表12](https://seedsofborneo.com/wp-content/uploads/2018/12/Start-1974-PHD-The-feeding-biology-of-nectarivorous-bats-Chiroptera-Macroglossinae-in-Malaysia.pdf) では指数の平均しか使えないため A×T/(1+T) は感度分析限定。マレーシアの M. minimus 34点と E. spelaea 62点の近似値をフィリピンに移すと、2森林とも同じ3種の3対が一致。独立6組の証拠とは扱えない。Makilingの上位2種の上層割合差は0.32ポイント。

## 結果と再現

主解析は v42 列。旧名含む69→77キー、今回の対応表でまとめると68→70分類群、381→413行。二名式203キーのうち残り126キー、内訳は範囲のみ22、未取得104。スウェーデンの Eptesicus nilssonii 96点は1.37372、Pipistrellus pygmaeus 149点は1.42118。面積指数との最大相対差は順に丸め誤差、0.1894%。面積から第5指長を再計算した場合の最大誤差でもこの順序は変わらない。音響への追加比較はThayatalでの1対だけ。上層割合は16.67%、31.91%。

捕獲はv27のclean、音響はv38のacを使用。順位はv41と同じく指比大の側が上層割合大と予測、同値は0.5。パネル内、森林内、森林間の順に平均。scores.csv のpool_taxaは各条件の全対象、addedは直前の段階から増えた比較。v41の15森林70.16%から同じ15森林で69.56%。新たにできた156比較だけでは5森林59.07%。

genus.csv では全森林を通して種に1値を与え直し、観測以上となる割合を20,000回の片側置換で計算（分子分母に1加算）。49種全体を入れ替えると平均49.98%、p=0.00085。属内だけの置換では平均64.18%、p=0.1705。属内置換可能な10属以外は固定。属内比較のある同じパネルに限ると9森林で同属56.05%、異属69.08%。同属は44比較、固有20対に限られる。属内外の差自体の検定や系統樹による補正ではない。

variation.csv はv38の条件付き標本誤差補正、上層割合の中央からの距離調整、属単位交差検証。捕獲5以上の35種23属で偏相関−0.029、種単位の両側置換19,999回でp=0.873、属外RMSEは9.84から9.89ポイント。音響は8種で26.35から32.30。探索的な結果。種の順位と同種の森林間変動を区別する。

リポジトリ直下で OPENBLAS_NUM_THREADS=1 python v42/check.py （Python 3.12、numpy、pandas、scipy）。入力はv13凍結データ、v27、v38、v41、links.csv、wood.csv、start.csv。標本取得の再現と解析は別に実行可能。
