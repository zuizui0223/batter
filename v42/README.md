# v42　同じ食性の森林性コウモリは、翼と利用する高さの両方で離れているか

[図入りレポート](BatVertical_dispersion_v6.pdf) · [解析方法と結果](README_ja.md) · [森林ごとの判定表](BatVertical_dispersion_v6.csv) · [解析計画](PLAN_ja.md)

BatVertical の過分散解析 v6 を、リポジトリの [v41](../v41/README.md) に続く v42 として収録した。2026年12月18日。

**11森林で、翼指比と上層捕獲割合の両方が離れた種の組み合わせが特に多いという証拠は得られなかった。** 2指標がともに期待を超えたのは Amanã と Madre Selva の2森林だった。主比較には14の森林・食性群、15種、44種対（延べ107件）が含まれる。

| 比較した種間の平均絶対差 | 観測 | 地域の候補種からの期待 | 片側 p |
|---|---:|---:|---:|
| 翼指比 ln（第3指長／第5指長） | 0.03983 | 0.03632 | 0.25950 |
| 他森林から推定した上層捕獲割合の差（ポイント） | 30.27 | 31.82 | 0.66418 |

対象地から1,500 km以内の他森林で同じ食性の種を選び、各種が記録された森林数に応じて種の組み合わせを重み付けした。詳しくは[地域の候補種との比較](results/regional.csv)と[現地での比較](results/matched_cells.csv)を参照。

**形質置換の解釈**　各種の翼指比は森林間で一定とした。同所と異所で同種の翼がどう変化したかは推定できない。[同属15種対の点検](results/displacement_eligibility.csv)では、両種を記録した森林と各種だけを記録した森林がそれぞれ2か所以上ある例はなかった。

## 再現方法

このブランチのリポジトリ直下で実行する。Linux、Python 3.12、SQLite の deserialize 対応環境を使用した。

```bash
cd v42
sha256sum -c MANIFEST.sha256
python3 -m pip install -r requirements.txt
bash run.sh
sha256sum -c outputs.sha256
```

[prepare.py](prepare.py) は [v13の固定データ](../prospective/bat_vertical_db/consolidation/v13/) と [翼指長の原表](../prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/castillo2020_table1_means.csv) から4表を復元する。補助資料4表を含む入力8表を照合してから解析する。解析の主要な結果はこのディレクトリに収録した。全組み合わせなどの中間表も再計算できる。出力のハッシュは検証環境での記録で、環境差による浮動小数点の末尾の違いにも反応する。

[固定した行和・列和による比較](fixed/README_ja.md)と[順位の検定](results/exact_order.csv)は、それぞれ主比較とは異なる仮説を扱う。原資料、採用条件、制約は[詳細版](README_ja.md)に記載した。
