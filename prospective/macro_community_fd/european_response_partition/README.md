# 欧州14分類群の森林構造応答

2026-11-29 JST。欧州の同一観測資料について、種別の植生構造応答とその共分散を再推定し、R50の種間差を翼のアスペクト比と系統で説明できるかを検討した。既存のデータを使った探索的な分散分解である。

## 対象と再現性

比較単位は、同じデータ提供元・年・地理ブロックにおける2種と2地点の記録の割当て。元の構成手順で28,284比較・48空間ブロック・36提供元。1,587環境適格セルのうち、比較に実際に現れる端点は1,367セル。元の係数・対数スコアを空間5分割と提供元・空間の同時除外13分割で再現し、両方の絶対誤差の最大値は1.73×10⁻¹¹以下。

- R50は1 kmセル内の植生反射高RH50平均をRH98平均で割った指標。PAVDは0–80 mに対する0–10 mの植生面積体積密度の割合。各傾きは他の説明変数を揃えた上で、その指標が0.1上昇したときの、14分類群平均からの相対的な記録割当て対数オッズの変化。
- 空間ブロックと提供元を別々に999回復元抽出。各回でセル標準化・群の重み・固定ridge 0.1の推定を更新。空間999回、提供元976回で全14分類群を評価できた。提供元23回は収束したが少なくとも1分類群を欠いたため、全種の共分散行列から除外した。2軸×14係数のうち独立な26対比の共分散はいずれも正定値。
- 14種の翼形質を元の形質表・学名照合表と照合。PHYLACINE v1.2.1から全球解析と同じ20本の事後標本を取り出して14種の系統相関行列を計算した。20本は系統樹の不確実性を表す。

## R50の種間差

全91種対×2軸を一つの集合として、標準化した最大偏差から同時95%帯を計算した。各再抽出分布の平均を中心とした計算で、2種類の再抽出の双方でゼロをまたがなかったのはR50の6対（うち5対に *Plecotus auritus* が含まれる）、PAVDの0対だった。事後の感度分析で最大偏差を元の全資料推定値から測ると、同じ条件を満たすR50の4対はすべて *P. auritus* を含んだ。全結果は `audit/all_species_pair_contrasts.csv` にある。帯は固定罰則付き推定量に関する再抽出近似である。

| 相手の種（各種 − P. auritus） | R50傾きの差 | 空間による同時帯¹ | 提供元による同時帯¹ |
|---|---:|---:|---:|
| Rhinolophus ferrumequinum | 0.3084 | 0.0978–0.5190 | 0.0087–0.6080 |
| Myotis daubentonii | 0.2348 | 0.0062–0.4635 | 0.0015–0.4681 |
| Myotis nattereri | 0.2098 | 0.0069–0.4127 | 0.0168–0.4028 |
| Nyctalus leisleri | 0.1939 | 0.0232–0.3646 | 0.0620–0.3258 |

¹ 全資料推定値を中心とした感度分析。PAVDの0対は、この検定の精度で個別の種対を区別できなかったことを表す。二つの指標の全体効果の強弱は直接検定していない。

## 翼形態と系統

R50の推定値と空間ブートストラップ共分散から13個の直交対比を作り、標準化log翼アスペクト比（AR）、系統相関のある種間成分、独立の種間成分を推定。第一段階の従来環境応答も翼ARによる共有を許す設計で、ここでの関係はその条件の下での結果である。

| 量 | 空間ブロック再抽出 | 提供元再抽出 |
|---|---:|---:|
| 翼ARの回帰係数（事後中央値・95%信用区間） | 0.0110 [−0.0239, 0.0479] | 0.0109 [−0.0228, 0.0465] |
| 翼AR成分（事後平均・95%信用区間） | 11.3% [0.016, 43.0] | 10.1% [0.015, 38.9] |
| 系統に沿う残差 | 52.9% [5.9, 93.8] | 47.6% [4.0, 92.4] |
| 種間で独立の残差 | 35.8% [1.9, 89.2] | 42.3% [2.5, 91.0] |

割合の分母は、当該モデルと14分類群の種構成の下で期待される潜在的な種間分散。翼ARの連続事前分布の下では成分比は構造上ほぼ常に正となるので、その下限を翼の効果の証拠にできない。属を丸ごと外す7回の推定値予測で、系統だけのモデルの平均二乗誤差は種独立モデルより7.63%低かった（改善4/7属）。系統だけのモデルにARを加えると誤差は25.08%増加。提供元感度ではそれぞれ5.67%減、29.90%増。評価は同じ観測資料から共同推定した係数に対して行った。新しい地域・独立した検出プロトコルでの予測検証は別途必要である。

## 再現

Figure and coefficient tables are relative to the archived directory. Python packages used include NumPy, pandas, SciPy, matplotlib and Biopython. Set single-thread BLAS for parallel bootstrap workers. The first step uses original GitHub Actions inputs identified by digest in `eu/inputs.json`; it requires access to the corresponding saved artifacts or preexisting ZIPs. All outputs needed to repeat the second-stage analysis are included.

```bash
python eu/prepare_inputs.py
OPENBLAS_NUM_THREADS=1 python eu/bootstrap.py --draws 999
OPENBLAS_NUM_THREADS=1 python audit/cluster_audit.py
python audit/contrast_audit.py eu/results audit
OPENBLAS_NUM_THREADS=1 python partition/fit.py --cov eu/results/spatial_covariance.csv --trees traits/phylo_covariance.npz --out partition/spatial
OPENBLAS_NUM_THREADS=1 python partition/fit.py --cov eu/results/provider_covariance.csv --trees traits/phylo_covariance.npz --out partition/provider
python audit/plot_responses.py eu/results European_bat_structure_responses.png
```

For direct checking of the simultaneous intervals without a raw-data refit, first extract `eu/results/bootstrap_samples.zip` into `eu/results/`. The ZIP contains aggregate coefficient draws and sample-size diagnostics only. See `partition/DESIGN.md` and `audit/README.md` for analysis decisions. The phylogenetic input extraction is preserved in the parent branch alongside the prior species-slope inventory. The separate Polesia site-use and conditional-detection responses have a different observation model and were not included in the European fit.
