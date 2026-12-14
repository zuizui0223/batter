# 新しい食性資料の探索状態

更新：2026-12-14（Asia/Tokyo）。主候補Andriollo 2021の処理済みCSVを取得し、全体チェックサム・試料・分類の監査を完了した。これ以上候補を広げず、当該資料の新プロトコル設計へ進める。

| 優先 | 候補と一次資料 | 公開データ | 今回の確認と制約 |
| --- | --- | --- | --- |
| 1 | [Andriollo et al. 2021](https://doi.org/10.1111/mec.16073) | [Zenodo 5076026](https://doi.org/10.5281/zenodo.5076026)、CC-BY-4.0 | 1.4MB CSV取得・MD5一致。3種9コロニー、96大プール・186小試料・2対照。Hartkeと同種の大プール75、7コロニー。詳細は andriollo2021/ADMISSION.md |
| 保留 | [Ingala et al. 2021, Molecular diet analysis of neotropical bats](https://doi.org/10.1002/ece3.7579) | [MOTU](https://doi.org/10.6084/m9.figshare.14265017)、[試料メタデータ](https://doi.org/10.6084/m9.figshare.14265050)、[分類](https://doi.org/10.6084/m9.figshare.14265044) | 3公開APIレコード取得、処理済みファイル合計約278kBのURLを確認。論文は25種と記載。実表は未取得のため地点・反復の支持は未確認。APIのlicense値はnull、利用条件未確定。主候補成立により追加取得を保留 |
| 保留 | [Alberdi et al. 2020, DNA metabarcoding and spatial modelling link diet diversification with distribution homogeneity in European bats](https://doi.org/10.1038/s41467-020-14961-2) | [Zenodo 3610756](https://doi.org/10.5281/zenodo.3610756) | 一次論文の355個体・7種と公開データ参照を確認。API取得はHTTP 500で失敗。ファイル・ライセンス・時点支持は未確認。再試行していない |

IngalaのAPIが示したファイルは `Ingalaetal_FINAL_MOTUs.tsv`（177,388bytes）、`Ingalaetal_Metadata_diet.txt`（10,142bytes）、`Ingalaetal_FINAL_TAXONOMY.tsv`（90,047bytes）。観測数をこれらの未取得実表から確認したとは扱わない。

Novella-Fernandez/Vesterinenの失敗済みDryad経路、403で停止済みの補足資料経路は再試行していない。ブラウザ、Tinyfish、eBird、生配列の大量取得は使用していない。今回の追加は公開レコードと、主候補の小さな処理済みCSVのみ。予測、スコア、閾値探索は行っていない。
