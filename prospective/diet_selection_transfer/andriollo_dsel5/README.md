# DSEL5：研究をまたぐ固定食性予測の再現

## 現在の状態

プロトコルとconfigは、DSEL5の新しい予測・損失計算前にコミット `4a6de53f85f5d2f16568b05a0e74e71de1185491` へ固定した。9設定・4予測と同じ22条件の表現比較は完了し、独立主解析照合23項目はPASS。科学的な二つの広い移転条件はいずれも不成立で、MATCHEDのPOOLに対する主H²は6.8300%悪化した。判定は [DECISION.md](DECISION.md)、継続状態は [STATE.md](STATE.md)。

コードとコンパクト結果の最終版は、このREADMEを含むコミットに固定する。配布のコミット識別子と保存確認は外部マニフェストに記録し、この文書自身のコミットハッシュを本文に埋め込まない。

## 問いと固定した規則

Hartkeのドイツ資料だけから得た種別食性予測が、別のAndriolloジュネーブ地域資料の同じ2種に移転するかを調べる。ドイツ側の明示年は2022年、対象は2015年であり、将来時点の予測ではない。DSEL4と新しい論文の概要・方法・分類メタデータを見た後に設計した、遡及的な外部研究への移転評価である。

入力側は4コロニー・共通第3～7回・185 EP・20条件。対象は `PooledStool` の *Plecotus auritus* 53プール・5コロニーと *P. austriacus* 22プール・2コロニー、計75プール・7コロニー。`Diet=Yes` と正のSizeを要求し、Blank、小試料、同種訓練のない *P. macrobullaris* は主対象から外す。Sizeは陽性判定だけに使い、read数を食性重みにはしない。

主カテゴリーは既知のFamily名。未知科は `UNASSIGNED|<Class>|<Order>` とし、出典の階層・多対一対応を監査に残す。全Hartke辞書と、非Blank・Diet=Yes・Size>0の全Andriollo辞書の和集合を固定し、対象にしかないカテゴリーを落とさない。未採点種や小試料だけにある分類ラベルも辞書には含む。未知カテゴリーへの開放的な予測評価ではない。

4予測はMATCHED、SWAPPED、POOL、U。MATCHEDとSWAPPEDはそれぞれ同種または異種のドイツ2コロニーを使い、全ドナーの回と重みを一致させる。対象側の食性組成を訓練・調整に使わない。主評価はコロニー内の日付を等重み、種内のコロニーを等重み、最後に2種を等重みとする。

[PROTOCOL.md](PROTOCOL.md) と [config.json](config.json) が採点規則の正本。主解析と8感度設定の**9設定・4予測**に固定する。3対の科の共通粗視化は全分類の同物異名修正ではない。対照5ラベルの除外は汚染の証明ではない。小試料132抽出→22条件は元の大プールと同じbulkに由来し、独立な野外反復ではない。

## 配布アーカイブの4入力

配布アーカイブのルートを `DELIVERY` とすると、以下の4ファイルを使う。元のGerman ZIP全体は今回検証していない。使用する選択メンバーのSHA256を固定し、Andriollo CSVは全体の提供元MD5も検証済み。

| 配布内の相対パス | SHA256 |
| --- | --- |
| source/hartke/extracted/guano_MT_comm_matrix.csv | df1c605019777cf57f5a874f9bf91351f294e880afa19bad9b22b670c1a6bad2 |
| source/hartke/extracted/community_matrix_metadata.csv | 64cbab28d93aefdfd9b4652c18c549c1d2da19fa09cd1ddc907b8ab90ea831d0 |
| source/hartke/taxonomy_crosswalk.tsv | b369a737a5ef70f0be7baba5f49eefec9a026848b8d9590918e5b76007469050 |
| source/andriollo/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv | 442ed5bac146d6b368e63aebae229844393fd6dc74bdd2330ccb47c04d145aac |

Andriollo CSVはセミコロン区切り、1,395,778bytes、提供元MD5 `c0c99c954b3e441a6942a9c067b5edd6`、CC-BY-4.0。ID_MOTUは出典の最低同定ラベルで、個々の生物種や独立MOTUと同一とは保証されない。試料内で重複する同じラベルをまとめて数える。

## 実行コマンドと環境

実際の作業領域ルート `/workspace/scratch/01c8ab6ba3f4` で、次の引数で実行した。`dsel5_results/environment.json` のargvをそのまま記録する。

```bash
python repo_stage/prospective/diet_selection_transfer/andriollo_dsel5/analyze_transfer.py \
  --hartke paired_guano/admission \
  --andriollo dsel5_source_search/andriollo2021 \
  --output dsel5_results
```

配布アーカイブを使う再現では、固定コミットのリポジトリルートから次を実行する。`DELIVERY` と `NEW_OUTPUT` は実際の展開先と新規出力先に置き換える。

```bash
python prospective/diet_selection_transfer/andriollo_dsel5/analyze_transfer.py \
  --hartke DELIVERY/source/hartke \
  --andriollo DELIVERY/source/andriollo \
  --output NEW_OUTPUT
```

`--hartke` は `extracted/` と `taxonomy_crosswalk.tsv` を含むディレクトリ、`--andriollo` は元CSVを含むディレクトリを指す。`--config` と `--protocol` の既定値はスクリプトと同じ場所の固定ファイル。

実行環境：Python 3.12.16、NumPy 2.3.5、pandas 3.1.2。実行コードSHA256：`9a9e7386ce9f4bbbd2381ca31c4bf04a115333be143fbcc5b48f03fe871e5344`。プロトコルSHA256：`6dba29a9f71f643efb7a6865bbb00c70a876082274dbec22732b37ce4f34cf4e`、config SHA256：`60e8b4ec812b5e15a25562f496816667cdef1f90ab136c2e759e91463d3b659a`。入力ハッシュがconfigと一致することを実行冒頭で検査した。


再現時はこのREADMEを含む固定コミットのコードを取得し、上記4入力と新しい出力先を指定する。配布の既存結果を上書きしない。凍結したconfigとプロトコルを変更せず、9設定を一括実行する。結果ディレクトリは配布物では `dsel5_results/`、独立レビューは `dsel5_review/`。生シーケンスからの再処理を行う手順ではない。

## 保存済み結果と独立確認

配布の `dsel5_results/` は全594対象条件×設定・2,376損失、予測、分類対応、所属試料、学習・対象支持、22条件の対応比較を保持する。リポジトリの `results/` はコンパクトな要約を保持する。

- `result.json`、`summary_scores.tsv`、`comparisons.tsv`：主の種均衡集計と固定対比。
- `summary_equal_colony_descriptive.tsv`：主集計と取り違えない等コロニー記述値。
- `species_scores.tsv`、`colony_scores.tsv`、`scores.tsv`：異質性を残した損失。
- `category_dictionary.tsv`、`target_context_support.tsv`：全352主キーと、学習未検出・辞書外の対象成分。
- `aligned_benchmark_*`：小抽出と同じ22条件の大プール損失を読み出した固定比較。

`review/independent_primary_review.py` は主実装を読まずに固定4入力から主解析を再構成し、`review/compare_main_outputs.py` が照合した。主辞書352、全185 EP・20学習条件、75対象、重み・ドナー・TA31-03の全4予測、全300主損失と集計、両判定を23項目で確認。最大絶対差5.55×10⁻¹⁷、許容差10⁻¹²、PASS。**8感度設定と22条件の対応ベンチマークは独立再実装していない。**

配布の全独立出力は `dsel5_review/`、Git内のコードと小さな記録は `review/`。実際の独立コードは元の作業領域のパスを保持している。別環境では入出力定数だけを同じハッシュの入力・主結果に対応させ、統計規則を変更しない。詳細は [review/METHOD_REVIEW.md](review/METHOD_REVIEW.md)。実装PASSは科学的な両主条件の不成立を変更しない。

## 出典監査とv13差分

[admission/README.md](admission/README.md) は実際の監査コード、75プールの支持、分類・対照レシート、既存資料の適格性レビューの保存範囲を説明する。コピーのバイト一致は `admission/COPY_MANIFEST.json` に記録した。大きな元CSVと詳細な未使用支持表は配布物だけに保持する。

v13差分は [../v13_diet_bridge_20261214/DELTA_REVIEW_JA.md](../v13_diet_bridge_20261214/DELTA_REVIEW_JA.md)。v13の凍結24種に対するDSEL5種の完全一致は0のままで、捕獲ペアの追加は実測食性との直接結合を作らない。v13モデルや491MB ZIPを今回再実行・取得していない。

## 出典と境界

[Hartke et al.](https://doi.org/10.1002/ece3.73509)／[Zenodo 17831245](https://doi.org/10.5281/zenodo.17831245)、[Andriollo et al.](https://doi.org/10.1111/mec.16073)／[Zenodo 5076026](https://doi.org/10.5281/zenodo.5076026)。プライマー、断片長、抽出単位、地域、年が異なり、転移性能は生態と観測過程の両方に関係し得る。種の因果効果・個体記憶・専門化・資源選択・垂直機構を分離する実験ではない。Germanの論文と処理済み分類群数の差、2024年という冒頭記載と具体的2022年日付の差は未解消のまま保持する。
