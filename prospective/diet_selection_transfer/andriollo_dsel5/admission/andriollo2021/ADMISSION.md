# Andriollo 2021 / Zenodo 5076026：新しい食性資料の採用前監査

更新：2026-12-14（Asia/Tokyo）。状態：**プロトコル設計用の入力として取得・検証済み。予測・損失・新規検定は未計算。**

## 1. 採用できる実データと出典

[Andriollo, Michaux & Ruedi (2021), Food for everyone: Differential feeding habits of cryptic bat species inferred from DNA metabarcoding](https://doi.org/10.1111/mec.16073) の処理済み資料を、公開 [Zenodo 5076026](https://doi.org/10.5281/zenodo.5076026) から取得した。Hartkeのドイツ・Eifel研究とは別の、2015年ジュネーブ地域の野外資料である。

- 公開メタデータAPI：<https://zenodo.org/api/records/5076026>
- 実際の取得URL：<https://zenodo.org/api/records/5076026/files/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv/content>
- ライセンス：**CC-BY-4.0**。公開レコードの `metadata.license.id` を保存済み。
- 全CSV：1,395,778 bytes、HTTP 200。提供元MD5 `c0c99c954b3e441a6942a9c067b5edd6` に完全一致。
- SHA256：`442ed5bac146d6b368e63aebae229844393fd6dc74bdd2330ccb47c04d145aac`。

元CSVはセミコロン区切りで、5,224行・13列。列は `Sample_name, Dataset, Colony, Bat_species, Date, Season, Size, Sequence, ID_MOTU, Family, Order, Class, Diet`。すべての試料IDについて種・地点・採集回・季節・Datasetが一意に対応し、空欄・完全重複行はない。`Unknown` は空欄ではなく出典の明示的な分類ラベルである。詳細レシートは `source_admission_receipt.json`。

## 2. Datasetを混ぜない

| Datasetの原値 | 観測試料数 | 地点と種の支持 | 観測単位 |
| --- | ---: | --- | --- |
| PooledStool | 96 | 3種・9コロニー | 15～20ペレットのcommunity poolを1回抽出。コロニー×回に1試料 |
| Replica_Colonies_1_4_7 | 186 | Satigny、Collex、Cartignyの3コロニー、各1種 | 同じ採集bulkから1～3ペレットずつ、各回6抽出 |
| Blank | 2 | 陰性対照 | 生物学的観測ではない |

Datasetの反復番号は論文図の地点番号と同じとは限らない。**ColonyとBat_species列を正式な対応に使い、試料名やDataset番号から種・地点を再推定しない。** 小試料は大プールと同じコロニー・時点の採集bulkに由来し、追加の独立コロニーではない。個体識別もない。

元CSV全体では284試料ID、1,349固有配列、710個の `ID_MOTU` ラベルがある。`Diet=Yes` は687ラベルで、各ラベルにClass・Order・Familyが一意に対応する。PooledStoolだけでは518ラベル・85個のClass|Order|Familyキー。各配列行を独立した餌分類群と数えてはいけない。同じ試料・同じID_MOTUに複数の配列がある。

## 3. 実測の地点×時点支持

`Date` は日付ではなくA～Kの採集回コード。CSVに月日そのものはない。`Season` はA～DがSpring、E～HがSummer、I～KがAutumnとして一意。2015年という年と、採集が春から秋まで行われたことは論文による。厳密な月日を推定して埋めてはいない。

| PooledStoolのコロニー | 種 | 観測回数 | 欠ける回 |
| --- | --- | ---: | --- |
| Butin | Plecotus auritus | 11 | なし |
| Choulex | Plecotus auritus | 11 | なし |
| Presinge | Plecotus auritus | 11 | なし |
| Sappey | Plecotus auritus | 9 | H、K |
| Satigny | Plecotus auritus | 11 | なし |
| Collex | Plecotus austriacus | 11 | なし |
| Hermance | Plecotus austriacus | 11 | なし |
| Cartigny | Plecotus macrobullaris | 11 | なし |
| Leaz | Plecotus macrobullaris | 10 | A |

Hartkeと同じ2種に限ると、**7コロニー・75個の観測済みプール**。内訳はauritusが5コロニー・53プール、austriacusが2コロニー・22プール。macrobullarisの21プールはHartkeに同種訓練情報がないため、同じ比較に黙って追加できない。

全75プールが出典の `Diet=Yes` ラベルを持ち、最小は4固有ラベル。1プールは15～20ペレットの混合試料なので、DSEL4の「5個以上のEP」という入場規則をそのまま適用できない。

小試料の反復はSatigny66、Collex66、Cartigny54。CartignyのAとFがない。欠ける大プール・小試料は「処理済み表にない観測」と記録し、食物の検出ゼロに変換していない。元々の不在理由を全件検証したわけではない。

## 4. 対照と分類ラベルに関する具体的な留保

**両Blankに `Diet=Yes` 行がある。** Dietは分類群が食物に属するかを示す出典のラベルで、試料が生物学的観測かを表すラベルではない。対照を除くときはDatasetを明示的に使う必要がある。

対照で検出されたYesラベルは *Hoplodrina ambigua*、*Triodia sylvina*、*Noctua pronuba*、*Pollenia pediculata*、*Musca autumnalis*。最初の2ラベルはBLANK1でそれぞれ12,239、10,061 readsを持つ。原データの値として保存した。対照由来のシグナルかどうかの新しい判定、全試料からの減算、餌ラベルの一括削除は行っていない。`control_sequence_rows.tsv` と `control_label_overlap.tsv` を新プロトコルの事前指定に使用できる。

1配列が3試料にわたり `Fannia sp.` と `Fanniidae sp.` の2ラベルを持つ。両方ともInsecta|Diptera|Fanniidaeで、科レベルの割当ては一致する。`sequence_label_conflicts.tsv` に保持した。これを別の実在種2種と確定してはいない。

## 5. Hartkeとの分類メタデータ比較

同じ2種の75プールにある452個のID_MOTUラベルのうち、191個がHartkeの `Species_Name` と完全一致する。うち15ラベルでFamilyが異なる。ClassとOrderの不一致は0。

| AndriolloのFamily | HartkeのFamily | 完全一致する科学名での不一致数 |
| --- | --- | ---: |
| Pyralidae | Crambidae | 11 |
| Calliphoridae | Polleniidae | 3（Polleniaの3ラベル） |
| Chimabachidae | Lypusidae | 1（Diurnea fagella） |

共有される同名Familyを別Class・Orderに置く不一致は、この対象範囲では0だった。正確な対応は `cross_source_shared_label_taxonomy.tsv`、不一致のみは `cross_source_taxonomy_conflicts.tsv`。**これらは対応候補の記録で、再分類は未適用。** Pyralidae全体をCrambidaeへ改名すると真正のPyralidaeまで移してしまうため、固定した感度分析を作る場合も原則として名前の一致を確認した15ラベルだけを扱い、部分的な統一であることを残す。

75プールの原表にある81個の科キーのうち、71個はHartkeの全出典辞書に完全一致し、10個は一致しない。後者はAmaurobiidae、Eutichuridae、Cleridae、Rhiniidae、Chimabachidae、Notodontidae、Praydidae、およびColeoptera/Diptera/Lepidopteraに付くUnknown-familyの3キー。**全10キーを監査表と出典集計に残し、共通部分だけへの切落としはしていない。** UnknownをUNASSIGNEDとして表記する場合も、Orderを保持する必要がある。

一部は分類体系の差、一部は訓練側出典に対応ラベルがないことによる。今回の監査だけから、実在する餌の地理的な不在と解釈できない。対応外カテゴリーの扱い、辞書、部分的統一の感度分析は、予測計算前に固定する必要がある。

## 6. 可能な次工程と解釈範囲

この資料は複数種・複数コロニー・反復採集という支持を持つ。Hartkeのドイツ資料で規則を固定し、ジュネーブ周辺の同じ2種へ移す設計が可能。CSVは個々のコロニーの国・座標を持たないため、全地点が同じ国にあると追加推定しない。訓練が2022年、対象が2015年になるため、**将来時点の予測ではなく研究・地域をまたぐ移転**と明記する必要がある。採集単位・プライマー・処理法の差も残る。

CSVの季節ラベルは使えるが、Hartkeの実日付と正確な月日一致はできない。Summer/Autumnによる支持制限は季節ラベルに基づく感度分析であり、同じ暦日での資源比較ではない。資源の同時測定や個体識別・垂直利用の変数はこのCSVにない。

現時点で新しい予測や損失を計算せず、上記の支持・分類・対照を根拠に新プロトコルを固定する段階にある。

## 7. 監査ファイル

| ファイル | 用途 |
| --- | --- |
| sample_metadata.tsv / matched_two_species_pool_metadata.tsv | 全284試料と、同種移転候補の75プール |
| observed_context_support.tsv / expected_context_presence.tsv | 実測のコロニー×回支持と欠ける処理済み観測 |
| source_taxonomy.tsv / source_Diet_Yes_taxonomy.tsv | 出典分類ラベルを保持した辞書 |
| sample_taxon_source_counts.tsv | 同じ試料・同じ出典分類群を持つ複数配列の集計。対照とDiet=Noも保持 |
| control_sequence_rows.tsv / control_label_overlap.tsv | 対照の検出と本試料での対応 |
| cross_source_taxonomy_conflicts.tsv / cross_source_taxonomy_receipt.json | Hartkeとの分類メタデータ不一致 |
| matched_pool_family_label_overlap_with_hartke.tsv | 81キー全部の一致・不一致情報 |

再現用コードは親ディレクトリの `audit_andriollo.py`。入力は公開CSVと既存Hartke分類辞書で、分類ラベルと支持を監査する。予測モデルや損失関数を含まない。
