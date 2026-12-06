# B65A — 原資料の照合完了と、固定比較の成立条件

2026-12-06 JST。対象は prospective macro resource / vertical programme。

**原ZIPの受領、原陽性記録への照合、全62研究の書誌復元、既存資料との重複確認、固定した比較条件での支持数確認を完了した。** 原資料が取得できないという以前の障害は解消した。

固定S1の厳密な果実幅 portfolio 比較は、同一論文18件を除外すると **57 anchors / 6 focal bats / 4 genera / 13 reference units** で、既定の10種・5属を満たさない。これは現行の名前対応、S1内の被覆率分母、network/referenceごとの食物集合を固定した判定であり、原資料全体や将来の名称修正まで含む不可能性の証明ではない。新しい生態学的効果、p値、モデル、独立な検証研究の採用はない。

主要データは [results/b65a/README.md](results/b65a/README.md)、全76ファイルの再実行出力は [verified_exports.zip](results/b65a/verified_exports.zip) にある。

## 1. 原資料と既存資料の重複

受領した外側ZIPは13,162,410 bytes、内側の原配布ZIPは13,162,238 bytes。内側のSHA-256はカタログの `9104befc86f96058e88b74f0a204d8a6055197c95b97079a87dc29beea400033` と一致し、両ZIPのCRC検査を通過した。原RData、原参考文献CSV、オブジェクトの意味を確認するためのRスクリプトは、元のバイト列で `sources/b65a/` に保存した。

原RDataはデータとして読み、保存されている関数や原論文の解析は実行していない。28オブジェクトを列挙し、16関数は名前と型のみを記録した。参考文献CSVはMacRomanで厳密に復号し、原バイト列とUTF-8版を両方保持した。

247件の原bibliography keyに、固定S1の62 study IDsがすべて存在した。ただし引用文は61種類であり、study IDの数は独立調査数ではない。

| 62 study IDsの判定 | 件数 | 解釈 |
|---|---:|---|
| 既存資料と同一論文 | **18** | NeoBat 13件、Aziz 5件。新規の独立検証から除外 |
| 同一論文の一致なし、調査独立性未確認 | 36 | 一致が見つからないだけでは独立と認定しない |
| 異なる論文間の同一調査疑い | 4 | 調査時期・場所・資料系譜の確認が残る |
| 同じ引用文を持つIDの衝突 | 2 | 引用と地点・年の整合が未解決 |
| 新資料内の調査共有疑い | 2 | 独立した調査として未採用 |

同一論文18件は **23 networks / 667 raw S1 rows** に対応する。旧来の著者・年だけの14候補に加え、Dos Reis 1983、Kalko BCI、Olea-Wagner 2007、M_SD_013の一致を原引用で確認した。異なる出典表記や翻訳タイトルは新しい調査を意味しない。

Castano 2018とLozano-Rios 2013は同じ引用文を持つが、原地点と単年情報が異なる。文献キーの衝突なのか、調査共有なのかは未解決のため、2件の独立調査とも1件の同一調査とも確定していない。支持数は、両IDを分けて残す条件と、同じ引用成分をまとめる条件の両方で確認し、主要な不足判定は変わらなかった。

証拠：[研究別採否](results/b65a/study_admission_status.csv)、[1,917行の出典台帳](results/b65a/link_publication_admission.csv)、[審査済みの引用ペア](results/b65a/reviewed_source_pairs.csv)。詳細な原引用、NeoBat 169文献、Aziz 312 bibliography lines、全29,822文献ペアの診断は出力ZIPに保持した。文献類似度は候補抽出の補助であり、独立性の採否や生態学的効果ではない。

## 2. 固定S1の原陽性記録への対応

固定S1は **1,917 raw Excel rows / 100 networks / 62 study IDs** のまま維持した。network・study・bat受容名・WCVP植物名の組では **1,895 unique keys** であり、22行の追加重複がある。元のExcel行番号は全行保持している。

| 原記録との対応 | S1原行 | Unique keys |
|---|---:|---:|
| 公表対応表で一意に原陽性を確認 | **1,860** | **1,839** |
| 原陽性はあるが動物名の対応が多義 | 50 | 49 |
| 公表対応表では原ペアに未一致 | 6 | 6 |
| 公表対応表ではゼロのみ一致、未解決 | 1 | 1 |
| 合計 | **1,917** | **1,895** |

動物名は公表S3のsemicolon区切りalias、植物名は公表S2の対応表を使った。`Sturnira ludovici` が `S. ludovici` と `S. hondurensis` の両方へ対応するため、50行を一意な種同定として扱えない。原陽性が存在することと、現在の種名への対応が確定することを分けた。

残る7行には同じbat/network内の原陽性候補がある。3行は `Solanum rudepannum` / `rude-pannum`、1行は `Copaifera langsdorfii` / `langsdorffii` の綴り差。3行はHodgkison 2001のS1 `Ficus ribes` に対する原 `Ficus scortechinii` 候補で、公表対応表による変換を確認できない。新しいaliasは採用していない。ゼロだけ一致した1行にも別綴りの陽性候補があるため、**ゼロが陽性リンクに混入したとは断定しない**。

100 networksの6項目、計600 metadata comparisonsでは、差はCurióとEspíritoのS1側文字化け2件だけだった。地点・国の原列名は直感と異なり、原 `locality.id` が地点、原 `locality` が国である。数値座標・単年・study IDに不一致はなかった。

原表のゼロは不在や非利用として使用しない。固定100 networksの全動物について、同じ原IDペアに正値とゼロが併存するキーがraw表で33、植物同定済み表で17ある。原陽性に対応するS1の69行には原 `plant.native.status="introduced"` があり、その値も保存した。これを別資料のnative-area判定へ置き換えていない。

証拠：[行別照合](results/b65a/link_source_reconciliation.csv)、[品質診断](results/b65a/source_quality_report.json)、[独立した再構成レビュー](results/b65a/independent_source_review.json)。

## 3. 比較ごとの成立状況

### 3.1 厳密なcross-reference portfolio比較

既存B58Pの最低条件は20 ordered anchors、10 focal bats、10 references、5 focal genera。各bat/siteは対象形質を持つ3 accepted plant IDs以上、qualified plant namesに対する被覆率50%以上を要する。比較する集合の共有植物を認めない元の条件を維持した。

同一論文18件だけを全体除外し、残りは未確認でも別referenceとして残した場合：

| 形質 | Anchors | Focal bats | 属 | Reference units | 判定 |
|---|---:|---:|---:|---:|---|
| 果実幅・主比較 | **57** | **6** | **4** | 13 | 種数・属数不足 |
| 種子幅 | 15 | 3 | 3 | 5 | 不足 |
| 植物の最大樹高 | 64 | 7 | 4 | 13 | 種数・属数不足 |
| 果実幅＋種子幅 | 15 | 3 | 3 | 5 | 不足 |
| 3形質すべて | 15 | 3 | 3 | 5 | 不足 |

ここでいう上限は、**現行のS1名対応、S1内の分母、site/reference food portfoliosを固定し、追加の操作をreference全体の除外に限った条件付き上限**である。残るreferenceの食物集合は変わらないため、新しいanchorは生じない。

行や地点を部分的に除くと共有植物が消え、新しいdisjoint comparisonが成立することがある。名称修正、campaign再編、原資料からの追加、分母変更に対して、この上限は保証されない。したがって停止するのは上記の固定候補比較であり、機能的関係そのものの不存在を結論しない。[条件の独立レビュー](results/b65a/support_scope_review.md) に根拠を記録した。

S1は原Fricke資料のtrait-selected derivativeであり、ここで使う分母は全原観測の食物被覆率ではない。S2の“network plant name”も、未解決例ではRDataのliteral labelと一致しない。原資料を加えた機能比較は今回計算していない。

### 3.2 同地点の機能的matchingは別に扱う

果実幅の同地点比較は、上記18件を除いても **33 pair-site rows / 14 bats / 6 genera / 15 reference units** があり、件数だけなら既定条件を満たし得る。ただしCOMBINE体重・B57翼形態への厳密対応、地点・調査独立性が未確認である。今回のstrict portfolio stopをこの別endpointに転用しない。効果は計算していない。

### 3.3 属レベルの食物同一性とmacro地理

B63Bの別endpointについて、出典独立性・位置精度の採用前の固定S1候補は、714 link rows、241 bat/network units、414 same-network pair rows。pairは15 bats / 44 raw study IDs / 57 networks / 14 L3 / 5 L2を含む。これらは独立反復でも、正解対入替えの効果でもない。

固定S1のPhyllostomidae全体は1,706 raw rows、71 bats、92 networks、54 study IDs、座標が一意に対応する範囲で18 L3 / **6 L2**。macro用途の8 L2条件に届かない。この地理条件はB58Pの機能比較条件へ追加していない。

数値と条件：[support_gate_counts.csv](results/b65a/support_gate_counts.csv)、[conditional_support_counts.json](results/b65a/conditional_support_counts.json)。B58P元コードには固定59種やPhyllostomidaeという追加gateはない。本照合の外部対象をPhyllostomidaeと明示し、元59名との共通集合は別診断として保持した。異なる科を追加して元の対象や地域数を広げていない。

## 4. 原資料全体は固定S1と分けて回収

同じB54の1,141種rosterに原動物名をexact normalized matchし、原 `value > 0` を抽出した。名称の現代的な分割・別名を新たに認定していない。

| 全原資料のexact-roster bat census | raw `net.long0` | 植物同定済み `net.long` |
|---|---:|---:|
| 陽性原行 | 3,040 | **2,091** |
| Unique network × animal.id × plant.id | 3,017 | **2,070** |
| 追加重複行 | 23 | 21 |
| Accepted plant名欠落行 | 949 | 0 |
| 原bat名 | 99 | 94 |
| Networks | 110 | 109 |
| Study IDs | 70 | 70 |

raw表から植物名欠落949行を除くと、同定済み2,091行と全40原列のmultisetが一致する。2,091行を独立なリンク2,091件と呼ばず、原IDペアの2,070と区別する。現代名を使うS1の92 batsと原名94をそのまま差分種数にはしない。

Phyllostomidaeの原同定済み記録は1,876行 / 1,855 unique原IDペア / 72原bat名 / 100 networks / 61 study IDs。凍結したTDWG geometryによる割当は21 L3 / **7 L2（79–85）**。Lou 2007とSilva Oliveira 2018は点のL3を未割当のまま残した。原記載国を正しいとする条件では、前者Guatemalaの可能L2は80、後者Brazilの全5候補L3はすべてL2 84であり、既存7群に新たな群は加わらない。これは国情報による可能範囲の上限であり、地点精度の補完ではない。

rosterに一致しないbat-genus候補も別に保存した。同定済み表では272行・14原名、raw表では370行・16原名であり、新しいL2は見つからなかった。種・独立性の採用には使っていない。

S1外の追加8 study IDsは、[別台帳](results/b65a/additional_eight_studies.csv) に保持した。

| 追加study ID | 判定 |
|---|---|
| Mikich 2002、Passos 2003 | NeoBatのBPR101、BPR120と同一論文 |
| Bollen 2000 | 実引用はBollen 2002学位論文。Azizの同一研究系との調査共有を保留 |
| M_SD_022 | 鳥類を扱う章に対応する不透明な出典ID。bat記録の由来とPassosとの調査共有を保留 |
| Brito 2010、Moraes Weber 2011、Munster 2008、Sanchez 2012 | 同一論文一致なし、調査独立性未確認 |

M_SD_022とPassosはともに29陽性行だが、原animal・plant・valueの共通組は20であり、全記録が同一とは言わない。追加8件を固定62研究に混ぜて独立性や効果を増やしていない。

原metadataのyearは単年であり、調査開始・終了、努力量、個体ID、実際のcrop/feeding heightは得られない。植物最大樹高や捕獲層を採食高さへ読み替えない。

## 5. 再実行の証拠と終了状態

| 実行 | Code commit | 結果 |
|---|---|---|
| 原RData抽出・全引用照合：run 47651408432 | `fd45d5a007d72800af12985c134350d98d24eda2` | 2 jobs成功 |
| CSV照合・独立再構成・追加8件・支持数・地理：run 47652612403 | `0a00d305eee54003a70679df966964d1f118f8e3` | 全step成功 |

最終artifactは2,167,626 bytes、SHA-256 `dc47c8591ac70fcc62efeb121b2ee32a7b93c6b46fc59b704287976e67e60a8b`。75出力ファイルと8コードのhashを検証した。比較した74ファイル中73がバイト単位で一致し、残る追加8件summaryは入力パスだけが異なる。値と入力hashは一致した。

最初のbibliography replayでは補助候補表の同点上位3件の順序が環境間で変わり、389行と388行の差があった。全29,822ペア、審査済みペア、62研究の採否、集計は一致する。採否は審査JSONによって決まり、補助候補表の順位差から変更されない。この差を隠して全ファイル一致とは報告しない。詳細は出力一覧のreplay comparisonとtie diagnosisに残した。

**B65Aの原資料照合と条件付き支持数の確認を終了する。** 既存の陰性結果、固定S1のstrict support stop、macro地理の不足、実測採食高さの欠落は維持する。全機能比較が不可能とは扱わない。将来、既存endpointの外部再現を行う場合は、独立性・名称・調査単位を解決した対象集合と元の条件を先に固定する必要がある。今回の未解決行を都合よく除外したり、別endpointへ切り替えたりして結果を救済しない。

出典：Fricke & Svenning original data, [Dryad DOI](https://doi.org/10.5061/dryad.44j0zpcbx)、[原論文 DOI](https://doi.org/10.1038/s41586-020-2640-y)。使用した実体とhashは `sources/b65a/source_receipt.json`、公表クロスウォークの実体は `sources/b64c/` に固定されている。
