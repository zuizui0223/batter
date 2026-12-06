# B65A verified source and support results

2026-12-06 JST。原資料の照合完了。主たる判断は
[STAGE_B65A_RESULT_DECISION.md](../../STAGE_B65A_RESULT_DECISION.md) にまとめた。

## 最初に開くファイル

| ファイル | 内容 |
|---|---|
| [result.json](result.json) | 原資料・採否・支持数・停止範囲の機械可読集約 |
| [study_admission_status.csv](study_admission_status.csv) | 固定62研究の全引用と採否。18同一論文、44未確認・保留 |
| [link_source_reconciliation.csv](link_source_reconciliation.csv) | 固定1,917原行の原陽性・名称対応・原行ID |
| [support_gate_counts.csv](support_gate_counts.csv) | 固定対象と既存endpointを分けた成立件数 |
| [verified_exports.zip](verified_exports.zip) | GitHub Actionsから回収した完全な出力76ファイル |

ZIPは元artifactと同じ2,167,626 bytes、SHA-256
`dc47c8591ac70fcc62efeb121b2ee32a7b93c6b46fc59b704287976e67e60a8b`。
`remote_verification_manifest.json` はZIP内の75出力のhash、8コードのhash、
入力artifactのhashを記録する。manifest自体はこの75に含まない。

## ZIP内の構成

| ディレクトリ | 内容 |
|---|---|
| `source/` | 元の40列、原行ID、原陽性、全セルの圧縮CSV、公表対応表、1,917行の照合、未解決・重複・未同定診断 |
| `provenance/` | 原247引用、NeoBat/Azizの引用表、62研究・100network・1,917行の採否、文献比較、出典証拠 |
| `support/` | frozen plant IDs・形質・地理の対応、site/referenceごとの集合、比較候補、元gateの件数 |
| `geography/` | 全原資料のexact-roster bat networks、条件付きL2範囲、S1外の引用 |
| `supplemental8/` | 固定S1外の8出典を別に保持した審査と根拠 |
| `reviews/` | 監査対象コードをimportせずCSVから照合を再構成した独立レビュー |

ここに展開してある主要CSV/JSONは、対応するZIPメンバーのコピーである。
`independent_geography_review.json` と `support_scope_review.md` は追加の独立レビュー。
`original_extraction_replay_comparison.json`、`final_replay_comparison.json` は
別環境との一致・差異を記録する。

最初の書誌候補表には同点の上位3件の順序に由来する389対388行の差があった。
採否、審査済み引用ペア、全29,822ペアの比較表は一致する。
`bibliographic_candidate_tie_diagnosis.json` に全差分を保持した。
候補順位は採否を決めない。

## 固定した解釈

1. 1,917はraw S1行数。unique accepted-name interaction keysは1,895。
2. 原表の正値と名称対応、原論文の一致と調査独立性を別の状態として扱う。
3. strict比較の6種・4属という上限は、現行の名前・分母・食物集合を固定し、
   reference全体をさらに削除する操作に限る。部分行除外や名称修正には一般化しない。
4. 同地点matchingは予測子・独立性確認前の33 pair-site rowsを保持し、
   strict比較の停止を転用しない。
5. 原資料全体の70 study IDsを固定62研究へ加えていない。実測feeding height、
   新たな独立研究の採用、生態学的効果は得ていない。

## 再実行

コードはrepository rootから `prospective/macro_layered_sdm/stage_b65a_*.py`
を実行する。原資料抽出は `stage_b65a_read_original_source.py`、原引用照合は
`stage_b65a_reconcile_sources.py`。重いRDataの読み取りを繰り返さず、
このZIPの`source/`を入力として以下を再現できる。

```bash
python prospective/macro_layered_sdm/stage_b65a_reconcile_original_links.py --root . --out b65a_replay/source
python prospective/macro_layered_sdm/stage_b65a_source_quality.py --out b65a_replay/source
python prospective/macro_layered_sdm/stage_b65a_review_source_exports.py --root . --source b65a_replay/source --out b65a_replay/reviews/independent_source_review.json
python prospective/macro_layered_sdm/stage_b65a_review_additional_sources.py --root . --source b65a_replay/source --provenance b65a_replay/provenance --out b65a_replay/supplemental8
python prospective/macro_layered_sdm/stage_b65a_support_census.py . b65a_replay/support --provenance-ledger b65a_replay/provenance/study_admission_status.csv
python prospective/macro_layered_sdm/stage_b65a_original_geography.py --root . --source b65a_replay/source --geometry recovered/b64_network_sources/level3.geojson --out b65a_replay/geography
```

先にZIPを`b65a_replay/`へ展開する。支持数の再実行には、元のB58F/B63B/B64A
入力ZIPと凍結TDWG geometryも必要で、hashはコードとmanifestに固定されている。
依存、取得元、正確な手順は
`.github/workflows/macro-layered-b65a-source-reconciliation.yml` と
`.github/workflows/macro-layered-b65a-verify-exports.yml` にある。
Actions artifactには期限があるが、このコミット内の結果ZIPと原RDataは
artifactの存続に依存せず保存されている。
