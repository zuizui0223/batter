# ヘラコウモリ科の仮説の枠外検定 — 現状（2026-12-23）

v3で「示唆にとどまる」とした仮説（ヘラコウモリ科では指骨比D3/D5が鉛直順位に情報を加える）を、使ったことのない資料で確かめる。
1. 先に [PROTOCOL.md](PROTOCOL.md) を書いてプッシュした（commit a8078444、15:51 JST）。資料の検索・抽出・採点のどれよりも前。
2. そのあと、プロトコルどおりに資料を探した。

## 結果：現時点では検定できない
プロトコルの検索で見つかった候補は25件。内訳は [candidate_log.csv](candidate_log.csv)。

| 判定 | 件数 | 内容 |
|---|---:|---|
| 既に枠内（同じ調査） | 17 | Catuaba、Rio Doce、Pedras Grandes、Morro São Pedro、Salto Morato、Guaribas、Paranapiacaba、San Rafael、Amanã、BDFFP（3件）、Guacharacal、Mocoa、Yurubí、Rex（La Selva/Tiputini）、Dzibilchaltún |
| 条件外 | 4 | 層ごとの数がない（Yucatánの2遺跡は方法ごとの在否のみ）、1層のみ、2種のみ、在否のみ（Guadeloupe） |
| **本文が読めない** | 4 | 下の表 |

統合DBは公開資料をほぼ取り尽くしている。新しい検定に使えるのは、下の4件の本文を手に入れた場合だけ。

| 資料 | 場所 | 規模 | 障害 |
|---|---|---|---|
| Kalko & Handley 2001, *Plant Ecology* 153:319 | ブラジル・ベレン | 1,871頭・49種（地上網と樹冠網で同程度の努力） | 購読誌 |
| Ramlochan & Ansari 2024, *Proc Zool Soc* 77:344 | ガイアナ・Dakama | 312頭・23種（地上網と樹冠網） | 購読誌 |
| Aarhus 2002, 修士論文（UW Stevens Point） | パナマ・La Amistad雲霧林 | 地上網と樹冠網 | PDFの配信元にこのセッションから届かない |
| Scultori da Silva 2010, 修士論文（UNICAMP） | ブラジル・パラナ州 | 679頭・20種（地上から25 mまで） | 本文の公開なし |

4件ともヘラコウモリ科が主体で、H1（指骨比）の検定に向く。

## 用意したもの
- [run_test.py](run_test.py)：プロトコルを固定した実装。
  - 入力は抽出した表のCSV（source_id, landscape_id, taxon, stratum_rank, n_strata, count, effort）。
  - H1、H1の種レベルREML、H2、H3を判定してJSONに出す。
- `dryrun_frame_sources.json`：既に枠内の3資料（Paracou、Pinkaiti、San Rafael）で動かした**コードの動作確認**。検定結果ではないので、解釈には使わない。

## 次に必要なこと
上の4件のPDFが手に入れば、次の順で進める。
1. 表を2回読み取り、一致を確認する。
2. `run_test.py` を1回実行する。
3. プロトコルの判定規則どおりに報告する。

この手順は変更しない。
