# EXT14 Europe：食性と支持条件の source-only 確認

**PASS。** 元の食性プロフィールと必須支持条件だけを確認した。環境との関係は fit／再採点していない。

- 全 Europe H1 は253セル、食性既知の active taxa は35種。
- 植物成分が正なのは `rousettus_aegyptiacus` だけで、literal diet は `[plant, vertebrate, invertebrate] = [1, 0, 0]`。
- その7セルはすべて既知率0.80未満。既知種数5以上の条件は全7セルで満たす。
- 残る34種の literal diet はすべて `[0, 0, 1]`。したがって必須条件を通る非空の既知種集合では plant mean は厳密に0になる。
- 必須の既知数・coverage条件だけでは222候補セル、34種となる。**元の support.zip の exact H2 parent roster は取得・照合しておらず、この候補数が元の支持数に等しいとは主張しない。**

| Parent ID | Known species | Mapped species | Known coverage |
|---:|---:|---:|---:|
| 11008 | 13 | 18 | 0.7222222222222222 |
| 11009 | 15 | 20 | 0.75 |
| 11010 | 17 | 22 | 0.7727272727272727 |
| 11011 | 18 | 23 | 0.7826086956521739 |
| 11016 | 16 | 21 | 0.7619047619047619 |
| 11369 | 13 | 18 | 0.7222222222222222 |
| 11372 | 15 | 20 | 0.75 |

全 roster の plant allocation が非ゼロでも、conditional plant mean が constant STOP になることは矛盾しない。これは支持条件の違いの説明であり、環境係数の符号や機構の新しい検証ではない。

## Source receipts

- `15977111477/forest_environment_original.csv.gz`: ZIP SHA256 `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`、member SHA256 `55a1342570bf6788d56cc094f4a43d25eda75d983909292d32c3be9f3a05fb77`。
- `15977111477/source_taxon_catalogue.csv`: ZIP SHA256 `61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1`、member SHA256 `4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c`。
- `15909063358/all_bat_range_cache.npz`: ZIP SHA256 `1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f`、member SHA256 `dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8`。
- `15911971675/strategy_source_mapping.json`: ZIP SHA256 `8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213`、member SHA256 `7c6094f4c0332f7b6dd7422bd668bc0e8d6006d970d771193b28368f4318c1e1`。

元実行コードは commit `25fbcc95b37a06d46eba61531d05824dc25ed301`、blob `cd455e83afba854f29e128b330420610ba6965e6`。local copy は末尾LFが1個多く、その1byteを比較時に除くと元blobと完全一致した。source fileは変更していない。

全35種の literal profiles と source digests は `europe_source_sanity.json` に記録した。
