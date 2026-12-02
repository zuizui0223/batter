# 論文に用いる結果の来歴と優先順位（2026年12月2日）

GitHub上の全268ブランチの先端と、公開状態を問わず全103件のPR（open 48、closed 55）を[ブランチ一覧](repository_audit_20261202/heads.tsv)と[PR一覧](repository_audit_20261202/pulls.tsv)に保存した。前回一覧から先端が変わった、または新たに現れた8ブランチを抽出し、主論文候補について結果、入力の由来、反証を照合した。全件を確認したのは参照先とPRのメタデータであり、個々の解析をすべて再実行したわけではない。以下の「独自」は本プロジェクトの比較設計・統合・推定を指す。個人の著者貢献や世界初という優先権はこの履歴から判定できない。

|研究候補|観測・測定・分類の出所|本プロジェクトで行った比較と論文での扱い|
|---|---|---|
|翼と採餌空間（主論文）|Crane等の種別翼資料、既存の音声・体重表、PHYLACINE。元の108種の区分はClaudeが既存ギルド定義から種名に割り当て、25種に不確実の印を付けた。外部分類はJung & Threlfallの既存表。|種を突き合わせ、評価地域と科を学習から外し、翼の増分を体重・系統を保つ帰無分布と比較。出典の異なる分類でも同じ種が重なる。翼測定や採餌行動の一次観測は本研究の成果に数えない。[元分類の記録](https://github.com/zuizui0223/batter/blob/da7195d863031f267c06777978a632fa63f42804/prospective/macro_community_fd/wing_call_transfer/outputs/guild_pgls_108/README.md)|
|分類から森林への転移（主論文の第2問）|欧州の広域記録と植生構造の既存集計、フランスのモニタリングの公表種別係数、北米BatAMP由来の種別応答。元の北米ネットワークの観測を処理した段階は外部観測の再解析。|既存の種別応答と独自の翼スコアを照合。R50は植生の鉛直分布。種の採餌高度を測ったものではない。欧州の地域差は1種除外に敏感。[地域別結果](outputs/global_trait_structure/ADAPTATION_SYNTHESIS.md)|
|全球群集の戦略地理（統合論文の広域比較）|公表分布域と種別形質から作る潜在群集。|7,146セルの群集構成を分類群の交代と結びつけた本プロジェクトのマクロ解析。植生による追加説明の失敗も報告。同じ種の戦略を森林内の上下層記録に対応させた。[広域から森林への検証](functional_layer_manuscript/global_strategy_layers/RESULTS_JA.md)。[V9判定](https://github.com/zuizui0223/batter/blob/327eed1d9c97ee19776a50afdb4264b328d863c1/prospective/macro_community_fd/MACRO_FD_V9_STRATEGY_DECISION_20261127.md)|
|新熱帯の翼測定と果実・森林階層の記録|Ospina-Garcésらの公表種平均は別測定。Porto Supiらの植物利用行列、Silva・Marques・Petersらの捕獲表は各研究者の資料。|新熱帯の25種で開放対林縁の相対翼面荷重差は正だが、2翼指標間の優劣は不支持。開放対狭所とは別比較。他者の単一研究表の再計算やその横断比較は補助資料。森林間で捕獲順位の保持に違いがあり、共通の物理構造勾配は未測定。[翼](outputs/neotropical_wing_loading_validation/DECISION.md)・[森林比較](https://github.com/zuizui0223/batter/blob/89b72bee6781e9e082d985ea46887df29ea6a6a7/prospective/multiforest_capture_strata/CONTEXT_PORTABILITY_DECISION.md)・[果実](https://github.com/zuizui0223/batter/blob/1298d6b8424383ba4a303dcd9cbcb6c2bcff0d0d/prospective/bat_fruit_vertical_resource/DECISION.md)|
|個体の鉛直分布・GPS・3D（main、PR99・100・102・103）|各原研究の追跡・資源・ステレオ観測や既発表データ。mainは新規の捕獲・装着を行っていないと明記。|個体識別の帰無比較、追跡の再解析、座標検証、観測モデルには独自の仕事がある。個体内の再現性と種間の適応は別の問い。七面鳥の月別GPSも本稿の証拠に含めない。[出典と倫理](https://github.com/zuizui0223/batter/blob/059c98fb5b6249655b688c11a68cb4335edc859d/manuscript/SOURCE_ETHICS_PROVENANCE_V0_3_3.md)・[PR99](https://github.com/zuizui0223/batter/pull/99)・[PR100](https://github.com/zuizui0223/batter/pull/100)・[PR102](https://github.com/zuizui0223/batter/pull/102)・[PR103](https://github.com/zuizui0223/batter/pull/103)|
|物理的空隙と森林利用の新候補|Müller・Froidevauxの公表表・モデル、新たなデータ提供元の取得記録。|元論文の係数、表からの再集計、資料の取得確認を区別。空隙の新しいマクロモデルは適合できていない。[物理境界](https://github.com/zuizui0223/batter/blob/75289d0e3813d265ddf13f98875eb07a9695663c/prospective/physical_airspace_boundary/DECISION.md)・[取得判定](https://github.com/zuizui0223/batter/blob/89b72bee6781e9e082d985ea46887df29ea6a6a7/prospective/airspace_continuity_macro/FINAL_GATE_RECEIPT.json)|

## 次の目標と今回の到達点

同じ地域内で複数の科がそれぞれ開放種と狭所種を含む条件をそろえ、科内での翼と採餌区分の対応が繰り返されるかをマクロ比較する。先に比較可能な科・種対・重複を数える。既存データを使った初回点検では比較可能なのはヒナコウモリ科のみ。元分類の延べ31対は異なる29対（19種）、外部分類の延べ27対は異なる26対（13種）。同じ向きで両分類に共通する組合せは12対だった。これは保存した予測の標本構成の診断である。[再集計](pair_support_census.py)・[科別の予測診断](https://github.com/zuizui0223/batter/blob/da7195d863031f267c06777978a632fa63f42804/prospective/macro_community_fd/wing_call_transfer/outputs/guild_transfer_audit/DECISION.md)

次の資料選定は、形態を判定材料にしていない行動由来の種別分類を優先し、形態との照合前に出典・対象種・区分規則を固定する。さらに少なくとももう一つの科に同地域内の両区分がそろうことを確認して初めて、複数科での反復を評価できる。鉛直ニッチを主張する段階では、森林ごとの観測努力を考慮した上下層の種別利用を別応答として要する。現行稿は粗い採餌区分への予測と、その森林構造への転移限界で完結させる。
