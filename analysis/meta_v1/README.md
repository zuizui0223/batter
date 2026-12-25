# meta_v1 — リポ内の森林をまとめた統合解析（2026-12-25）

1つの森を1つの研究とみなし、種の特徴と上層割合の順位相関を森ごとに出して統合する。外部データの追加なし。

- `build_inputs.py` → `inputs/`（森×種の表、52地点の使い道と除外理由）
- `analyse.py` → `results/`（統合値、頑丈さ、小さい森の偏り、森ごとの値）
- `order_check.py` → `results/order_check.csv`（並びの再現を、森ごとに種を入れ替える厳しい検定で確認）

限界：同じDBを繰り返し使っている。検定計画の事前登録はしていない。文献探索の記録がないので、厳密な意味のメタ解析ではない。

`build_inputs.py` だけはDB v9（sqlite、リポには置いていない）が要る：`BATTER_DB=/path/to/batter_vertical_integrated_v9.sqlite python3 build_inputs.py`。`inputs/` は同梱しているので、`analyse.py` 以降はDBなしで動く。
