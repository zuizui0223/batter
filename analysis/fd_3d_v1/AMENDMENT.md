# 計算後の変更（2026-12-30）
最初の声の地図に円形の境目があり、調べると *Lampronycteris brachyotis* の声の長さがDBで 0.11 ms（同じ科の中央値の約10分の1）だった。誤りとみて外し、`trait_niche_map_v1`・`fd_by_function_v1`・`fd_3d_v1` を計算し直した。直す前の結果は各フォルダの `results/before_duration_fix/`。DB本体は直していない。*Trinycteris nicefori* の声の長さも、元の記録が 0.39 と 1.70 ms に割れているが、そのまま使った。`influence.py`（1種ずつ外す）は地図を見た後に足した。
