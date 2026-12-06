"""Derive FG5 tables, figure and Japanese decision from saved results only."""
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "fg5_results"
R = json.loads((OUT / "result.json").read_bytes())
ARMS = {"raw_ridge": "FG4 raw ridge", "clipped_ridge": "FG5 clipped ridge", "fractional_logit": "FG5 fractional logit"}
JP = {"raw_ridge": "元の線形モデル（FG4）", "clipped_ridge": "旧予測の0〜1補正", "fractional_logit": "fractional logit"}
GUILDS = {"canopy": "樹冠群", "understory": "林内群"}
FRAMES = {"core": "主範囲", "broad": "拡張範囲"}

primary, contrasts, between = [], [], []
for arm, frames in R["arms_mse"].items():
    for frame, data in frames.items():
        for guild, g in data["guilds"].items():
            for contrast, d in g["contrasts"].items():
                contrasts.append({"arm": arm, "frame": frame, "guild": guild, "contrast": contrast,
                                  **{k: v for k, v in d.items() if k != "fold_gains"}, "folds": g["folds"]})
            d = g["contrasts"]["own_vs_opposing_primary"]
            primary.append({"arm": arm, "frame": frame, "guild": guild,
                            "own_mse": g["mean_mse"]["CF_BG_OWN"], "opposing_mse": g["mean_mse"]["CF_BG_OPP"],
                            **{k: v for k, v in d.items() if k != "fold_gains"}, "folds": g["folds"],
                            "both_frame_consistency": R["within_guild_consistency"][arm][guild]["passes_both_geographies"]})
        d = data["between_guild_gain_differences"]["own_vs_opposing_primary"]
        between.append({"arm": arm, "frame": frame, **{k: v for k, v in d.items() if k != "fold_differences"},
                        "understory_favored_folds": sum(v < 0 for v in d["fold_differences"].values()),
                        "folds": len(d["fold_differences"])})
pd.DataFrame(primary).to_csv(HERE / "FG5_primary_comparison.csv", index=False)
pd.DataFrame(contrasts).to_csv(HERE / "FG5_all_contrasts.csv", index=False)
pd.DataFrame(between).to_csv(HERE / "FG5_between_guild_comparison.csv", index=False)
species = []
for arm in ARMS:
    q = pd.read_csv(OUT / f"{arm}_species_fold_mse.csv")
    q["gain"] = q.CF_BG_OPP - q.CF_BG_OWN
    for (frame, guild, bat), z in q.groupby(["frame", "guild", "bat"]):
        species.append({"arm": arm, "frame": frame, "guild": guild, "bat": bat,
                        "mean_gain": float(z.gain.mean()), "relative_gain": float(z.gain.mean() / z.CF_BG_OPP.mean()),
                        "positive_folds": int((z.gain > 0).sum()), "folds": len(z)})
pd.DataFrame(species).to_csv(HERE / "FG5_species_primary.csv", index=False)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, axes = plt.subplots(2, 2, figsize=(12.4, 6.7), sharex=True, sharey=True)
colors = {"raw_ridge": "#687787", "clipped_ridge": "#247F98", "fractional_logit": "#C76523"}
for row, guild in enumerate(GUILDS):
    for col, frame in enumerate(FRAMES):
        ax = axes[row, col]
        ax.axvline(0, color="#303846", lw=1, zorder=1)
        ax.grid(axis="x", color="#E0E5EA", linewidth=.6, zorder=0)
        for y, arm in enumerate(ARMS):
            g = R["arms_mse"][arm][frame]["guilds"][guild]
            d = g["contrasts"]["own_vs_opposing_primary"]
            ax.plot([d["leave_one_fold_min"], d["leave_one_fold_max"]], [y, y], lw=3, color=colors[arm], solid_capstyle="round")
            ax.scatter([d["mean_gain"]], [y], s=65, color=colors[arm], edgecolor="white", linewidth=.7, zorder=4)
            ax.text(.069, y, f'{d["positive_folds"]}/{g["folds"]}', va="center", ha="center", fontsize=10)
        ax.set_title(("Canopy" if guild == "canopy" else "Understory") + " | " + ("Core: 5 folds" if frame == "core" else "Broad: 6 folds"), loc="left", fontweight="bold", pad=14)
        ax.set_xlim(-.02, .074)
        ax.set_ylim(2.6, -.6)
        ax.set_yticks(range(3), ["Raw ridge", "Clipped ridge", "Fractional logit"])
        ax.set_xticks([-.02, 0, .02, .04, .06])
        ax.text(.069, -.58, "+ folds", ha="center", va="bottom", fontsize=9, color="#4D5764")
        if row == 1:
            ax.set_xlabel("Own-food gain in held MSE (opposing minus own)")
fig.suptitle("Mean understory gain persists; geographic consistency depends on the model", x=.03, ha="left", fontsize=14, fontweight="bold")
fig.text(.03, .012, "Dots: mean gain. Lines: range of leave-one-fold mean gains (not confidence intervals). + folds: positive-gain folds.\nSame six species and frozen inputs in every arm. Core and broad frames overlap; they are not independent replications.", fontsize=9, color="#3B4652")
fig.tight_layout(rect=[0, .08, 1, .93], h_pad=2.3, w_pad=2.8)
fig.savefig(HERE / "FG5_primary_gain.png", dpi=180, facecolor="white")
fig.savefig(HERE / "FG5_primary_gain.svg", facecolor="white", metadata={"Date": None})
plt.close(fig)

def table(rows, header):
    return "| " + " | ".join(header) + " |\n| " + " | ".join(["---"] * len(header)) + " |\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in rows)

u_rows = []
for arm in ARMS:
    row = [JP[arm]]
    for frame in FRAMES:
        g = R["arms_mse"][arm][frame]["guilds"]["understory"]
        d = g["contrasts"]["own_vs_opposing_primary"]
        row += [f'{100*d["relative_gain"]:+.2f}%', f'{d["positive_folds"]}/{g["folds"]}']
    row += ["達成" if R["within_guild_consistency"][arm]["understory"]["passes_both_geographies"] else "未達"]
    u_rows.append(row)
new_rows = []
for frame in FRAMES:
    for guild in GUILDS:
        g = R["arms_mse"]["fractional_logit"][frame]["guilds"][guild]
        d = g["contrasts"]["own_vs_opposing_primary"]
        new_rows.append([FRAMES[frame], GUILDS[guild], f'{g["mean_mse"]["CF_BG_OWN"]:.6f}', f'{g["mean_mse"]["CF_BG_OPP"]:.6f}', f'{d["mean_gain"]:+.6f}', f'{100*d["relative_gain"]:+.2f}%', f'{d["positive_folds"]}/{g["folds"]}', f'{d["leave_one_fold_min"]:+.6f}〜{d["leave_one_fold_max"]:+.6f}'])
secondary = []
for tag, name in [("own_vs_background", "自種資源を背景資源に追加"), ("own_vs_same_guild", "自種資源 vs 同群の他種資源"), ("own_conditional_on_opposing", "反対群資源に自種資源を追加"), ("upper_half_given_own_secondary", "自種資源に上半分葉量を追加")]:
    row = [name]
    for guild in GUILDS:
        for frame in FRAMES:
            d = R["arms_mse"]["fractional_logit"][frame]["guilds"][guild]["contrasts"][tag]
            row.append(f'{100*d["relative_gain"]:+.2f}%')
    secondary.append(row)
v = R["verification"]
report = f'''# FG5：樹冠果実食群と林内果実食群のマクロ比較 — 予測範囲の感度検証

2026-12-06 JST。**完了：同じ6種・食性集合・地域分割を維持した追加検証、独立再集計、独立ソルバー照合、GitHub Actions再現。**

## 1. 現在の判断

**林内群の平均では自種の果実資源指標を使う改善が残る。ただし、モデルと解析範囲をまたぐ安定性は未確立であり、樹冠群より林内群の改善が一貫して大きいとは結論しない。**

FG4の「林内群で比較的一貫した改善」という観察を、FG5で限定した。新しいfractional logitでは林内群の平均MSEは主範囲で11.98%、拡張範囲で6.91%改善した。しかし拡張範囲は改善3/6分割で、計算前に固定した4/6以上の基準を満たさない。平均の符号と、どの1分割を除いても平均が正である点は維持される。したがって「信号が消えた」「1分割だけが平均を支えた」とは表現しない。

両方の範囲・両方の有界処理を満たす安定性フラグは **False**。これは記述的な判断基準であり、有意差検定のp値や第1種過誤率ではない。元のFG4ファイルと数値は保持した。

## 2. 林内群：元の結果と追加検証

一次比較は `ΔMSE = 反対群資源モデルのMSE − 自種資源モデルのMSE`。正は自種資源モデルの予測誤差が小さいことを示す。改善率はこの差を反対群モデルのMSEで割ったもので、分布面積の増加率ではない。

{table(u_rows, ["解析", "主範囲の改善率", "正の分割", "拡張範囲の改善率", "正の分割", "両範囲の安定性"])}

安定性は、平均ΔMSE>0、正の分割が3分の2以上、どの1分割を除いても平均ΔMSE>0、のすべてを両範囲で満たす条件。5分割では4以上、6分割では4以上が必要である。重複する主・拡張範囲は独立な再現標本ではない。

旧予測を0〜1に収めるだけで、林内群の絶対的な改善幅は主範囲0.052333→0.026838、拡張範囲0.008695→0.005461に縮小した。減少率は48.7%、37.2%。範囲外予測が元の改善幅を押し上げた部分はあるが、補正後も改善は残る。クリッピングは応答が0〜1なら各点の二乗誤差を必ず減少または維持させるので、その絶対MSE改善自体を生態学的証拠とは扱わない。

クリッピング後の主範囲の相対改善率が28.23%→30.20%になるのは、分母の反対群MSEも減るためである。絶対ΔMSEが強まったことを意味しない。除去誤差の差による分解式は全4条件で検証済み。

## 3. 新モデルの樹冠・林内比較

{table(new_rows, ["範囲", "群", "自種MSE", "反対群MSE", "ΔMSE", "改善率", "正の分割", "1分割除外平均の範囲"])}

表末尾は信頼区間ではなく、1分割ずつ除いた平均の最小・最大である。

樹冠群は主範囲で8.27%悪化し、5分割中4つが負、1分割除外平均もすべて負。一方、拡張範囲では10.33%改善し、その範囲内の基準を満たした。群間差 `樹冠のΔMSE − 林内のΔMSE` は主範囲−0.014822、拡張範囲+0.005695に反転した。拡張範囲の群間差は1分割除外平均も−0.002637〜+0.008958と符号をまたぐ。

クリッピングだけなら林内群優位の記述的基準は両範囲で成立したが、fractional logitでは成立しない。どちらか一方の処理のみを採用して群間順位を確定しない。

林内群の5/5は「群平均が5分割で正」の意味であり、全林内種の改善ではない。種別の補助集計では、主範囲のCarollia brevicaudaの平均ΔMSEは−0.003285であった。これは追加の有意差検定として扱わない。

![一次比較の平均と分割除外感度](FG5_primary_gain.png)

## 4. 副次比較

以下はfractional logit内のMSE改善率。一次比較の基準を変更する根拠には使わない。

{table(secondary, ["比較", "樹冠・主", "樹冠・拡張", "林内・主", "林内・拡張"])}

上半分葉量の追加は樹冠群で両範囲とも悪化し、林内群も主範囲の+5.99%から拡張範囲−10.04%へ反転した。安定した上半分葉量の追加効果は支持しない。自種と同群他種の比較は新モデルの林内群では小さな正の差が出たが、旧モデルと合わせて一般的な種特異性が確立したとは扱わない。

fractional logit内の副次的cross-entropyでは、林内群は主範囲+6.61%・4/5、拡張範囲+2.68%・4/6。樹冠群は主範囲−2.14%・2/5、拡張範囲+7.04%・4/6だった。林内群で好ましい副次指標があっても、一次MSEの拡張範囲3/6という未達を置き換えない。旧線形・クリップ予測のcross-entropyは計算していない。

## 5. 固定した解析条件と解釈限界

- 樹冠群：Artibeus obscurus、Artibeus lituratus、Chiroderma villosum。林内群：Rhinophylla pumilio、Carollia perspicillata、Carollia brevicauda。各3種・2属、計6種・4属。
- 主範囲WGSRPD79–84：25区・1,094親セル、5分割・24評価区。拡張79–85：30区・1,153親セル、6分割・29評価区。group81は学習のみ。
- CF13、背景・自種・反対群・同群資源、上半分葉量、7モデルを維持。食性集合2,302行、出典除外・分類上の保留をそのまま継承。新しい食性文献は加えていない。
- 応答は地図上の分布範囲が各区の親セルに占める割合。面積区→種→地域分割の各段階で等重み。セル数を二項試行数や重みに置き換えていない。
- 0と1を変更せずfractional logitの損失を使い、学習データだけで標準化。切片は無罰則、傾きの固定罰則係数0.05。旧線形モデルと同じ数値の罰則でも、損失が違えば有効な縮小量は同じではない。したがってモデル変更はリンク・損失・正則化の組合せに対する感度であり、境界だけの効果を分離するものではない。

FG5は既知のFG4結果から動機づけた事後的な感度分析である。FG5自身の仕様は新計算前にコミットしたが、独立データによる確認試験や全体研究の事前登録とは表現しない。属と採餌群は交絡し、地理範囲は重複する。植物の自生チェックリストとコウモリの分布地図は、局所の果実供給量・個体数・検出・採餌高さを直接測定していない。有意な因果的な群差や垂直採餌分化の証明には進めない。

方法の一次資料：Papke & Wooldridge (1996), *Journal of Applied Econometrics* 11:619–632（[NBER working paper](https://www.nber.org/papers/t0147)）。端点を含む割合応答を扱う枠組みを用いたが、本解析の固定罰則・小さな空間標本に同論文の無罰則漸近推論を移してはいない。

## 6. 実装・再現・監査

全1,830行（学習1,512・検証318）の入力を独立再構成と照合した。新しいfitは462件、保存予測318行×7モデル、種×分割66組。旧FG4は再fitしていない。新モデルの予測範囲は{v['bounded_probability_min']:.8f}〜{v['bounded_probability_max']:.8f}で、範囲外は0件。

全fitの主Newton勾配∞ノルムは最大{v['newton_max_gradient_inf']:.3e}（基準1e-10）、独立BFGSは最大{v['reference_max_gradient_inf']:.3e}（照合用基準1e-8）。目的関数差は最大{v['solver_max_objective_difference']:.3e}、予測差は最大{v['solver_max_prediction_difference']:.3e}、係数差は最大{v['solver_max_beta_difference']:.3e}で、固定した照合基準をすべて満たした。

ただし**BFGSの通常の成功フラグは462件ともFalse（精度損失status2）**であった。これを成功フラグに書き換えていない。実データ計算前から規定した勾配・目的関数・予測差の数値照合条件をすべて満たすことと、主Newtonがより厳しい基準に収束したことに基づく数値確認である。「両ソルバーが成功終了した」とは記載しない。

別の監査では、保存した主Newton係数から全462件の目的関数・勾配・検証予測を再計算した。最大勾配9.84049515e-11、目的関数の保存値との差1.67e-16、予測差2.78e-16で一致した。BFGSの係数自体は保存していないため、この後段監査でBFGS勾配を係数から再計算したとは主張しない。BFGSについては推定時の照合診断と固定実装を確認した。

人工データで見つかった丸め誤差停止は、実データfit前に限定的な受理条件を追加して解消した。最終勾配基準を緩めず、40/40人工ケースの独立照合後にコードを固定した。実fitの丸め誤差受理は合計{v['newton_total_roundoff_acceptances']}回。停止例と修正前後の監査を保持した。

独立した保存予測からの再集計では種×分割MSE/CE最大差4.44e-16、全群集計・対比最大差2.22e-16。GitHub Actions実行でも結果JSONと保存予測・診断・各損失表はローカルとバイト単位で一致した。NumPyはローカル2.3.5、CI2.2.6、両方Python3.12.16・pandas2.2.3・SciPy1.17.0。

- 仕様コミット：[db10221](https://github.com/zuizui0223/batter/commit/db10221d25d17c4d77eff913d82bc091525e5902)
- 実行コードコミット：[faed8ef](https://github.com/zuizui0223/batter/commit/faed8ef2e92d1f13cbbf418c4937c56c184fe11c)
- 成功した再現実行：[47649414420](https://github.com/zuizui0223/batter/actions/runs/47649414420)
- CI artifact：15987587457、SHA256 `8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739`

## 7. 引き渡しと残る範囲

今回の主目標である「0〜1に収まる予測でも旧FG4の改善が維持されるか」の検証は完了した。一次比較の全数値はFG5_primary_comparison.csv、全副次対比はFG5_all_contrasts.csv、種別補助集計はFG5_species_primary.csv、完全な予測・係数・監査はFG5_results_bundle.zipに保存した。図の線は信頼区間ではない。

残る科学的な限界は属と採餌群の交絡、少数種、局所資源・高さの直接測定の欠如である。追加食性データと未解決分類概念の作業は既存のlater資料に保持し、今回の結果を見て入力を追加する変更は行っていない。
'''
(HERE / "FG5_BOUNDED_RESPONSE_DECISION.md").write_text(report, encoding="utf-8")

local_manifest = json.loads((OUT / "manifest.json").read_bytes())
ci = HERE / "ci_verified"
ci_manifest = json.loads((ci / "manifest.json").read_bytes())
matches = []
for name in local_manifest["files"]:
    a, b = (OUT / name).read_bytes(), (ci / name).read_bytes()
    assert a == b, name
    matches.append({"file": name, "bytes": len(a), "sha256": hashlib.sha256(a).hexdigest()})
assert json.loads((OUT / "result.json").read_bytes()) == json.loads((ci / "result.json").read_bytes())
receipt = {"status": "PASS", "protocol_commit": "db10221d25d17c4d77eff913d82bc091525e5902", "code_commit": "faed8ef2e92d1f13cbbf418c4937c56c184fe11c",
           "run_id": 47649414420, "job_id": 146081798493, "artifact_id": 15987587457,
           "artifact_sha256": "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739", "artifact_bytes": 283497,
           "all_nonmanifest_output_files_byte_identical": True, "files": matches, "result_json_identical": True,
           "local_runtime": local_manifest["runtime"], "ci_runtime": ci_manifest["runtime"],
           "manifest_difference_expected": "NumPy version only; source pins and output hashes match"}
(HERE / "ci_replay_verification.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps({"report": "FG5_BOUNDED_RESPONSE_DECISION.md", "byte_identical_files": len(matches), "primary_rows": len(primary), "all_contrasts_rows": len(contrasts), "species_rows": len(species)}))
