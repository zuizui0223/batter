"""Render frozen FG6 scores; no model fitting or selection."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / 'fg6_results'
OUT = ROOT / 'deliverables'
OUT.mkdir(exist_ok=True)
r = json.loads((RESULTS / 'result.json').read_text())
ci = json.loads((ROOT / 'FG6_CI_REPRODUCIBILITY.json').read_text())
assert ci['status'] == 'PASS' and ci['all_nonmanifest_outputs_identical']
ARMS = r['arm_order_for_descriptive_decomposition']
LABELS = {
    'baseline6': 'A  Saved FG5: six species',
    'munster6': 'B  + Munster primary records',
    'updated6': 'C  + Scoped author mapping',
    'expanded7_common6': 'D  Original six, seven-species pools',
    'expanded7': 'D  Full seven species (primary)',
}
JLABELS = {
    'baseline6': 'A：従来6種・従来食性',
    'munster6': 'B：6種＋Munster食性記録',
    'updated6': 'C：B＋出典限定の学名対応',
    'expanded7_common6': 'Dの既存6種部分：7種の資源集合を維持',
    'expanded7': 'D全体：7種の主解析',
}
FRAMES = {'core': '基本範囲79–84', 'broad': '拡張範囲79–85'}
GUILDS = {'canopy': '樹冠群', 'understory': '林内群'}

rows = []
all_contrasts = []
folds = []
for arm in ARMS:
    for frame, data in r['arms_mse'][arm].items():
        for guild, g in data['guilds'].items():
            c = g['contrasts']['own_vs_opposing_primary']
            rows.append(dict(arm=arm, frame=frame, guild=guild, species_n=len(g['species']),
                             own_mse=g['mean_mse']['CF_BG_OWN'], opposing_mse=g['mean_mse']['CF_BG_OPP'],
                             gain=c['mean_gain'], relative_gain=c['relative_gain'], positive_folds=c['positive_folds'],
                             fold_n=g['folds'], leave_one_fold_min=c['leave_one_fold_min'],
                             leave_one_fold_max=c['leave_one_fold_max'],
                             passes_both_geographies=r['within_guild_consistency'][arm][guild]['passes_both_geographies']))
            for contrast, v in g['contrasts'].items():
                all_contrasts.append(dict(arm=arm, frame=frame, guild=guild, contrast=contrast,
                                          **{k: vv for k, vv in v.items() if k != 'fold_gains'}))
            for level2, gain in c['fold_gains'].items():
                folds.append(dict(arm=arm, frame=frame, guild=guild, held_level2=level2, gain=gain))
primary = pd.DataFrame(rows)
primary.to_csv(OUT / 'FG6_primary_comparison.csv', index=False)
pd.DataFrame(all_contrasts).to_csv(OUT / 'FG6_all_mse_contrasts.csv', index=False)
pd.DataFrame(folds).to_csv(OUT / 'FG6_primary_fold_gains.csv', index=False)

p = pd.read_csv(RESULTS / 'expanded7_species_fold_mse.csv', dtype={'level2': str}, float_precision='round_trip')
p['gain'] = p.CF_BG_OPP - p.CF_BG_OWN
species = p.groupby(['frame', 'guild', 'bat'], sort=True).agg(
    gain=('gain', 'mean'), own_mse=('CF_BG_OWN', 'mean'), opposing_mse=('CF_BG_OPP', 'mean'),
    positive_folds=('gain', lambda v: int((v > 0).sum())), fold_n=('gain', 'size')).reset_index()
species.to_csv(OUT / 'FG6_species_primary_gains.csv', index=False)
decomp = pd.DataFrame(r['sequential_gain_decomposition'])
decomp.to_csv(OUT / 'FG6_gain_decomposition.csv', index=False)

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.spines.left': False, 'svg.hashsalt': 'FG6-frozen-20261206'})
colors = {'core': '#2c6795', 'broad': '#d16b24'}
fig, axes = plt.subplots(1, 2, figsize=(13.8, 6.0), sharex=True, sharey=True)
for ax, guild, title in zip(axes, ['understory', 'canopy'], ['Understory guild', 'Canopy guild']):
    ax.axhspan(3.62, 4.38, color='#eef4f6', zorder=0)
    ax.axvline(0, color='#66717c', lw=1.0, zorder=0)
    for frame, offset, marker in [('core', -.11, 'o'), ('broad', .11, 's')]:
        q = primary[primary.guild.eq(guild) & primary.frame.eq(frame)].set_index('arm').loc[ARMS]
        # A leave-one-fold range can be asymmetric, but it contains the full mean.
        x = q.gain.to_numpy()
        lo = q.leave_one_fold_min.to_numpy()
        hi = q.leave_one_fold_max.to_numpy()
        assert np.all(lo <= x) and np.all(hi >= x)
        ax.errorbar(x, np.arange(5) + offset, xerr=np.vstack([x - lo, hi - x]),
                    fmt=marker, ms=6, color=colors[frame], lw=1.8, capsize=3,
                    label=('Core 79–84' if frame == 'core' else 'Broad 79–85'))
    ax.set_title(title, loc='left', fontweight='bold', fontsize=13, pad=13)
    ax.grid(axis='x', color='#e5e8eb', lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel('Primary gain: opposing MSE − own MSE', labelpad=11)
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.3f'))
axes[0].set_yticks(np.arange(5), [LABELS[a] for a in ARMS])
axes[0].invert_yaxis()
axes[0].legend(loc='lower left', frameon=False, ncol=2, bbox_to_anchor=(0, -.31))
axes[1].tick_params(axis='y', left=False)
axes[0].tick_params(axis='y', length=0, pad=9)
fig.suptitle('FG6 | Fixed food-source and seven-species extension', x=.04, ha='left', fontsize=17, fontweight='bold')
fig.text(.04, .905, 'Positive gain favors each bat species’ own food resources. Shaded row: primary expanded panel.', fontsize=11, color='#424b55')
fig.text(.04, .04, 'Bars show means after omitting each held region; they are descriptive ranges, not confidence intervals.\nEqual weights: areas within species, species within guild, held regions within frame. No FG4/FG5 refits.', fontsize=9, color='#535c66')
fig.subplots_adjust(left=.295, right=.98, top=.82, bottom=.25, wspace=.15)
fig.savefig(OUT / 'FG6_primary_gain.png', dpi=190, facecolor='white')
fig.savefig(OUT / 'FG6_primary_gain.svg', facecolor='white', metadata={'Date': None})
plt.close(fig)

keys = ['new_study_gain_change', 'author_reassessment_gain_change', 'resource_pool_gain_change', 'species_composition_gain_change', 'total_gain_change']
names = ['Added primary study  A→B', 'Scoped author mapping  B→C', 'Expanded resource pools  C→D common six', 'Species composition  D common six→D full', 'Total change  A→D full']
fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.1), sharey=True, sharex=True)
for ax, frame in zip(axes, ['core', 'broad']):
    q = decomp[decomp.frame.eq(frame) & decomp.guild.eq('understory')].iloc[0]
    vals = np.array([q[k] * 1000 for k in keys])
    bars = ax.barh(np.arange(5), vals, height=.52,
                   color=[colors[frame]] * 4 + ['#4b5664'])
    ax.axvline(0, color='#7b838b', lw=.9)
    ax.axhline(3.5, color='#bec6ce', lw=.8)
    ax.set_xlim(-4.0, 4.2)
    for i, v in enumerate(vals):
        inside = v < -1.2
        ax.text(v + (.12 if inside else (.10 if v >= 0 else -.10)), i,
                f'{v:+.3f}', va='center', ha='left' if inside or v >= 0 else 'right',
                color='white' if inside else 'black', fontsize=10)
    ax.set_title('Core 79–84' if frame == 'core' else 'Broad 79–85', loc='left', fontweight='bold', fontsize=12)
    ax.grid(axis='x', color='#e6e9ec', lw=.7)
    ax.set_axisbelow(True)
    ax.set_xlabel('Change in absolute primary gain (× 10⁻³ MSE)', labelpad=10)
axes[0].set_yticks(np.arange(5), names)
axes[0].tick_params(axis='y', length=0)
axes[0].invert_yaxis()
fig.suptitle('Understory | What changed between the old and expanded analyses?', x=.035, ha='left', fontsize=15, fontweight='bold')
fig.text(.035, .89, 'The four signed components add exactly to the total. This is an analysis-change decomposition, not causal mediation.', fontsize=10, color='#414b56')
fig.subplots_adjust(left=.35, right=.98, top=.78, bottom=.20, wspace=.10)
fig.savefig(OUT / 'FG6_gain_decomposition.png', dpi=190, facecolor='white')
fig.savefig(OUT / 'FG6_gain_decomposition.svg', facecolor='white', metadata={'Date': None})
plt.close(fig)

def md_table(headers, body):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---'] * len(headers)) + ' |'] +
                     ['| ' + ' | '.join(map(str, row)) + ' |' for row in body])

mainrows = []
for frame in ['core', 'broad']:
    for guild in ['canopy', 'understory']:
        q = primary[primary.arm.eq('expanded7') & primary.frame.eq(frame) & primary.guild.eq(guild)].iloc[0]
        mainrows.append([FRAMES[frame], GUILDS[guild], f'{q.own_mse:.6f}', f'{q.opposing_mse:.6f}',
                         f'{q.gain:+.6f}', f'{q.relative_gain*100:+.2f}%', f'{q.positive_folds}/{q.fold_n}',
                         f'[{q.leave_one_fold_min:+.6f}, {q.leave_one_fold_max:+.6f}]'])
armrows = []
for arm in ARMS:
    parts = []
    for frame in ['core', 'broad']:
        q = primary[primary.arm.eq(arm) & primary.frame.eq(frame) & primary.guild.eq('understory')].iloc[0]
        parts.extend([f'{q.gain:+.6f} ({q.relative_gain*100:.2f}%)', f'{q.positive_folds}/{q.fold_n}'])
    armrows.append([JLABELS[arm], *parts, '通過' if r['within_guild_consistency'][arm]['understory']['passes_both_geographies'] else '不通過'])
drows = []
for label, key in zip(['新しい食性研究', '出典限定の学名対応', '7種の資源・比較集合', '種構成', '合計'], keys):
    values = []
    for frame in ['core', 'broad']:
        q = decomp[decomp.frame.eq(frame) & decomp.guild.eq('understory')].iloc[0]
        values.append(f'{q[key]:+.9f}')
    drows.append([label, *values])
srows = []
for bat in ['rhinophylla pumilio', 'carollia perspicillata', 'carollia brevicauda', 'sturnira tildae']:
    values = []
    for frame in ['core', 'broad']:
        q = species[species.frame.eq(frame) & species.bat.eq(bat)].iloc[0]
        values.append(f'{q.gain:+.6f} ({q.positive_folds}/{q.fold_n})')
    srows.append([bat.capitalize(), *values])

report = '''# FG6 結果票：樹冠・林内の果実食を分けたマクロ比較

## 結論と現在地

**7種・5属への拡張が完了し、林内果実食群は、両方の地理範囲で固定済みの記述的一貫性基準を通過した。樹冠群は通過しなかった。林内群の利得が樹冠群より大きいという群間差は、地域を一つ外したときに逆転するため、基準を通過していない。**

この結果は地理的保留による予測比較であり、統計的有意差や因果的な摂食階層効果を意味しない。FG5の既知の結果を踏まえた探索的拡張として扱う。従来のFG4/FG5の結論とファイルは変更していない。

### 1. 今回固定した対象と比較

樹冠群は *Artibeus obscurus*, *A. lituratus*, *Chiroderma villosum* の3種・2属。林内群は *Rhinophylla pumilio*, *Carollia perspicillata*, *C. brevicauda* に **Sturnira tildae** を加えた4種・3属である。ギルド分類は原資料の明示的な種別記録による。属内の他種への自動拡張はしていない。

主解析Dは7種の全体で固定した。Aは保存済みFG5、Bは同じ6種へのMunster2011の陽性食性記録追加、CはBへの出典限定の *Solanum asperum* Rich. 対応、Dの既存6種部分はDの予測をそのまま抜き出した対照である。後者にも7種で作った資源・背景集合を維持し、6種集合で作り直していない。

基本範囲79–84は25植物地理区・1,094親セル、評価5保留地域。拡張範囲79–85は30地理区・1,153親セル、評価6保留地域。81は従来どおり学習専用。応答は地図上の分布が各地理区の親セルを覆う割合であり、個体数・検出補正した出現率ではない。面積や親セル数を重みには使っていない。

CF13環境変数、罰則0.05、学習データ内の標準化、fractional logit、7モデルはFG5と同じ。自種食物は各種自身の外部文献に基づく食物植物、対向群食物は反対のギルドの種別食物指標の等重み平均である。背景植物資源をどちらの比較モデルにも入れる。

### 2. 7種主解析の数値

主指標は **ΔMSE = 対向群食物モデルのMSE − 自種食物モデルのMSE**。正なら自種の食物資源を用いた方が予測誤差が小さい。相対利得は、この差を対向群モデルのMSEで割った値である。

''' + md_table(['地理範囲','群','自種MSE','対向群MSE','ΔMSE','相対利得','正の地域','1地域除外後の平均範囲'], mainrows) + '''

固定した一貫性基準は、平均ΔMSE>0、正の保留地域が2/3以上（4/5または4/6）、どの1地域を外しても平均ΔMSE>0、を両範囲で満たすこと。これは事前固定した**記述的基準**であり、p値でも信頼区間でもない。林内群は通過、樹冠群は不通過。林内群の拡張範囲では82と85が小さな負の利得であり、全地域で正とは記述しない。

![各比較の主利得](FG6_primary_gain.png)

### 3. 何の追加で結論が変わったか

''' + md_table(['林内群の比較','基本範囲ΔMSE（相対）','正の地域','拡張範囲ΔMSE（相対）','正の地域','両範囲の基準'], armrows) + '''

新しい研究の食性記録だけを加えたBで、拡張範囲の正の地域数が3/6から4/6になり、両範囲の基準を通過した。したがって、通過の成立は新種の追加やS. asperumの学名対応を必要としていない。学名対応の再評価C−Bは、両範囲とも林内群の平均利得をわずかに下げた。7種化の種構成項は基本範囲では利得を下げ、拡張範囲では上げた。

下表はAからD全体までの変化を、相対パーセントではなく絶対ΔMSEで分解したもの。4項の和は総変化に一致する。

''' + md_table(['変更要因','基本範囲のΔMSE変化','拡張範囲のΔMSE変化'], drows) + '''

**比較利得の増加を、そのまま自種モデルの精度改善と読み替えない。** A→Bの基本範囲では自種MSEが0.000182下がる一方、対向群MSEは0.003118上がった。拡張範囲では自種MSEも0.000440上がったが、対向群MSEが0.002932上がったため相対的な優位が増した。追加食性がどの比較モデルに作用したかを分けて解釈する必要がある。

![林内群の変化の分解](FG6_gain_decomposition.png)

### 4. 群間差・各種・副次比較

樹冠利得−林内利得は基本範囲−0.017365、拡張範囲−0.001314で、平均の向きはどちらも林内優位。しかし拡張範囲の1地域除外後の差は−0.010203〜+0.005558。84を外すと正に変わるため、**「林内群の利得が樹冠群を安定して上回る」という固定基準は不通過**である。群内の自種対対向群比較と、ギルド間の効果差を区別する。

林内4種はいずれも平均利得が両範囲で正。ただし各種の全保留地域が正とは限らない。

''' + md_table(['林内種','基本範囲ΔMSE（正の地域）','拡張範囲ΔMSE（正の地域）'], srows) + '''

副次的なfractional cross-entropyでも林内群の相対利得は基本7.17%（4/5地域が正）、拡張4.97%（5/6が正）。ただし主判定はMSEに固定している。同じギルドの他種食物との比較では平均利得は約2.8%と小さく、拡張範囲で正の地域は2/6にとどまる。主結果を「全ての代替食物モデルを一貫して上回る」と広げない。

相対上半分の葉量を自種食物モデルに追加したとき、林内群は基本範囲で+3.83%、拡張範囲で−17.62%。樹冠群は−45.10%、−18.15%。したがって、この結果から葉量の垂直配分がギルド差を説明するとは結論しない。全7モデル・6対比・全5比較の数値は保存表に含める。

### 5. 食性・学名・数値検証と再現性

Munster2011の一次表全体は51陽性コウモリ–植物組で、44組の植物名が対応し、7組のP. gaudichaudianumは未解決である。このうち従来6種に一致するのは24組（対応21・未解決3）、拡張7種に一致するのは34組（対応30・未解決4）。いずれも地理的保留前の記録数であり、未解決名を解決率の分母に残した。ブラジルの研究全体を、ブラジルを保留する84の両foldから除外した。導入植物Rubus rosifoliusの観察も保持するが、原生分布のみの資源指標と区別した。

S. tildaeはMunster追加だけでは保留82の解決率11/14=78.57%で不適格だった。既存のBPR158記録にある著者名付きS. asperum Rich.を、C. perspicillataとS. tildaeの正確な2行だけで再分類すると（新しい観察の追加ではない）、12/14=85.71%になり、他の全保留地域も80%以上、原生分布を持つ食物種3以上という元の基準を満たした。閾値を下げていない。

この対応は原著の学名著者・標本保管記述に基づく歴史的な出典名概念である。現在の標本再同定を確認したものではない。S. grandiflorumの既存の出典概念・原生分布指標との整合性保留と、P. gaudichaudianumの著者対応保留は維持した。S. asperumの扱いがFG3から再評価されたことも記録している。7種という範囲はこの運用上の条件に依存する。

入力・手順をコミットしてからS. tildaeの応答を読み、コードも実行前に固定した。全5,795設計行、1,007保留予測行、1,463論理モデル評価を保持。実際の新規fitは1,067、FG5からの厳密再利用342、FG6内の厳密再利用54。FG4/FG5のモデル再fitは0である。

保存診断を含むNewtonの最大勾配ノルム9.724×10⁻¹¹、参照BFGSは6.492×10⁻⁹、2解法の最大予測差1.285×10⁻⁷で全固定数値基準を通過した。BFGSの最適化終了フラグは全てprecision lossを示し、成功フラグに置き換えていない。実際の勾配・目的関数・係数・予測の照合で数値解を認証した。新規fitは両解法の係数を保存し、従来FG5の参照係数が保存されていない点も明示した。

別環境のCIでも完走し、manifestを除く22ファイルがバイト単位で一致した。入力、集計、係数の独立監査記録は同梱する。7種5属でも属とギルドは完全に交絡し、地理範囲も重複する。植物の原生分布チェックリストは局所の果実量や摂食高を直接測っていない。この分析段階で確定できるのは、指定した代理指標・種集合・地理範囲の予測比較までである。

## 再現の入口と証拠

- 固定手順：`FG6_RESOURCE_EXTENSION_PROTOCOL.md`、コミット `e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9`。
- 実行コード：`fg6_resource_extension.py`、コミット `02b065f3d423ca3620bb484e2acc0bdd521aae73`。
- コードSHA256：`6a21c786060df6fb81d8377510001c6e2f06cdc101c939c0fab41216782e835c`。
- 凍結入力SHA256：`f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e`。
- [成功したCI実行](https://github.com/zuizui0223/batter/actions/runs/47653853108)、artifact15989656818、SHA256 `1c8d46c2fdffd7225d1de09b1e1930833a1c91de181a14e427fa3e0215af4147`。
- 全数値：`fg6_results/result.json`、`held_predictions.csv`、`fit_diagnostics.csv`、`fitted_parameters.json`。独立再集計と係数監査はそれぞれ`score_review/`、`numerical_review/`。
- 食性支持・閾値：`frozen_inputs/species_fold_support.csv`、`external_food_sets.csv`、`updated_source_ledger.csv`。原典別の監査は`food_audit/`と`roster_audit/`、再構築監査は`input_independent_review/`。
- S. asperum原著：[Uieda & Vasconcellos-Neto、原版PDF](https://www.scielo.br/j/rbzool/a/GQ3CtvLySWqntgwzrgRgWLJ/?format=pdf&lang=pt)、[IPNI818335-1](https://www.ipni.org/n/818335-1)。著者名、保管記述、対応範囲の根拠は`FG6_INPUT_RULE_REASSESSMENT.md`。

図の区間は保留地域を一つずつ外した平均の範囲であり、信頼区間ではない。四項分解は解析変更の内訳であり、生物学的な因果分解ではない。
'''
(OUT / 'FG6_RESULT_JA.md').write_text(report)
manifest = {'source_result_sha256': hashlib.sha256((RESULTS / 'result.json').read_bytes()).hexdigest(),
            'render_code_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'no_refits': True,
            'files': {p.name: {'bytes': p.stat().st_size, 'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
                      for p in sorted(OUT.iterdir()) if p.is_file() and p.name != 'deliverables_manifest.json'}}
(OUT / 'deliverables_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(json.dumps({'files': len(manifest['files']), 'primary_rows': len(primary), 'all_contrast_rows': len(all_contrasts),
                  'species_rows': len(species), 'report_bytes': (OUT / 'FG6_RESULT_JA.md').stat().st_size}))
