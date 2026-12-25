from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
import pandas as pd

out=Path(__file__).resolve().parent
for font in ("Yu Gothic","Noto Sans CJK JP","Meiryo"):
    if font in font_manager.get_font_names():
        plt.rcParams["font.family"]=font
        break
detail=pd.read_csv(out/"observed_layers.csv").query("method=='capture' and cutoff==5 and diet=='all'")
forest=detail.groupby("forest")[["observed","expected"]].mean()
rel=(100*(forest.observed/forest.expected-1)).sort_values()
main=pd.read_csv(out/"layer_results.csv").iloc[0]
phy=pd.read_csv(out/"phylogenetic_specificity.csv").iloc[0]
fig,(ax,summary)=plt.subplots(1,2,figsize=(10,4.9),gridspec_kw={"width_ratios":[1.05,1.3]},layout="constrained")
for a in (ax,summary):
    a.spines[["right","top","left"]].set_visible(False)
    a.tick_params(axis="y",length=0)
    a.axvline(0,color="#65777b",lw=.8)
ax.hlines(rel.index,0,rel,color="#bbccc8")
ax.scatter(rel,rel.index,c=["#206853" if x>0 else "#955038" for x in rel],s=28,zorder=4)
ax.set_title("同層の異種間で帯域幅がどれだけ違うか",loc="left",fontsize=12)
ax.set_xlabel("森林別の無作為配分からの差（%）")
labels=["上下への無作為配分","系統・体重に従う模擬形質","各層を記録数で重み付け"]
summary.set_yticks([2,1,0],labels)
primary_range=[100*(x/main.expected-1) for x in (main.null025,main.null975)]
summary.plot(primary_range,[2,2],color="#acc0c5",lw=6,solid_capstyle="round")
summary.plot([100*phy.null025,100*phy.null975],[1,1],color="#acc0c5",lw=6,solid_capstyle="round")
points=[100*(main.observed/main.expected-1),100*phy.relative_excess,100*phy.pooled_layer_relative]
summary.scatter(points,[2,1,0],s=45,color="#164e54",zorder=4)
summary.set_ylim(-.45,2.65)
summary.set_xlim(-12,13)
summary.set_xlabel("無作為配分からの差（%）")
summary.set_title("12森林の平均と帰無モデル",loc="left",fontsize=12)
for y,x in zip([2,1,0],points):
    summary.annotate(f"{x:+.1f}%",(x,y),xytext=(0,9),textcoords="offset points",ha="center",fontsize=9)
fig.suptitle("森林の上下層を共有するコウモリの探索音",fontsize=16)
fig.supxlabel("灰線は各帰無モデルの中央95%範囲。点は観測。各種5記録以上の捕獲。",fontsize=9)
fig.savefig(out/"acoustic_capture.png",dpi=160)
