"""Render the two diagnostic plots. Optional: set CJK_DIR to a Noto Sans CJK folder."""
import os
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
import pandas as pd

base=Path(__file__).resolve().parent
results=base/"results"
folder=Path(os.environ.get("CJK_DIR","/usr/share/fonts/opentype/noto"))
def font(size, bold=False):
    variant="Bold" if bold else "Regular"
    return FontProperties(fname=folder/f"NotoSansCJK-{variant}.ttc",size=size)
g=pd.read_csv(results/"genera.csv").sort_values("away_pp",ascending=False)
p=pd.read_csv(results/"prediction.csv")
q=p[p.group=="genus"].set_index("genus").reindex(g.genus)
d=pd.read_csv(results/"sensitivity.csv").set_index("scenario")
p0=p[p.group=="all"].iloc[0]
ink="#172e40"
muted="#486071"
light="#dce6ea"
blue="#087e80"
orange="#bc531c"
fig=plt.figure(figsize=(13.2,6.75),facecolor="#ffffff")
fig.text(.044,.916,"同属種が記録された森林で、利用する層は離れるか",fontproperties=font(20,True),color=ink)
fig.text(.045,.852,"15森林の捕獲記録　｜　属ごとの平均値。点が表す種対数は左に示した。",fontproperties=font(11),color=muted)
a=fig.add_axes([.224,.242,.332,.46])
b=fig.add_axes([.643,.242,.31,.46])
for ax in [a,b]:
    ax.set_ylim(6.6,-.6)
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="x",colors=muted,labelsize=10,length=0,pad=8)
    for i in range(7):
        ax.axhline(i,c=light,lw=.8,zorder=-1)
fig.text(.222,.77,"A　相手から離れる方向の得点",fontproperties=font(13,True),color=ink)
fig.text(.225,.724,"正なら予想と一致　／　13種対",fontproperties=font(10),color=muted)
fig.text(.638,.77,"B　他の森林からの予測誤差",fontproperties=font(13,True),color=ink)
b.scatter([.01,.45],[1.064]*2,s=48,c=[blue,orange],transform=b.transAxes,clip_on=False)
for val,txt in [(.04,"同種の平均"),(.48,"相手の記録別")]:
    b.text(val,1.066,txt,transform=b.transAxes,va="center",color=muted,fontproperties=font(10))
a.set_xlim(-31,24)
a.set_xticks([-30,-20,-10,0,10,20])
a.axvline(0,c=ink,lw=1.2)
b.set_xlim(0,64)
b.set_xticks(range(0,61,10))
for i,r in enumerate(g.itertuples()):
    a.text(-52.6,i,r.genus.capitalize(),style="italic",va="center",color=ink,fontsize=12)
    a.text(-33.8,i,f"{r.n_pairs}対",va="center",ha="right",fontproperties=font(10),color=muted)
    x=r.away_pp
    a.plot([0,x],[i,i],color=blue if x>0 else muted,lw=2.5)
    a.scatter([x],[i],s=65,c=blue if x>0 else muted,zorder=3)
    a.text(x+(1.3 if x>0 else -1.3),i,f"{x:+.1f}".replace("-","−"),ha="left" if x>0 else "right",va="center",fontsize=10,color=ink)
    v=q.loc[r.genus]
    if pd.isna(v.mae_base):
        b.text(30,i,"比較できる森林数が不足",ha="center",va="center",color=muted,fontproperties=font(9),bbox=dict(fc="white",ec="none",pad=2))
        continue
    b.plot([v.mae_base,v.mae_cond],[i,i],color="#7f919c",lw=2)
    for j,(u,c) in enumerate([(v.mae_base,blue),(v.mae_cond,orange)]):
        b.scatter(u,i,s=57,c=c,edgecolor="white",linewidth=.7,zorder=3)
        small=(v.mae_base<v.mae_cond)==(j==0)
        b.text(u+(-1.6 if small else 1.6),i,f"{u:.1f}",ha="right" if small else "left",va="center",fontsize=9.5,color=ink)
a.set_xlabel("方向をそろえた上層捕獲割合の差（ポイント）",fontproperties=font(10),labelpad=9,color=ink)
b.set_xlabel("平均絶対誤差（ポイント）　小さいほど良い",fontproperties=font(10),labelpad=9,color=ink)
fig.text(.045,.086,f"A　属平均は {d.at['main','away_pp']:+.2f} ポイント。上下順が変わると得点も変わる。".replace("-","−"),fontproperties=font(10,True),color=ink)
fig.text(.045,.042,"実測した2種の分離幅の変化とは区別する。",fontproperties=font(9.5),color=muted)
fig.text(.565,.086,f"B　属平均の誤差は {p0.mae_base:.2f} から {p0.mae_cond:.2f} ポイントへ増加。",fontproperties=font(10,True),color=ink)
fig.text(.565,.042,"両条件に各2森林以上ある焦点種を使った。6属11種対。",fontproperties=font(9.5),color=muted)
fig.savefig(base/"congeners.png",dpi=165,metadata={"Software":"BatVertical v43"})
