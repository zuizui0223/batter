"""Plot observed order retention and the exploratory history-by-trait contrast."""
import os
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

here=Path(__file__).resolve().parent
fonts=Path(os.environ.get("CJK_DIR","/usr/share/fonts/opentype/noto"))
def jp(size,bold=False):
    return FontProperties(fname=fonts/("NotoSansCJK-"+("Bold" if bold else "Regular")+".ttc"),size=size)

ink="#173149"
gray="#465f72"
line="#d9e5ea"
teal="#00776a"
rust="#b44e24"
blue="#3b6d93"
data=pd.read_csv(here/"results/pairs.csv")
margin=pd.read_csv(here/"results/margin.csv").iloc[1:].reset_index(drop=True)
fig=plt.figure(figsize=(13.6,7.3),facecolor="white")
def text(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,fontproperties=jp(size,bold),color=c)

text(.041,.918,"翼指比の差と、別の森林でも保たれる上下順",21,bold=True)
text(.042,.853,"新熱帯15森林・34種　｜　各種の上層捕獲割合を努力量で補正し、同じ調査で捕まった２種の順位を比較",11,gray)
for y in (.81,.183):
    fig.add_artist(Line2D([.042,.959],[y,y],transform=fig.transFigure,color=line,lw=1.15))
text(.042,.746,"A　翼指比が離れた種対の順位は安定するか",13.5,bold=True)
text(.042,.692,"287種対を指比差の小さい順に４群に分けた。",10.5,gray)
text(.536,.746,"B　他森林の履歴と翼が同じ方向を示すか",13.5,bold=True)
text(.537,.692,"他森林での上下差別に、履歴の順序が当たるかを比較した。",10.5,gray)
a=fig.add_axes([.086,.335,.368,.285])
b=fig.add_axes([.646,.335,.297,.285])
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both",colors=gray,length=0,pad=6,labelsize=9.5)
    ax.set_axisbelow(True)
q=data.groupby("quartile").score.agg(["mean","size"])
xs=np.arange(4)
a.set_xlim(-.6,3.6)
a.set_ylim(0,105)
a.set_yticks([0,25,50,75,100])
a.grid(axis="y",color=line,lw=.8)
a.bar(xs,q["mean"],width=.63,color=[blue]*3+[teal])
for x,y in zip(xs,q["mean"]):
    a.text(x,y+3,f"{y:.1f}",ha="center",color=ink,weight="bold",fontsize=11)
a.set_xticks(xs,[s+"\n"+str(n)+"種対" for s,n in zip(["小","第２群","第３群","大"],q["size"])],fontproperties=jp(9.5))
a.set_xlabel("第３指長／第５指長の種間差（絶対値）",fontproperties=jp(10),color=gray,labelpad=7)
a.set_ylabel("森林間の一致得点（点）",fontproperties=jp(10),color=gray,labelpad=7)
b.set_xlim(19,106)
b.set_xticks([25,50,75,100])
b.set_ylim(3.65,-.65)
b.grid(axis="x",color=line,lw=.8)
b.axvline(50,ls=(0,(3,3)),lw=1,color="#97aebe")
b.set_yticks(xs,["０〜10未満","10〜25未満","25〜50未満","50〜100"],fontproperties=jp(10))
b.set_xlabel("履歴による予測の一致得点（点）",fontproperties=jp(10),color=gray,labelpad=12)
text(.553,.637,"差（ポイント）",9,gray)
text(.69,.637,"●　方向が一致",10,teal,True)
text(.812,.637,"◆　方向が逆",10,rust,True)
for i,r in margin.iterrows():
    b.plot([r.opposed,r.same],[i,i],color="#b4c7d1",lw=2.7,zorder=2)
    for v,c,m,s in [(r.opposed,rust,"D",-1),(r.same,teal,"o",1)]:
        b.scatter(v,i,s=62,c=c,marker=m,zorder=3)
        b.text(v+s*2.9,i,f"{v:.1f}",ha="left" if s>0 else "right",va="center",fontsize=10.2,weight="bold",color=c)
text(.042,.119,"一致100点、逆転０点、同率50点。A は２森林ずつの比較を種対内で平均した。指比差が最大の群では72対中56対が２森林のみ。",10,gray)
text(.042,.064,"B は評価森林を外して得た履歴に上下差がある734件。方向が一致した572件と逆だった162件に分け、元の種対の重みで集計した。",10,gray)
fig.savefig(here/"stability.png",dpi=175,facecolor="white")
plt.close(fig)
