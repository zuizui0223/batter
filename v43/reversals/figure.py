"""Draw the descriptive contrasts and the held-forest prediction diagnostic."""
from pathlib import Path
import os
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np

base=Path(__file__).resolve().parent
fonts=Path(os.environ.get("CJK_DIR","/usr/share/fonts/opentype/noto"))
def jp(size,bold=False):
    return FontProperties(fname=fonts/("NotoSansCJK-"+("Bold" if bold else "Regular")+".ttc"),size=size)
ink="#153249"
gray="#465f72"
line="#d5e0e9"
teal="#00796d"
rust="#b44c20"
blue="#487399"
s=pd.read_csv(base/"results/strata.csv").set_index(["sample","groups"])
t=pd.read_csv(base/"results/cv_forest.csv").query("block=='forest' and model=='age_profile'").sort_values("gain",ascending=False)
fig=plt.figure(figsize=(13.6,7.5),facecolor="white")
def text(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,fontproperties=jp(size,bold),color=c)
text(.04,.913,"翼指比と他森林の記録が食い違うとき、どちらの順位になるか",21,bold=True)
text(.041,.854,"10森林・100種対の162件　｜　翼指比の大きい種が上位に逆転 75件　　他森林の順位を維持 79件　　同率 8件",11.6,gray)
for y in (.812,.195):
    fig.add_artist(Line2D([.041,.96],[y,y],transform=fig.transFigure,color=line,lw=1))
text(.041,.75,"A　採餌区分と逆転の割合",14,bold=True)
text(.041,.695,"履歴が１森林だけのときに、区分による差が大きい。",10.8,gray)
text(.523,.75,"B　植生の高さ分布を加えたときの予測の改善",14,bold=True)
text(.523,.695,"系統分岐年代・翼指比差・履歴差のモデルに追加。７森林139件。",10.6,gray)
a=fig.add_axes([.116,.333,.35,.306])
b=fig.add_axes([.634,.333,.30,.306])
for ax in [a,b]:
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both",colors=gray,length=0,pad=6,labelsize=9.3)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color=line,lw=.8)
a.set(xlim=(0,104),ylim=(4.88,-.93),xticks=[0,25,50,75,100])
a.set_yticks([.41,2.10,3.79],["全体","履歴が\n１森林","履歴が\n２森林以上"],fontproperties=jp(10))
for j,(grp,lab,color) in enumerate([("different","異なる",teal),("same","同じ",blue)]):
    for i,k in enumerate(["all","one_history","more_history"]):
        r=s.loc[k,grp]
        y=i*1.69+j*.74
        val=100*r.reverse/r.rows
        a.barh(y,val,height=.61,color=color)
        a.text(val+1.7,y,f"{int(r.reverse)}/{int(r.rows)}",ha="left",va="center",color=ink,fontsize=10,weight="bold")
    a.text(.19+.42*j,1.028,"■  採餌区分が"+lab,transform=a.transAxes,ha="center",fontproperties=jp(9.4,True),color=color)
a.set_xlabel("逆転の割合（％）　分母には同率を含む",fontproperties=jp(10),color=gray,labelpad=7)
b.set(xlim=(-.103,.182),ylim=(6.66,-.66),xticks=[-.05,0,.05,.1,.15])
b.axvline(0,color=gray,lw=1)
b.set_yticks(np.arange(len(t)),[r.target.replace("_"," ").replace("Amana","Amanã")+f"   ({r.n})" for r in t.itertuples()])
for i,x in enumerate(t.gain):
    color=teal if x>0 else rust
    b.barh(i,x,height=.56,color=color)
    b.text(x+np.sign(x)*.005,i,f"{x:+.3f}",ha="left" if x>0 else "right",va="center",fontsize=9.6,color=color,weight="bold")
b.set_xlabel("Brier 損失の減少量（右ほど改善）　括弧内は件数",fontproperties=jp(10),color=gray,labelpad=7)
text(.041,.134,"A　同じ採餌区分の84件中79件は果実食どうし。採餌区分と系統的な近さの影響は切り分けられない。",10.8,ink)
text(.041,.078,"B　１森林ずつ予測して評価。Paracou または Madre Selva を履歴からも除いて一から計算すると、全体の改善は消える。",10.8,ink)
plt.savefig(base/"reversals.png",dpi=160,facecolor="white")
