"""Plot observed order retention, its simulation references and the wing breakdown."""
import os
from pathlib import Path
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D

here=Path(__file__).resolve().parent
fonts=Path(os.getenv("CJK_DIR","/usr/share/fonts/opentype/noto"))
def jp(n,bold=False):
    style="Bold" if bold else "Regular"
    return FontProperties(fname=fonts/f"NotoSansCJK-{style}.ttc",size=n)

def table(name):
    return pd.read_csv(here/"results"/(name+".csv"))

ink="#172F43"
gray="#496477"
line="#D6E3E9"
teal="#00756A"
ochre="#BA572A"
steel="#457998"
ref=table("reference").query("stat=='high'").set_index("reference")
wing=table("wing").query("subset=='all' and region=='high'").iloc[0]
s=table("sensitivity").iloc[0]
fig=plt.figure(figsize=(13.7,7.3),facecolor="white")
def label(x,y,msg,sz=11,emph=False,c=ink):
    fig.text(x,y,msg,fontproperties=jp(sz,emph),color=c)
label(.043,.91,"周囲の種構成が大きく違う森林で、同じ２種の上下順は保たれるか",19,True)
label(.044,.852,"新熱帯の15森林　｜　焦点２種を除いた相対捕獲数の重なりが20%以下の森林組を比較",11,False,gray)
fig.add_artist(Line2D([.043,.957],[.812,.812],transform=fig.transFigure,color=line,lw=1.2))
label(.043,.744,"A　森林間での上下順の一致",14,True)
label(.538,.744,"B　翼指比から予想した順序との関係",14,True)
label(.044,.694,"85種対。線は各仮定でのシミュレーションの中央95%。",10,False,gray)
label(.539,.694,"両種の翼指比を使えた50種対。指比の大きい種を上と予想。",10,False,gray)
a=fig.add_axes([.175,.32,.278,.32])
b=fig.add_axes([.691,.32,.241,.32])
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both",colors=gray,length=0,pad=7,labelsize=10)
    ax.set_axisbelow(True)
    ax.grid(axis="x",color=line,lw=.8)
a.set_xlim(31,98)
a.set_xticks([40,50,60,70,80,90])
a.set_ylim(-.53,2.53)
a.set_yticks([2,1,0],["調査内で順位を置換","観測された一致","種ごとに利用率一定"],fontproperties=jp(10))
a.axvline(s.high_mean,ls=(0,(3,3)),lw=1.3,color=teal,alpha=.7)
for num,kind in [(2,"panel_shuffle"),(0,"fixed_upper_totals")]:
    r=ref.loc[kind]
    a.plot([r.q025,r.q975],[num,num],lw=5,color="#adc7d6",solid_capstyle="round")
    a.scatter(r.expected,num,s=53,c=steel,zorder=4)
    a.text(r.expected,num+.20,f"{r.expected:.1f}",ha="center",va="bottom",fontsize=11,color=steel,weight="bold")
a.scatter(s.high_mean,1,s=100,c=teal,zorder=4)
a.text(s.high_mean+3,1,f"{s.high_mean:.1f}",fontsize=14,va="center",color=teal,weight="bold")
a.set_xlabel("上下順の一致得点（点）",fontproperties=jp(10),color=gray,labelpad=11)
b.set_xlim(0,82)
b.set_xticks([0,20,40,60,80])
b.set_ylim(-.62,3.62)
b.set_yticks([3,2,1,0],["両森林で予想と一致","両森林で予想と逆","森林間で上下が逆転","同率を含む"],fontproperties=jp(10))
for y,field,c in zip([3,2,1,0],["both_match","both_oppose","switch","any_tie"],[teal,ochre,steel,"#9BB0BB"]):
    v=wing[field]
    b.barh(y,v,color=c,height=.49)
    b.text(v+1.8,y,f"{v+1e-10:.1f}%",fontsize=11,va="center",color=ink,weight="bold")
b.set_xlabel("種対を等重みにした割合（%）",fontproperties=jp(10),color=gray,labelpad=11)
fig.add_artist(Line2D([.043,.957],[.198,.198],transform=fig.transFigure,color=line,lw=1.2))
label(.044,.133,"同じ順なら100点、逆なら０点、同率を含めば50点。上下順は、各種の捕獲数に占める努力量補正後の上層割合で決めた。",10,False,gray)
label(.044,.078,"A の線は観測値の信頼区間ではない。B は16種を繰り返し比較した探索的集計で、森林ごとの翼形態の変化は測っていない。",10,False,gray)
fig.savefig(here/"order.png",dpi=176,facecolor="white")
plt.close(fig)
