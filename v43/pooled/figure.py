"""Draw the paired forest errors and the post hoc distance check."""
import os
from pathlib import Path
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.font_manager import FontProperties

path=Path(__file__).resolve().parent
fonts=Path(os.getenv("CJK_DIR","/usr/share/fonts/opentype/noto"))
def jp(n,bold=False):
    style="Bold" if bold else "Regular"
    return FontProperties(fname=fonts/f"NotoSansCJK-{style}.ttc",size=n)

ink="#152e42"
gray="#425d70"
line="#d7e3e8"
teal="#00766c"
rust="#b45025"
f=pd.read_csv(path/"results/forest.csv").sort_values("change")
s=pd.read_csv(path/"results/carollia_distance.csv")
fig=plt.figure(figsize=(13.2,7.25),facecolor="white")
def label(x,y,msg,sz=11,emph=False,c=ink):
    fig.text(x,y,msg,fontproperties=jp(sz,emph),color=c)
label(.042,.92,"同属種の記録を加えると、上層捕獲割合の予測は改善するか",19,True)
label(.043,.863,"平均絶対誤差の変化（ポイント）　｜　同種の他森林平均を基準とし、負の値は誤差の減少を示す",11,False,gray)
label(.042,.779,"A　28種の森林別の結果",14,True)
label(.546,.779,"B　Carollia perspicillata の距離別の結果",14,True)
label(.043,.729,"改善したのは15森林中5森林。平均誤差は0.61ポイント増えた。",10,False,gray)
label(.548,.729,"同じ10森林を評価し、学習に使える森林を変えた。",10,False,gray)
a=fig.add_axes([.174,.186,.304,.495])
b=fig.add_axes([.585,.231,.354,.388])
for ax in (a,b):
    ax.spines[:].set_visible(False)
    ax.tick_params(axis="both",colors=gray,length=0,pad=5,labelsize=9.5)
    ax.set_axisbelow(True)
a.set_xlim(-1.96,3.38)
a.set_xticks([-1,0,1,2,3])
a.set_ylim(14.65,-.65)
a.set_yticks(range(len(f)),[n.replace("_"," ").replace("Amana","Amanã").replace("MorroSaoPedro","Morro São Pedro") for n in f.forest])
a.axvline(0,c=ink,lw=1)
for i,x in enumerate(f.change):
    c=teal if x<0 else rust
    a.plot([0,x],[i,i],color=c,lw=2.6,solid_capstyle="round")
    a.scatter(x,i,s=34,c=c,zorder=3)
    a.text(x+(.105 if x>0 else -.105),i,format(x,"+.2f").replace("-","−"),ha="left" if x>0 else "right",va="center",fontsize=8.7,color=c)
a.set_xlabel("誤差の変化（ポイント）",fontproperties=jp(10),color=gray,labelpad=9)
b.set_xlim(-80,2170)
b.set_ylim(-2.68,.10)
b.set_xticks(s.radius_km)
b.set_yticks([-2.5,-2,-1.5,-1,-.5,0])
b.grid(axis="y",color=line,lw=.7)
b.axhline(0,color=ink,lw=.95)
b.plot(s.radius_km,-s.gain,"o-",c=teal,lw=2.5,ms=6.5)
b.plot(s.radius_km,-s.mean_gain_same_n,"s--",c=gray,lw=1.6,ms=5,mfc="white")
for i,r in enumerate(s.itertuples()):
    if i in [0,3,4]:
        b.text(r.radius_km+10,-r.gain+(.14 if i else -.2),f"−{r.gain:.2f}",ha="center",color=teal,fontsize=10,fontweight="bold")
    if i in [3,4]:
        b.text(r.radius_km,-r.mean_gain_same_n-.21,f"−{r.mean_gain_same_n:.2f}",ha="center",color=gray,fontsize=9.5)
b.set_xlabel("学習から除く範囲の半径（km）",fontproperties=jp(10),labelpad=9,color=gray)
b.set_ylabel("誤差の変化（ポイント）",fontproperties=jp(10),labelpad=8,color=gray)
b.legend(b.lines[1:],["近い森林を除く","同じ数を無作為に除く"],frameon=False,loc="lower center",bbox_to_anchor=(.47,1.016),ncol=2,prop=jp(9.4),handlelength=2,columnspacing=1.1,borderaxespad=0)
label(.044,.04,"A は各森林内で種を等重みとした。B は前の解析で改善が見られた1種の追加検討。無作為除外は同数の学習森林を選ぶ全組み合わせの平均。",9,False,gray)
fig.savefig(path/"partners.png",dpi=157,metadata={"Software":"BatVertical"})
