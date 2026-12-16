"""A two-part data figure. Requires Noto Sans CJK or equivalent for Japanese labels."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.lines import Line2D
import numpy as np, pandas as pd
from common import root,out
names={x.name for x in fm.fontManager.ttflist}
jp=next((x for x in ['Noto Sans CJK JP','Noto Sans CJK SC','Yu Gothic','Hiragino Sans','Meiryo','IPAexGothic'] if x in names),None)
if jp is None:
    print('Japanese font unavailable. CSV results ready. Retain the supplied figure.');raise SystemExit
plt.rcParams.update({'font.family':['DejaVu Sans',jp],'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.edgecolor':'#c6d3db','font.size':11,'xtick.color':'#44596b','ytick.color':'#22384d'})
ink='#142e43';navy='#264b70';sea='#007a79';gold='#bb581b';grid='#dde6eb';note='#425a6b'
fig=plt.figure(figsize=(13,10),facecolor='white')
def txt(x,y,s,size=11,color=ink,b=False,**kw):
    fig.text(x,y,s,fontsize=size,color=color,va='center',weight='bold' if b else 'normal',**kw)
def line(y):fig.add_artist(Line2D([.05,.955],[y,y],transform=fig.transFigure,c=grid,lw=1.25))
def read(k):return pd.read_csv(out/(k+'.csv'))
txt(.05,.961,'BAT VERTICAL DB     /     CAPTURE STUDIES                                      2026.12.16',10,sea,True)
txt(.05,.912,'Amanã では高水期に種間の分離幅が小さかった',23,ink,True)
txt(.05,.869,'Amanã の非冠水林 4 地点を合算した 2007 年の 2 季比較。各季 5 捕獲以上の 9 種が対象。',12,note)
line(.838)
txt(.05,.803,'A    種ごとの上層捕獲割合',14,ink,True)
txt(.57,.803,'B    全 36 種対の分離幅',14,ink,True)
s=read('repeat_species').query("threshold==5 and kind=='season'").sort_values('q_minus_p',ascending=True)
a=fig.add_axes([.239,.485,.257,.254])
for n,r in enumerate(s.itertuples()):
    a.plot([r.y_p,r.y_q],[n,n],lw=2.2,color='#a5b9c6')
    a.scatter(r.y_p,n,edgecolor=gold,facecolor='white',s=72,lw=1.8,zorder=3)
    a.scatter(r.y_q,n,c=sea,s=35,zorder=4)
a.set_yticks(range(9),[x.replace('_',' ').capitalize() for x in s.taxon],fontsize=10.5,fontstyle='italic')
a.tick_params(length=0,pad=7);a.set_xlim(-3,103);a.set_ylim(-.6,8.6);a.set_xticks([0,25,50,75,100])
a.set_xlabel('努力量を補正した上層捕獲割合（%）',labelpad=8,color=note)
a.grid(axis='x',color=grid,lw=.8);a.set_axisbelow(True)
txt(.05,.761,'高水期   4–6月',11,sea,True);txt(.20,.761,'低水期   10–12月',11,gold,True)
fig.add_artist(Line2D([.041],[.761],marker='o',ms=6,transform=fig.transFigure,color=sea))
fig.add_artist(Line2D([.19],[.761],marker='o',ms=7,transform=fig.transFigure,mfc='white',mec=gold,mew=1.6))
d=read('repeat_dyads').query("kind=='season' and threshold==5")
b=fig.add_axes([.628,.485,.302,.25])
b.fill_between([0,100],[0,0],[0,100],color='#edf7f5')
b.plot([0,100],[0,100],ls='--',color='#829aa9',lw=1.2)
b.scatter(d.gap_p,d.gap_q,c=np.where(d.gap_q<d.gap_p,sea,gold),s=42,alpha=.88,edgecolors='white',lw=.7)
b.set_xlim(-2,100);b.set_ylim(-2,100);b.set_xticks([0,25,50,75,100]);b.set_yticks([0,25,50,75,100]);b.tick_params(length=0,pad=6)
b.set_xlabel('低水期の幅（ポイント）',labelpad=8,color=note)
b.set_ylabel('高水期の幅（ポイント）',labelpad=7,color=note);b.grid(color=grid,lw=.7);b.set_axisbelow(True)
txt(.57,.761,'平均は高水期 23.7、低水期 41.1 ポイント',11,note)
b.text(4,88,'高水期に広い  9 組',color=gold,fontsize=10.7)
b.text(98,60,'高水期に狭い  27 組',ha='right',color=sea,fontsize=10.7)
txt(.05,.396,'分離幅は上層捕獲割合の種間差の絶対値。各組の幅の変化は平均 27.7 ポイント。各種を複数の組で共有する。',11,note)
line(.368)
txt(.05,.333,'C    12 森林で、似た種の多い層を避けるか',14,ink,True)
txt(.05,.296,'16 分類キー・95 記録。近い種の捕獲数と上下の偏りを合わせた指標が 0.10 増えたときの、焦点種の上層割合の差。',11,note)
c=fig.add_axes([.34,.144,.485,.115])
e=read('direction_null').query("case=='main' and reference=='shuffle'").set_index('term')
rows=['near_only','near_minus_far','short_minus_long']
labels=['近い 3 種に対する係数','近い 3 種と遠い 3 種の係数差','前腕が短い側と長い側の係数差']
for y,(key,label) in enumerate(zip(rows,labels)):
    v=e.loc[key];c.plot([v.lo,v.hi],[2-y]*2,color='#aabbc8',lw=5,solid_capstyle='round')
    c.scatter(v.observed,2-y,c=navy,edgecolors='white',lw=1,s=100,zorder=5)
    c.text(25,2-y,f'{v.observed:+.2f}',ha='left',va='center',color=ink,weight='bold')
c.axvline(0,lw=1.2,ls='--',color=note);c.set_yticks([2,1,0],labels)
c.set_xlim(-24,24);c.set_ylim(-.5,2.5);c.set_xticks([-20,-10,0,10,20]);c.tick_params(length=0,pad=7)
c.grid(axis='x',color=grid);c.set_axisbelow(True)
txt(.05,.085,'青点は観測値（ポイント）。灰色は形質を 4,999 回入れ替えたときの中央 95% 範囲。効果の信頼区間とは異なる。',10.5,note)
txt(.05,.048,'A・B は 1 森林の季節比較。C は種・調査パネルを調整した森林間比較。飛行高度や競争の因果効果は測定していない。',10.5,note)
fig.savefig(root/'BatVertical_repeats.png',dpi=200)

