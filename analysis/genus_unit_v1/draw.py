"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,gray,org='#191919','#666666','#257de0','#b9b9b9','#f47230'
D=pd.read_csv('../apparent_coexistence_v1/results/rows.csv'); D=D[(D.world=='New')&(D.n>=10)]; u=D.groupby(['genus','key']).agg(up=('post','mean'),f=('forest','nunique')).reset_index(); k=u.genus.value_counts(); u=u[u.genus.isin(k.index[k>=3])]; o=u.groupby('genus').up.mean().sort_values().index
fig=plt.figure(figsize=(9,13.2),facecolor='white'); T=lambda y,s,z=14,c=ink,w='normal',x=.05,**k: fig.text(x,y,s,fontsize=z,color=c,weight=w,va='top',**k)
T(.983,'種は増えても、\n暮らし方は増えない',27,w='bold',linespacing=1.3); T(.895,'中南米を中心とする28の森。暮らし方＝使う高さ × 食べ方',13,sub)
T(.858,'仲間が1種増えると、森の暮らし方はいくつ増えるか（31の森）',14.5,w='bold'); a=fig.add_axes([.34,.735,.6,.095]); a.axvline(0,color=sub,lw=1)
for y,(l,m,lo,hi,c) in enumerate((('新しい属の種',.29,.16,.43,blue),('もういる属の種',-.04,-.23,.20,gray))): a.barh(-y,m,height=.5,color=c,zorder=2); a.plot([lo,hi],[-y,-y],color=ink,lw=1.6,zorder=3); a.text(.47,-y,'%+.2f'%m,fontsize=17,weight='bold',va='center',color=ink); a.text(-.3,-y,l,ha='right',va='center',fontsize=13.5,color=ink)
a.set_xlim(-.28,.58); a.set_ylim(-1.5,.5); a.axis('off')
T(.708,'森から種を減らすと、暮らし方はどれだけ残るか',14.5,w='bold'); b=fig.add_axes([.34,.585,.6,.095])
for y,(l,m,c) in enumerate((('属ごとに1種だけ残す',98,blue),('同じ数だけ無作為に残す',91,gray))): b.barh(-y,100,height=.5,color='#efefef'); b.barh(-y,m,height=.5,color=c); b.text(103,-y,'%d%%'%m,fontsize=17,weight='bold',va='center',color=ink); b.text(-3,-y,l,ha='right',va='center',fontsize=13.5,color=ink)
b.set_xlim(0,122); b.set_ylim(-1.5,.5); b.axis('off'); T(.583,'どちらも平均15.6種 → 11.1種に減らした場合',11.5,sub,x=.34)
T(.548,'同じ属の種は、だいたい同じ高さにいる（丸1つが1種）',14.5,w='bold'); c=fig.add_axes([.26,.075,.68,.435]); J=dict(carollia='Carollia\n（果実）',myotis='Myotis\n（空中の虫）',dermanura='Dermanura\n（果実）',phyllostomus='Phyllostomus\n（雑食）',artibeus='Artibeus\n（果実）',sturnira='Sturnira\n（果実）',platyrrhinus='Platyrrhinus\n（果実）',uroderma='Uroderma\n（果実）',molossus='Molossus\n（空中の虫）')
for y,g in enumerate(o): q=u[u.genus==g]; col=org if g=='phyllostomus' else blue; c.plot([0,1],[y,y],color='#eeeeee',lw=1,zorder=0); c.plot([q.up.min(),q.up.max()],[y,y],color=col,lw=5,alpha=.3,solid_capstyle='round',zorder=1); c.scatter(q.up,[y]*len(q),s=45+22*q.f,color=col,edgecolor='white',lw=1.2,zorder=3); c.text(-.05,y,J.get(g,g.capitalize()),ha='right',va='center',fontsize=12,color=ink,linespacing=1.25)
y=list(o).index('phyllostomus'); c.text(.34,y+.3,'例外：3種で高さが分かれる',ha='center',va='center',fontsize=11,color=ink)
c.set_xlim(-.03,1.03); c.set_ylim(-.6,len(o)-.4); c.axis('off'); fig.text(.28,.062,'← 下の階だけ',fontsize=12,color=sub,va='top'); fig.text(.92,.062,'上の階だけ →',fontsize=12,color=sub,va='top',ha='right'); fig.text(.05,.03,'丸が大きいほど、多くの森で調べた種。3種以上が調べられた属だけを示す。線は95%の範囲。',fontsize=10.5,color=sub,va='top')
fig.savefig('results/figure.png',dpi=120)
