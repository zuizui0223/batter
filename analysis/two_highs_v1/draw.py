"""python3 draw.py : results/figure.png"""
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'; plt.rcParams['axes.unicode_minus']=False
r=pd.read_csv('results/by_region.csv'); o=pd.read_csv('results/consistency.csv').set_index('trait'); ink,sub='#191919','#666666'; col=dict(A='#257de0',B='#00b894',C='#f47230'); lab=dict(A='森の中（ヘラコウモリ科、網）',B='森の中（虫食い、録音）',C='林冠の上（虫食い）'); T=[('finger','第3指÷第5指'),('voice','声の低さ'),('aspect','翼の細長さ'),('loading','翼面荷重'),('mass','体の大きさ')]
fig=plt.figure(figsize=(9,9.4),facecolor='white'); ax=fig.add_axes([.235,.13,.6,.65]); fig.text(.05,.967,'どこでも同じ向きなのは、指の骨だけ',fontsize=21,weight='bold',color=ink,va='top'); fig.text(.05,.914,'1つの点＝1つの森や地域。右にあるほど、その特徴が強い種ほど上にいる。',fontsize=13.5,color=sub,va='top')
g=np.random.default_rng(4)
for i,(t,n) in enumerate(T):
    y=len(T)-1-i; ax.axhspan(y-.44,y+.44,color='#f7f7f7' if i%2 else 'white',zorder=0); ax.text(-1.1,y,n,ha='right',va='center',fontsize=15,color=ink)
    for p,dy in(('A',.24),('B',0),('C',-.24)): d=r[(r.trait==t)&(r.place==p)]; ax.scatter(d.rho,y+dy+g.uniform(-.06,.06,len(d)),s=20+7*d.n,color=col[p],alpha=.8,edgecolor='white',linewidth=1,zorder=3)
    sig=o.P[t]<.05; ax.plot([o.rho[t]]*2,[y-.4,y+.4],color=ink,lw=2.6 if sig else 1.6,ls='-' if sig else (0,(2,2)),zorder=4); ax.text(1.07,y+.1,f'{o.positive[t]} / {o.places[t]}',fontsize=16,weight='bold' if sig else 'normal',color=ink,va='center'); ax.text(1.07,y-.17,'か所で右',fontsize=11,color=sub,va='center')
ax.axvline(0,color='#999999',lw=1.2,zorder=1); ax.set_xlim(-1.03,1.03); ax.set_ylim(-.5,len(T)-.5); ax.set_yticks([]); ax.set_xticks([-1,-.5,0,.5,1]); ax.tick_params(length=0,labelsize=12,colors=sub); [s.set_visible(False) for s in ax.spines.values()]; ax.set_xlabel('高さとの順位相関（縦線＝全体の値。実線は偶然でない）',fontsize=12.5,color=ink)
for j,p in enumerate('ABC'): x=.05+[0,.355,.655][j]; fig.text(x,.835,'●',fontsize=17,color=col[p],va='center'); fig.text(x+.03,.835,lab[p],fontsize=13,color=ink,va='center')
fig.text(.05,.025,'同じ種が複数の場所に出る。偶然かどうかは、種の入れ替えと系統の両方で判定。点の大きさは種数。',fontsize=11.5,color=sub); fig.savefig('results/figure.png',dpi=130)
