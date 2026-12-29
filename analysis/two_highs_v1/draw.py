"""python3 draw.py : results/figure.png"""
import pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'; plt.rcParams['axes.unicode_minus']=False
q=pd.read_csv('results/places.csv'); ink,sub='#191919','#666666'; col=dict(A='#257de0',B='#00b894',C='#f47230'); lab=dict(A='森の中（ヘラコウモリ科、網）',B='森の中（虫食い、録音）',C='林冠の上（虫食い）'); T=[('mass','体の大きさ'),('voice','声の低さ'),('loading','翼面荷重'),('aspect','翼の細長さ'),('finger','第3指÷第5指')]
fig=plt.figure(figsize=(9,8.4),facecolor='white'); ax=fig.add_axes([.235,.15,.72,.6]); fig.text(.05,.965,'森の中では指の骨だけ、林冠の上では体全体',fontsize=21,weight='bold',color=ink,va='top'); fig.text(.05,.905,'その特徴が強い種ほど上にいるか。右ほど強く並ぶ。塗りつぶし＝偶然でない（P<.05）',fontsize=13.5,color=sub,va='top')
for i,(t,n) in enumerate(T):
    y=len(T)-1-i; ax.axhline(y,color='#ececec',lw=1,zorder=0); ax.text(-.2,y,n,ha='right',va='center',fontsize=15,color=ink)
    for p,dy in(('A',.2),('B',0),('C',-.2)):
        r=q[(q.trait==t)&(q.place==p)].iloc[0]; s=r.P<.05; ax.plot([0,r.rho],[y+dy]*2,color=col[p],lw=2,alpha=.45,zorder=1); ax.scatter(r.rho,y+dy,s=130,facecolor=col[p] if s else 'white',edgecolor=col[p],linewidth=2.2,zorder=3); ax.text(max(r.rho,0)+.045,y+dy,f'{r.rho:.2f}'.replace('0.','.').replace('-','−'),fontsize=11.5,color=ink,va='center')
ax.axvline(0,color='#999999',lw=1.2); ax.set_xlim(-.14,1); ax.set_ylim(-.55,len(T)-.45); ax.set_yticks([]); ax.set_xticks([0,.25,.5,.75,1]); ax.tick_params(length=0,labelsize=12,colors=sub); [s.set_visible(False) for s in ax.spines.values()]; ax.set_xlabel('高さとの順位相関（0＝関係なし）',fontsize=13,color=ink)
for j,p in enumerate('ABC'): fig.text(.05+[0,.355,.655][j],.825,'●',fontsize=17,color=col[p],va='center'); fig.text(.08+[0,.355,.655][j],.825,lab[p],fontsize=13,color=ink,va='center')
fig.text(.05,.03,'森の中：18〜20森林の網（49〜68種）と9森林の録音（39〜47種）。林冠の上：5地域（21〜30種、主に欧州）。',fontsize=11.5,color=sub); fig.savefig('results/figure.png',dpi=130)
