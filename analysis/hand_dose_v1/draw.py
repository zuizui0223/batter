"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue='#191919','#666666','#257de0'
P=pd.read_csv('results/pairs.csv.gz'); r=pd.read_csv('results/dose.csv'); t=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key').digit3_over_digit5
L=pd.concat([P[['survey','food','a','b','height']].rename(columns=dict(a='k',b='o')),P[['survey','food','a','b','height']].assign(height=-P.height).rename(columns=dict(b='k',a='o'))]); m=L.groupby(['survey','food','k']).height.agg(['mean','size']).reset_index(); m['y']=m['mean']*m['size']/(m['size']+1); s=m.groupby(['k','food']).agg(y=('y','mean'),n=('survey','nunique')).reset_index(); s['x']=s.k.map(t); s=s[s.n>=2]; print(len(s),'species in 2+ surveys; r',round(np.corrcoef(np.log(s.x),s.y)[0,1],2)); print(s[s.n>=5].sort_values('x').round(2).to_string())
C={'fruit':('#257de0','果実'),'nectar':('#f47230','蜜'),'animal_glean':('#00a583','葉や地面の獲物'),'aerial':('#9a9a9a','空中の虫')}
fig=plt.figure(figsize=(9,13),facecolor='white'); T=lambda y,q,z=14.5,c=ink,w='bold',x=.05,**k: fig.text(x,y,q,fontsize=z,color=c,weight=w,va='top',**k)
T(.983,'手が違うほど、\n住む高さが分かれる',27,linespacing=1.3); T(.893,'同じ森で同じ食べ方をする2種を比べた。世界の42調査、127種、1,777組。\n手の比＝第3指の長さ ÷ 第5指の長さ（大きいほど細長い手）',12.5,sub,'normal',linespacing=1.5)
T(.828,'手の比が大きい種のほうが、どれだけ上にいるか'); a=fig.add_axes([.08,.60,.87,.185]); a.axhline(0,color=sub,lw=1)
for i,(l,g,h,n) in enumerate(zip(('2%未満','2〜5%','5〜10%','10%以上'),r.gap*100,r.higher*100,r.pairs)): a.bar(i,g,width=.56,color=blue,alpha=(.35,.6,.8,1)[i]); a.text(i,g+1,'%+.0fポイント'%g,ha='center',fontsize=14.5,weight='bold',color=ink); a.text(i,-1.4,l,ha='center',va='top',fontsize=13,color=ink); a.text(i,-4.6,'大きいほうが上 %.0f%%'%h,ha='center',va='top',fontsize=11,color=sub)
a.set_ylim(-7.5,28); a.set_xlim(-.5,3.5); a.axis('off'); T(.597,'2種の手の比の違い',11.5,sub,'normal',x=.5,ha='center')
T(.555,'1種ずつ見ると（2調査以上で調べた86種。ばらつきはある）'); x=.05
for k,(c,l) in C.items(): fig.text(x,.522,'●',fontsize=14,color=c,va='center',family='DejaVu Sans'); q=fig.text(x+.022,.522,l,fontsize=11.8,color=ink,va='center'); fig.canvas.draw(); x=q.get_window_extent().transformed(fig.transFigure.inverted()).x1+.022
b=fig.add_axes([.09,.075,.86,.425]); b.axhline(0,color='#cccccc',lw=1,ls=(0,(4,3)))
for k,(c,l) in C.items(): q=s[s.food==k]; b.scatter(q.x,q.y*100,s=35+16*q.n,color=c,edgecolor='white',lw=1.1,zorder=3,alpha=.95)
fit=np.polyfit(np.log(s.x),s.y*100,1,w=np.sqrt(s.n)); u=np.linspace(s.x.min(),s.x.max(),50); b.plot(u,np.polyval(fit,np.log(u)),color=ink,lw=1.6,zorder=2)
import json
for k,(dx,dy,ha) in json.load(open('labels.json')).items():
    q=s[s.k==k].iloc[0]; n=k.split('_'); b.annotate('%s. %s'%(n[0][0].upper(),n[1]),(q.x,q.y*100),(dx,dy),textcoords='offset points',ha=ha,va='center',fontsize=11,style='italic',family='DejaVu Sans',color=ink,zorder=5)
b.set_xlabel('手の比　→　大きい',fontsize=12,color=sub); b.set_ylabel('同じ食べ方の仲間より　下　←　→　上（ポイント）',fontsize=12,color=sub); b.tick_params(colors=sub,labelsize=10.5,length=0); [v.set_visible(False) for v in b.spines.values()]; b.grid(color='#eeeeee',lw=.8); b.set_axisbelow(True)
fig.savefig('results/figure.png',dpi=120)
