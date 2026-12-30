"""python3 draw.py : results/figure.png"""
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'
A=pd.read_csv('results/matrix.csv').set_index(['trait','axis']); B=pd.read_csv('results/domains.csv').set_index(['trait','domain']).Holm; ink,sub='#191919','#666666'
T=[('voice_low','声が低い','感じる'),('voice_long','声が長い','感じる'),('finger','中指が長い','動く'),('aspect','翼が細長い','動く'),('loading','翼面荷重が高い','動く'),('mass','体が大きい','要る餌の量')]
X=[('rain','乾いた\n土地',-1,'climate'),('cold_winter','寒い\n冬',1,'climate'),('flies','ハエ・カが\n少ない',-1,'food type'),('food_height','高い植物\nの実',1,'food height'),('in_forest','森の中で\n高い',1,'height used'),('above_canopy','林冠の\n上',1,'height used')]
fig=plt.figure(figsize=(9,11),facecolor='white'); fig.text(.05,.975,'機能的形質ごとに、\n表すニッチの軸が違う',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.32); fig.text(.05,.872,'世界のコウモリ。数字は順位相関（科の中、または同じ場所の中）',fontsize=13.5,color=sub,va='top')
ax=fig.add_axes([.255,.15,.715,.565]); ax.set_xlim(-.5,5.5); ax.set_ylim(5.5,-.5); ax.axis('off')
for i,(t,l,g) in enumerate(T):
    for j,(a,n,s,d) in enumerate(X):
        r,p=A.rho[t,a]*s,A.P[t,a]; h=B[t,d]; f='#f0f0f0'; c,w='#8a8a8a','normal'
        if p<.05 and h<.05: f,c,w='#257de0','white','bold'
        elif p<.05: f,c,w='#b7d4f6',ink,'normal'
        ax.add_patch(plt.Rectangle((j-.47,i-.45),.94,.9,color=f,lw=0)); ax.text(j,i,f'{r:+.2f}'.replace('-','−') if abs(r)>=.005 else '0',ha='center',va='center',fontsize=17,color=c,weight=w)
    ax.text(-.62,i-.1,l,ha='right',va='center',fontsize=15.5,color=ink,weight='bold'); ax.text(-.62,i+.24,g,ha='right',va='center',fontsize=11.5,color=sub)
for j,(a,n,s,d) in enumerate(X): ax.text(j,-.58,n,ha='center',va='bottom',fontsize=13.5,color=ink,linespacing=1.25)
for x0,x1,l in((0,1,'気候'),(2,2,'餌の種類'),(3,3,'餌の高さ'),(4,5,'使う高さ')): ax.plot([x0-.45,x1+.45],[-1.33,-1.33],color='#bdbdbd',lw=1.5,clip_on=False); ax.text((x0+x1)/2,-1.42,l,ha='center',va='bottom',fontsize=14,weight='bold',color=ink)
for x,f,l in((.05,'#257de0','支持（24検定を補正）'),(.40,'#b7d4f6','補正前だけ支持'),(.68,'#f0f0f0','支持なし')): fig.patches.append(plt.Rectangle((x,.103),.028,.017,transform=fig.transFigure,facecolor=f,edgecolor='none')); fig.text(x+.038,.111,l,fontsize=12.5,color=ink,va='center')
n=A.species.unstack(); fig.text(.05,.062,f"種の数：気候{int(n.loc['finger','rain'])}〜{int(n.loc['mass','rain'])}、虫{int(n.loc['finger','flies'])}〜{int(n.loc['mass','flies'])}、植物の高さ{int(n.loc['voice_low','food_height'])}〜{int(n.loc['mass','food_height'])}、森の中{int(n.in_forest.min())}〜{int(n.in_forest.max())}、林冠の上{int(n.above_canopy.min())}〜{int(n.above_canopy.max())}\n翼面荷重と気候の関係は、体の大きさをそろえると支持されない。林冠の上は欧州の録音が中心。",fontsize=11.5,color=sub,va='center',linespacing=1.6); fig.savefig('results/figure.png',dpi=125)
