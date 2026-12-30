"""python3 draw.py : results/figure.png"""
import pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'
A0=pd.read_csv('results/A_after.csv'); J=pd.read_csv('results/A_joint.csv').set_index('sample'); B=pd.read_csv('results/B_within_species.csv'); ink,sub='#191919','#666666'; col=dict(detect='#f47230',capture='#257de0',resource='#00b894'); lab=dict(detect='発見（声）',capture='捕獲（指の骨・体重）',resource='資源配置（食べ物の高さ）')
sh=lambda s:A0[A0['sample']==s].drop_duplicates('block').set_index('block').shapley.clip(lower=0).to_dict(); b=B[(B['sample']=='fruit, nets')&(B.predictor=='res15')&(B.held=='rh99+upper_pavd_share')].iloc[0]
R=[('虫食い・林冠の上','種の間の差（27種・5地域）',sh('insect above canopy, rank'),J.null95['insect above canopy, rank']),('果実食・森の中','種の間の差（22種・21森林）',sh('fruit'),J.null95['fruit']),('虫食い・森の中','種の間の差（37種・7森林）',sh('insect inside, rank'),J.null95['insect inside, rank']),('果実食・森の中','同じ種の、森ごとの差（21種・21森林）',dict(resource=b.R2),b.null95)]
fig=plt.figure(figsize=(9,8.6),facecolor='white'); ax=fig.add_axes([.06,.13,.86,.63]); fig.text(.05,.967,'高さの違いを、どこまで説明できるか',fontsize=21,weight='bold',color=ink,va='top'); fig.text(.05,.91,'棒＝説明できた割合。黒い線＝偶然でも出うる上限（95%点）。線を越えたものだけ支持。',fontsize=13,color=sub,va='top')
for i,(n,m,s,q) in enumerate(R):
    y=(len(R)-1-i)*1.0; x=0; T=sum(s.values()); ax.text(0,y+.37,n,fontsize=15.5,weight='bold',color=ink,va='center'); ax.text(.27,y+.37,m,fontsize=12.5,color=sub,va='center')
    for k in('detect','capture','resource'):
        if s.get(k,0)>0: ax.barh(y,s[k]-.003,left=x,height=.36,color=col[k],zorder=2); x+=s[k]
    ax.plot([q,q],[y-.25,y+.25],color=ink,lw=2.6,zorder=4); ok=T>q; ax.text(max(T,q)+.018,y,f'{T:.0%}'+('　偶然の幅を越える' if ok else '　偶然の幅の中'),fontsize=14,weight='bold' if ok else 'normal',color=ink,va='center')
ax.set_xlim(0,.86); ax.set_ylim(-.45,3.6); ax.set_yticks([]); ax.set_xticks([0,.2,.4,.6]); ax.set_xticklabels(['0','20%','40%','60%']); ax.tick_params(length=0,labelsize=12,colors=sub); ax.grid(axis='x',color='#ececec',lw=1); ax.set_axisbelow(True); [z.set_visible(False) for z in ax.spines.values()]
for x,k in zip((.05,.27,.61),('detect','capture','resource')): fig.text(x,.83,'■',fontsize=17,color=col[k],va='center'); fig.text(x+.03,.83,lab[k],fontsize=13,color=ink,va='center')
fig.text(.05,.06,'虫食いの資源配置（餌の虫の高さ）は別に試し、説明できなかった。果実食の資源＝食べる植物の最大高、',fontsize=11,color=sub); fig.text(.05,.03,'森ごとの差では半径15 kmの植物で10 mより上の割合（樹高と葉の分布を揃えた値）。5 kmでは出ない。',fontsize=11,color=sub); fig.savefig('results/figure.png',dpi=130)
