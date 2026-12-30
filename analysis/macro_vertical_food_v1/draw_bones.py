"""python3 draw_bones.py : results/figure_bones.png (bats only)"""
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'
s=pd.read_csv('results/bats_only_species_added.csv',index_col=0).dropna(subset=['finger','value']); s['x'],s['m']=np.exp(s.finger),np.exp(s.value); ink,sub='#191919','#666666'
fig,A=plt.subplots(2,1,figsize=(9,12),facecolor='white'); fig.subplots_adjust(left=.1,right=.95,top=.785,bottom=.095,hspace=.4)
fig.text(.05,.975,'中指が相対的に長いコウモリほど、\n高い植物の実を食べる',fontsize=22,weight='bold',color=ink,va='top',linespacing=1.35); fig.text(.05,.882,'1つの点＝1種。大きい点ほど、食べる植物の記録が多い。\n別々に果実食になった2つの科で、同じ向きになる。',fontsize=13.5,color=sub,va='top',linespacing=1.5)
N={}
for ax,(f,l,c,r) in zip(A,(('Phyllostomidae','南北アメリカ：ヘラコウモリ科（41種）','#257de0','.55'),('Pteropodidae','アフリカ・アジア・太平洋：オオコウモリ科（21種）','#f47230','.63'))):
    d=s[s.family==f]; b=np.polyfit(d.finger,d.value,1); q=np.linspace(d.finger.min(),d.finger.max(),50); ax.plot(np.exp(q),np.exp(np.polyval(b,q)),color=c,lw=2.4,alpha=.55,zorder=2); ax.scatter(d.x,d.m,s=36+44*np.log(np.maximum(d.plants,1)),color=c,alpha=.85,edgecolor='white',lw=1.1,zorder=3)
    for k,(t_,dx,dy) in N.items():
        if k in d.index: ax.annotate(t_,(d.x[k],d.m[k]),(dx,dy),textcoords='offset points',fontsize=11.5,color=ink,ha='left' if dx>=0 else 'right' if dx>-20 else 'left',va='center',zorder=5,bbox=dict(fc='white',ec='none',alpha=.75,pad=.6))
    ax.set_title(l,loc='left',fontsize=15.5,weight='bold',color=ink,pad=12); ax.text(.02,.93,f'順位相関 +{r}',transform=ax.transAxes,ha='left',fontsize=15,color=ink); ax.set_yscale('log'); ax.set_ylim(3.6,52); ax.set_yticks([5,10,20,40]); ax.set_yticklabels(['5 m','10 m','20 m','40 m']); ax.minorticks_off(); ax.set_xlim(1.28,1.55); ax.grid(axis='y',color='#ececec',lw=1); ax.set_axisbelow(True); ax.tick_params(length=0,labelsize=12,colors=sub); [z.set_visible(False) for z in ax.spines.values()]; ax.set_xlabel('第3指（中指）の長さ ÷ 第5指の長さ',fontsize=13,color=sub,labelpad=7)
fig.text(.05,.02,'縦軸：食べる植物の最大の高さ（種の平均）。食べた場所の高さではない。',fontsize=11.5,color=sub); fig.savefig('results/figure_bones.png',dpi=120)
