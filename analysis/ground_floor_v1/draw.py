"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; plt.rcParams['font.family']='Noto Sans CJK JP'; os.chdir(os.path.dirname(os.path.abspath(__file__)))
T='../../database/tables/'; t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); D=pd.read_csv('results/rows.csv'); add=pd.read_csv('../macro_vertical_food_v1/results/bats_only_species_added.csv').set_index('consumer')
M=D[D.plant&(D.n>=3)].groupby(['world','key']).up.mean().reset_index(); M['r']=np.exp(np.log(M.key.map(t.digit3_over_digit5)).fillna(M.key.map(add.finger))); ink,sub='#191919','#666666'; C={'New':'#257de0','Old':'#f47230'}; rng=np.random.default_rng(1)
fig,A=plt.subplots(2,1,figsize=(9,13.2),facecolor='white',gridspec_kw=dict(height_ratios=[1.25,1])); fig.subplots_adjust(left=.13,right=.95,top=.80,bottom=.075,hspace=.36)
fig.text(.05,.978,'反響定位をしない果実食コウモリは、\n森の1階をあまり使わない',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.35)
fig.text(.05,.893,'1つの点＝1種。青は反響定位をするヘラコウモリ科（南北アメリカ）、\n橙は喉の声で反響定位をしないオオコウモリ科（アフリカ・アジア・太平洋）。',fontsize=13.5,color=sub,va='top',linespacing=1.5)
ax=A[0]; q=M.dropna(subset=['r']); ax.axhspan(-4,33,color='#f4f4f4',zorder=0); ax.text(1.548,3,'1階（下の網が中心）',fontsize=12,color=sub,ha='right')
for w in('New','Old'): h=q[q.world==w]; ax.scatter(h.r,100*h.up,s=78,color=C[w],edgecolor='white',lw=1.1,alpha=.9,zorder=3)
ax.set_title('手の形と、森で使う高さ（実測）',loc='left',fontsize=15.5,weight='bold',color=ink,pad=26); ax.text(0,1.025,'橙は中指が短い「下向きの手」なのに、上にいる',transform=ax.transAxes,fontsize=12.5,color=sub)
ax.set_ylim(-4,104); ax.set_yticks([0,25,50,75,100]); ax.set_yticklabels(['0%','25%','50%','75%','100%']); ax.set_ylabel('上の網で捕れた割合',fontsize=12.5,color=sub); ax.set_xlabel('中指 ÷ 小指の長さ（大きいほど細長い翼）',fontsize=12.5,color=sub)
ax=A[1]; s=add.dropna(subset=['value']); ax.axvspan(3.6,10,color='#f4f4f4',zorder=0); ax.text(3.75,-.62,'10 m 未満',fontsize=12,color=sub)
for y,(w,f,l) in enumerate((('New','Phyllostomidae','ヘラコウモリ科'),('Old','Pteropodidae','オオコウモリ科'))):
    v=np.exp(s[s.family==f].value.values); ax.scatter(v,y+rng.uniform(-.22,.22,len(v)),s=62,color=C[w],edgecolor='white',lw=1,alpha=.85,zorder=3); k=(v<10-1e-6).sum(); ax.text(50,y-.36,f'{l}：{len(v)}種のうち {k}種が10 m未満',ha='right',fontsize=12.5,color=ink)
ax.set_xscale('log'); ax.set_xlim(3.6,52); ax.set_xticks([5,10,20,40]); ax.set_xticklabels(['5 m','10 m','20 m','40 m']); ax.minorticks_off(); ax.set_ylim(1.45,-.75); ax.set_yticks([]); ax.set_title('食べる植物の高さ（別の資料）',loc='left',fontsize=15.5,weight='bold',color=ink,pad=12)
for ax in A:
    ax.grid(axis='y' if ax is A[0] else 'x',color='#ececec',lw=1); ax.set_axisbelow(True); ax.tick_params(length=0,labelsize=12,colors=sub); [ax.spines[k].set_visible(False) for k in('top','right','left')]; ax.spines['bottom'].set_color('#cccccc')
fig.text(.05,.018,'反響定位の有無は科と重なるので、進化としては1回の比較。',fontsize=11.5,color=sub); fig.savefig('results/figure.png',dpi=120); print(len(q),q.world.value_counts().to_dict(),len(s))
