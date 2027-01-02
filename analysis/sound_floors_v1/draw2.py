"""python3 draw2.py : results/figure_measured.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
t=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key'); R=[]
for f,m in(('nets','net'),('recordings','mic')): d=pd.read_csv(f'results/{f}.csv'); d=d[~d.hd&d.dur.notna()&(d.fam!='Pteropodidae')&~d.key.map(t.foraging_group).isin(['fruit','nectar'])]; s=d.groupby('key').agg(y=('y','mean'),dur=('dur','first')).reset_index(); s['m']=m; R.append(s)
H=pd.concat(R); H['ms']=np.exp(H.dur); N=pd.read_csv('results/nets.csv'); P=N[N.fam=='Pteropodidae'].groupby('key').y.mean()
fig=plt.figure(figsize=(9,11.8),facecolor='white'); fig.text(.05,.978,'獲物を狩るコウモリは、\n音が短い種ほど森の下の階にいる',fontsize=23,weight='bold',color=ink,va='top',linespacing=1.35)
fig.text(.05,.872,'短い音は、近くの葉や枝の反響と重なりにくい。茂みの中で獲物を探せる。\n1つの点＝1種の平均。22の調査（網11、録音11）。',fontsize=13.2,color=sub,va='top',linespacing=1.55)
a=fig.add_axes([.10,.145,.62,.645]); b=fig.add_axes([.775,.145,.19,.645]); rng=np.random.default_rng(2)
for x in(a,b):
    for lo,hi,c in((0,100/3,'#f1f1f1'),(100/3,200/3,'#f8f8f8'),(200/3,100,'#f1f1f1')): x.axhspan(lo,hi,color=c,zorder=0)
    x.set_ylim(-3,103); x.set_yticks([]); x.tick_params(length=0,labelsize=11.5,colors=sub); [v.set_visible(False) for v in x.spines.values()]
for y,l in((100/6,'下の階'),(50,'両方'),(500/6,'上の階')): a.text(-.045,y,l,transform=a.get_yaxis_transform(),rotation=90,fontsize=13,color=sub,ha='center',va='center')
for m,c,l in(('net',org,'網で捕獲'),('mic',blue,'上下のマイクで録音')): h=H[H.m==m]; a.scatter(h.ms,100*h.y,s=70,color=c,alpha=.72,edgecolor='white',lw=.9,zorder=3,label=l)
a.set_xscale('log'); a.set_xlim(.45,32); a.set_xticks([.5,1,2,5,10,20],['0.5','1','2','5','10','20']); a.minorticks_off(); a.set_xlabel('鳴き声1回の長さ（ミリ秒）',fontsize=13,color=ink)
lab={('trachops_cirrhosus','net'):(8,8,'left'),('molossus_molossus','net'):(8,-12,'left'),('nyctalus_noctula','mic'):(8,-13,'left'),('myotis_bechsteinii','mic'):(8,-13,'left'),('saccopteryx_bilineata','mic'):(-8,-14,'right'),('myotis_nattereri','mic'):(8,8,'left'),('tadarida_teniotis','mic'):(-8,9,'right')}
for (k,m),(dx,dy,ha) in lab.items():
    h=H[(H.key==k)&(H.m==m)]
    if len(h): g,e=k.split('_'); a.annotate(f'{g.capitalize()} {e}',(h.ms.iloc[0],100*h.y.iloc[0]),(dx,dy),textcoords='offset points',fontsize=10.5,style='italic',color=ink,ha=ha,va='center',zorder=5,bbox=dict(fc='white',ec='none',alpha=.65,pad=.8))
b.scatter(rng.uniform(-.28,.28,len(P)),100*P,s=70,color='#8a8a8a',alpha=.75,edgecolor='white',lw=.9,zorder=3); b.set_xlim(-.6,.6); b.set_xticks([]); b.set_xlabel('反響定位をしない\nオオコウモリ28種',fontsize=12,color=ink,linespacing=1.35,labelpad=8); b.text(0,8,'下の階に\n1種もいない',fontsize=12,weight='bold',color=ink,ha='center',va='center',linespacing=1.35)
fig.legend(*a.get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.09,.826),ncol=2,frameon=False,fontsize=12,handletextpad=.3,columnspacing=1.4,labelcolor=ink)
fig.text(.05,.018,'縦軸：上の層で記録された割合（網やマイクの数で補正）。一定の高さの長い音で鳴く種\n（キクガシラコウモリなど）と、果実・蜜を食べる種は除いた。0.5ミリ秒未満の2種は図の外。',fontsize=10.8,color=sub,linespacing=1.5); fig.savefig('results/figure_measured.png',dpi=120); print(len(H),H.key.nunique())
