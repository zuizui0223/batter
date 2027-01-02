"""python3 draw.py : results/figure.png"""
import os,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; os.chdir(os.path.dirname(os.path.abspath(__file__))); plt.rcParams['font.family']='Noto Sans CJK JP'; ink,sub,blue,org='#191919','#666666','#257de0','#f47230'
S=pd.read_csv('results/species.csv'); C=[('none','音なし','旧世界の\nオオコウモリ',org),('open','空向きの音','オヒキコウモリ、\nサシオコウモリなど',org),('clutter+plants','茂みの音\n＋果実・蜜','ヘラコウモリ',blue),('clutter','茂みの音\n＋虫など','キクガシラ、Myotis、\nヘラコウモリなど',blue)]
fig=plt.figure(figsize=(9,11.5),facecolor='white'); fig.text(.05,.975,'森の1階は、\n茂みで使える音を持つ種の部屋',fontsize=24,weight='bold',color=ink,va='top',linespacing=1.35); fig.text(.05,.865,'音を持たない種と、空向きの音の種は、どちらも上の階にいる。\n1つの点＝1種（35森林137種）。横線は平均。',fontsize=13.5,color=sub,va='top',linespacing=1.5)
a=fig.add_axes([.12,.20,.84,.59]); rng=np.random.default_rng(3)
for lo,hi,c,l in((0,100/3,'#f1f1f1','下の階'),(100/3,200/3,'#f8f8f8','両方'),(200/3,100,'#f1f1f1','上の階')): a.axhspan(lo,hi,color=c,zorder=0); a.text(-.62,(lo+hi)/2,l,rotation=90,fontsize=13,color=sub,ha='center',va='center')
for i,(k,t,w,c) in enumerate(C):
    v=100*S[S.type==k].up.values; a.scatter(i+rng.uniform(-.23,.23,len(v)),v,s=58,color=c,alpha=.6,edgecolor='white',lw=.8,zorder=3); m=v.mean(); a.plot([i-.33,i+.33],[m,m],color=ink,lw=3,zorder=4); a.text(i+.35,m,'%.0f'%m,fontsize=15,weight='bold',color=ink,va='center',zorder=5); a.text(i,-4,t,ha='center',va='top',fontsize=14,weight='bold',color=ink,linespacing=1.3); a.text(i,-15.5,w+'\n%d種'%len(v),ha='center',va='top',fontsize=10.8,color=sub,linespacing=1.4)
a.set_xlim(-.5,3.6); a.set_ylim(-2,102); a.set_xticks([]); a.set_yticks([]); [v.set_visible(False) for v in a.spines.values()]
fig.text(.05,.025,'縦軸：上の網で捕れた割合（％、網の数で補正）。茂みの音＝葉の近くでも獲物を聞き分けられる音。',fontsize=11,color=sub); fig.savefig('results/figure.png',dpi=120)
