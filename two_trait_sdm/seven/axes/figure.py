import matplotlib.pyplot as plt,numpy as np,pandas as pd
from pathlib import Path
out=Path('axes')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aaab6','axes.titleweight':'bold','text.color':'#1b3348'})
fig,ax=plt.subplots(1,3,figsize=(12,3.9),layout='constrained')
cases=['main','omit','phyllo','n10']
lab=['All taxa','Without S. bilineata','Phyllostomids','≥10 captures']
colors=['#cb682a','#086967']
d=pd.read_csv(out/'baseline.csv')
r=pd.read_csv(out/'influence.csv').query('rho==0.02')
v=pd.read_csv(out/'validation.csv').query('score=="all"')
for i,case in enumerate(cases):
 for k,t in enumerate(['digit','band']):
  g=d[(d['case']==case)&(d.axis==t)].iloc[0]
  y=i+(k-.5)*.24
  ax[0].plot([g.species_min,g.species_max],[y,y],lw=2,c=colors[k])
  ax[0].scatter(g.beta,y,c=colors[k],s=40,label=['Digit ratio','Bandwidth'][k] if i==0 else None)
  x=v[(v['case']==case)&(v.axis==t)].gain.iloc[0]*100
  ax[2].barh(y,x,height=.20,color=colors[k])
  ax[2].text(x+np.sign(x)*.09,y,f'{x:+.2f}',va='center',ha='left' if x>0 else 'right',fontsize=9)
 h=r[r['case']==case]
 ax[1].plot([h.band_beta.min(),h.band_beta.max()],[i,i],lw=2,color=colors[1])
 ax[1].scatter(h.query("drop=='all'").band_beta,i,color=colors[1],s=42)
for i,a in enumerate(ax):
 a.axvline(0,ls=':',color='#879ca5',zorder=0)
 a.set_yticks(range(4),lab if not i else ['']*4);a.set_ylim(3.65,-.65)
 a.set_title(['A   Baseline vertical rank','B   Bandwidth × foliage centroid','C   Two-forest holdout'][i],loc='left')
 a.set_xlabel(['Rank coefficient per trait SD','Interaction coefficient (log odds)','Reduction in contrast error (pp)'][i])
ax[2].set_xlim(-3,4);ax[0].set_xlim(-.11,.37);ax[1].set_xlim(-1.35,.1)
fig.legend(loc='outside lower center',ncol=2,frameon=False)
fig.savefig(out/'axes.png',dpi=165);fig.savefig(out/'preview.png',dpi=72)

