from pathlib import Path
import matplotlib.pyplot as plt,numpy as np,pandas as pd
out=Path('axes/contrast')
r=pd.read_csv(out/'permutation.csv')
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8ca1a9','text.color':'#173647'})
fig,ax=plt.subplots(1,2,figsize=(10,4.35),layout='constrained')
for i,c in enumerate(['main','phyllo']):
 a=ax[i]
 for j,(model,label,color) in enumerate([('D','Digit ratio','#b36828'),('N','Bandwidth','#137869'),('PF','Peak frequency','#38589b')]):
  v=r[(r['case']==c)&(r.model==model)].set_index('score').loc[['all','matched28','omit_pair','dyad_equal']]
  a.scatter(v.gain*100,np.arange(4)+(j-1)*.18,c=color,label=label,s=48)
 a.axvline(0,color='#647789',ls=':',lw=1)
 a.set_yticks(range(4),['All 45 forest pairs','Same 28, pair included','Same 28, pair omitted','Equal species-pair weights'] if i==0 else ['']*4)
 a.set_ylim(3.45,-.45);a.set_xlim(-14,8)
 a.set_xlabel('Reduction in absolute error (percentage points)')
 a.set_title(['A   All matched taxa','B   Phyllostomids'][i],loc='left',fontweight='bold')
fig.legend(*ax[0].get_legend_handles_labels(),loc='outside lower center',ncol=3,frameon=False)
fig.savefig(out/'comparison.png',dpi=170);fig.savefig(out/'small.png',dpi=72)

