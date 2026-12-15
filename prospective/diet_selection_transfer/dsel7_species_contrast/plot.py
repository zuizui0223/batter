import pandas as pd
import matplotlib.pyplot as plt
fig,axes=plt.subplots(1,2,figsize=(10,4),width_ratios=[5,11],sharey=True)
for ax,region,title in zip(axes,['DE','Geneva'],['Germany 2022','Geneva region 2015']):
 d=pd.read_table(region+'_rounds.tsv')
 for i,color,marker in [(1,'#006D77','o'),(2,'#B14617','s')]:
  ax.plot(range(len(d)),100*d.iloc[:,i],marker=marker,color=color,label='P. '+d.columns[i].split()[1],lw=2)
 ax.set_xticks(range(len(d)),d.iloc[:,0])
 ax.set_title(title,loc='left')
 ax.set_ylim(0,85)
 ax.grid(axis='y',alpha=.22)
 ax.spines[['top','right']].set_visible(False)
 ax.set_xlabel('Sampling round')
axes[0].set_ylabel('Noctuidae share of detected labels (%)')
axes[1].legend(frameon=False,ncol=2,loc='lower right')
fig.suptitle('Noctuidae in two long-eared bat diets',fontsize=16)
fig.tight_layout()
fig.savefig('Noctuidae.png',dpi=180)

