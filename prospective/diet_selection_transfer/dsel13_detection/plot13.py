import pandas as pd
import matplotlib.pyplot as plt
s=pd.read_table('scores13.tsv').query("scope=='all' and C==1")
fig,axs=plt.subplots(1,2,figsize=(10,4.8))
for ax,groups,title in zip(axs,[['Lepidoptera','Diptera','Coleoptera'],['Lepidoptera','Lep_minus2','Lep_minusN']],['A    Prey orders','B    Lepidoptera sensitivity']):
 for j,k in enumerate(groups):
  w=s[s.order==k].pivot(index=['colony','round'],columns='model',values='logloss')
  y=(w.history-w.current)*1000
  for i,(col,d) in enumerate(y.groupby(level=0)):
   ax.scatter([j+(i-1)*.16]*len(d),d,label=col if j==0 else None,color=['#0b7971','#cb5e2d','#514780'][i],s=32)
  ax.hlines(y.groupby(level=0).mean().mean(),j-.32,j+.32,color='black')
 ax.axhline(0,color='gray',ls=':',lw=1)
 ax.set_title(title,loc='left')
 ax.set_ylim(-2,8.5)
 ax.spines[['right','top']].set_visible(False)
 ax.set_xticks(range(3),groups if ax==axs[0] else ['All','Exclude top\ntwo labels','Exclude\nNoctuidae'],fontsize=9)
axs[0].set_ylabel('Log loss reduction × 1,000')
axs[0].legend(frameon=False,loc='upper right')
fig.tight_layout()
fig.savefig('DSEL13.png',dpi=180)
