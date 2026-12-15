import pandas as pd
import matplotlib.pyplot as plt
fig,axs=plt.subplots(2,2,figsize=(10,6.4),gridspec_kw={'height_ratios':[1,1.6]})
c=pd.read_table('colonies.tsv')
t=pd.read_table('times.tsv')
for j,(area,name) in enumerate([('DE','Germany'),('Geneva','Geneva region')]):
 ax,bx=axs[:,j]
 for k,(sp,group) in enumerate(c[c.area==area].groupby('species')):
  color=['#006e73','#ba4b24'][k]
  d=t[t.area==area]
  ax.scatter(group.share*100,[1-k]*len(group),color=color,s=55,alpha=.8)
  bx.plot(d.time,100*d[['a','b'][k]],marker=['o','s'][k],color=color,ms=5,label=sp)
 ax.set_yticks([1,0],['P. auritus','P. austriacus'])
 ax.set_ylim(-.55,1.55)
 ax.set_xlim(-.35,11.6)
 ax.set_title(name,loc='left',weight='bold')
 ax.set_xlabel('Mean share by colony (%)')
 bx.set_xlabel('Sampling round')
 bx.set_ylabel('Mean share (%)')
 bx.set_ylim(-1,34 if j==0 else 10)
 for a0 in [ax,bx]:a0.spines[['top','right']].set_visible(False)
 bx.grid(axis='y',alpha=.2)
axs[1,0].legend(frameon=False,loc='upper left')
fig.suptitle('Four wingless terrestrial groups in Plecotus diets',fontsize=15)
fig.tight_layout()
fig.savefig('DSEL11.png',dpi=180)
