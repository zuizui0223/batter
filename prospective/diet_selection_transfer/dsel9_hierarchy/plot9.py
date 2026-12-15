import matplotlib.pyplot as plt
import pandas as pd
r=pd.read_table('summary.tsv')
s=pd.read_table('splits.tsv')
keys=['Order','Family','Genus','label']
fig,axs=plt.subplots(1,2,figsize=(10,4.7),sharey=True)
def line(ax,vals,title,c,m):
 ax.plot(range(4),vals,marker=m,color=c,label=title,lw=2,ms=6)
v=r[r.set=='strict']
for ax in axs:
 line(ax,v.cosine,'Between regions','#153e60','o')
 ax.set_xticks(range(4),['Order','Family','Genus','Species label'])
 ax.set_ylim(0,1.03)
 ax.grid(axis='y',alpha=.22)
 ax.spines[['right','top']].set_visible(False)
line(axs[0],v.shared_cos,'Shared labels only','#178679','s')
line(axs[0],r[r.set=='no_Noctuidae'].cosine,'Without Noctuidae','#c35327','^')
for area,color,m,title in [('DE','#178679','s','Germany'),('Geneva','#c35327','^','Geneva region')]:
 line(axs[1],s[s.region==area].groupby('rank').cosine.median().loc[keys],title+' splits (median)',color,m)
axs[0].set_ylabel('Cosine similarity of diet contrasts')
for ax,t in zip(axs,['A   Sensitivity to prey composition','B   Within-region comparison']):
 ax.set_title(t,loc='left')
 ax.legend(loc='lower left',frameon=False,fontsize=9)
fig.tight_layout()
fig.savefig('DSEL9.png',dpi=180)
