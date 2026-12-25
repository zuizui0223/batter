import pandas as pd,numpy as np
import matplotlib.pyplot as plt
cols=['profile','d30','layers','rain','temperature','npp','tree','loss','treeTemp']
allfold=pd.concat([pd.read_csv('z_'+s+'.csv') for s in cols])
allfold.to_csv('sdm_edges.csv',index=False)
allfold['gain']=allfold.fixed-allfold.mae
rows=[]
for (metric,scope),w in allfold.groupby(['metric','scope']):
 fs=set('|'.join(w.held).split('|'))
 l=[w[~w.held.str.split('|',regex=False).map(lambda q:f in q)].gain.mean() for f in fs]
 rows.append([scope,metric,len(w),w.rows.sum(),*w[['direction','ranks','fixed','mae','gain','magnitude']].mean(),(w.gain>0).sum(),min(l),max(l)])
v=pd.DataFrame(rows,columns='scope model edges rows direction rank fixed mae gain magnitude wins omit_min omit_max'.split())
v.to_csv('sdm.csv',index=False)
print(v.query('scope=="stable"').round(3).to_string(index=False))
assert np.isclose(v[(v.model=='d30')&(v.scope=='stable')].mae.iloc[0],24.0767,atol=.001)
fig,ax=plt.subplots(1,2,figsize=(10,4.65),sharey=True)
labels=['GEDI profile','Upper density','Effective layers','Precipitation','Temperature','Net productivity','Tree cover','Cover decline','Cover + temp.']
colors=['#1b7067','#b15a32','#63689e']
for j,(k,title) in enumerate([('direction','Direction accuracy (%)'),('gain','MAE reduction (percentage points)')]):
 a=ax[j]
 for i,(case,lab) in enumerate([('stable','All stable comparisons'),('other','Excluding focal pair'),('deep','At least 10 per record')]):
  z=v[v.scope==case].set_index('model').loc[cols,k].values*(100 if j==0 else 1)
  a.scatter(z,np.arange(len(z))+(i-1)*.2,color=colors[i],s=34,label=lab,marker=['o','s','^'][i],zorder=4)
 a.axvline(50 if j==0 else 0,color='#555',ls='--',lw=1)
 a.set_yticks(range(len(labels)),labels)
 a.set_title(title,loc='left',size=12,weight='bold')
 a.spines[:].set_visible(False);a.tick_params(length=0,pad=6)
 a.grid(axis='y',color='#e6e8eb')
ax[0].invert_yaxis()
fig.legend(*ax[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
fig.suptitle('Seven-layer forecasts in held-out forest pairs',weight='bold',fontsize=15)
fig.tight_layout(rect=[0,.085,1,.98]);fig.savefig('transfer.png',dpi=145)
