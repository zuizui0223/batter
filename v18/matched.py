from pathlib import Path
import numpy as np, pandas as pd
from itertools import combinations
out=Path(__file__).resolve().parent
src=out.parent/'prospective/bat_vertical_db/consolidation/v15/readback'
a=pd.read_csv(src/'reference_row_predictions.csv' if (src/'reference_row_predictions.csv').exists() else out/'predictions.csv.gz')
modes=['leave_landscape','leave_landscape_and_panel_species','leave_landscape_and_panel_genera']
key=['landscape_id','panel_id','pair_id']
scores=[]; ranks=[]; stats=[]
for scenario,d in a.groupby('scenario_id'):
    ids=set.intersection(*(set(d[d['mode']==m].pair_id) for m in modes))
    assert len(ids)==73
    b=d[d.pair_id.isin(ids)&d['mode'].isin(modes)].copy()
    assert len(b)==438 and b.diagnostics_passed.eq(1).all()
    assert b.groupby(key)[['upper_count','total_count','taxon_key']].nunique().eq(1).all().all()
    assert np.allclose(abs(b.upper_count/b.total_count-b.predicted_mean_fraction),b.absolute_fraction_error)
    assert b.landscape_id.nunique()==11 and b.panel_id.nunique()==13
    for (mode,model),u in b.groupby(['mode','model']):
        tag='FSG'[modes.index(mode)]
        assert not u.duplicated(key).any()
        if tag=='G':assert u.genus_seen_in_training.eq(0).all()
        if tag=='S':assert u.taxon_seen_in_training.eq(0).all()
        for (forest,panel),p in u.groupby(key[:2]):
            hits=[]
            for x,y in combinations(p.itertuples(),2):
                diff=x.upper_count*y.total_count-y.upper_count*x.total_count
                if diff:
                    hits.append((1+np.sign(diff)*np.sign(x.predicted_mean_fraction-y.predicted_mean_fraction))/2)
            assert len(hits)>0
            scores.append([scenario,tag,model,forest,panel,len(p),p.log_predictive_density.mean(),100*p.absolute_fraction_error.mean(),100*np.mean(hits),len(hits),len(p)*(len(p)-1)//2])
s=pd.DataFrame(scores,columns=['scenario','split','model','forest','panel','n','log','mae','rank','non_ties','pairs'])
s.to_csv(out/'panels.csv',index=False)
f=s.groupby(['scenario','split','model','forest'])[['log','mae','rank']].mean().reset_index()
f.to_csv(out/'forests.csv',index=False)
rng=np.random.default_rng(20261216)
idx=rng.integers(0,11,(50000,11))
for scenario,d in f.groupby('scenario'):
    for metric in ['log','mae','rank']:
        h=d.pivot(index='forest',columns=['split','model'],values=metric)
        gain=(h.xs('TD',level=1,axis=1)-h.xs('D',level=1,axis=1))*(-1 if metric=='mae' else 1)
        for k,l in [('G','F'),('G','S'),('S','F')]:gain[k+'-'+l]=gain[k]-gain[l]
        for name,col in gain.items():
            x=col.to_numpy()
            lo,hi=np.quantile(x[idx].mean(1),[.025,.975]);loo=(x.sum()-x)/10
            stats.append([scenario,metric,name,x.mean(),lo,hi,(x>1e-10).sum(),loo.min(),loo.max()])
z=pd.DataFrame(stats,columns=['scenario','metric','contrast','mean','lo','hi','wins','loo_min','loo_max'])
z.to_csv(out/'contrasts.csv',index=False)
print(s.iloc[:13][['n','non_ties','pairs']].sum())
print(f.query("scenario=='nominal_6_7'").groupby(['split','model'])[['log','mae','rank']].mean())
print(z[(z.scenario=='nominal_6_7')|(z.contrast=='G-F')].round(4).to_string(index=False))
# Exact mean-square identity in squared percentage points.
v=a[a.pair_id.isin(ids)&a['mode'].isin(modes)].copy()
assert v.groupby(['scenario_id','mode','model']).size().eq(73).all()
v['e']=100*(v.predicted_mean_fraction-v.observed_fraction)
v['mse']=v.e**2
g=['scenario_id','mode','model','landscape_id','panel_id']
v['panel_bias2']=v.groupby(g).e.transform('mean')**2
v['within']=(v.e-v.groupby(g).e.transform('mean'))**2
w=v.groupby(g)[['mse','panel_bias2','within']].mean().groupby(level=[0,1,2,3]).mean()
assert np.allclose(w.mse,w.panel_bias2+w.within)
u=w.xs('D',level='model')-w.xs('TD',level='model')
u.to_csv(out/'mse_forest.csv')
rows=[]
for (scenario,m),b in u.groupby(level=[0,1]):
    for field in b.columns:
        x=b[field].values
        rows.append([scenario,m,field,x.mean(),*np.quantile(x[idx].mean(1),[.025,.975]),sum(x>0)])
r=pd.DataFrame(rows,columns=['scenario','mode','term','reduction','lo','hi','wins'])
r.to_csv(out/'mse.csv',index=False)
print(r[r['mode'].str.endswith('genera')].round(2).to_string(index=False))
print(w.loc[('nominal_6_7','leave_landscape_and_panel_genera')].groupby(level=0).mean())
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
fig,axes=plt.subplots(1,2,figsize=(10,4.7))
data=z[z.scenario=='nominal_6_7']
for ax,metric,title in zip(axes,['mae','rank'],['A   Reduction in absolute error','B   Change in pairwise accuracy']):
    ax.axvline(0,color='#556270',lw=1,ls='--')
    for y,k in enumerate('GSF'):
        row=data[(data.metric==metric)&(data.contrast==k)].iloc[0]
        color='#09796f' if metric=='mae' else '#954923'
        ax.plot([row.lo,row.hi],[y,y],color=color,lw=2)
        ax.scatter(row['mean'],y,s=52,color=color)
        ax.annotate(f"{row['mean']:+.2f}",(row['mean'],y),xytext=(0,10),textcoords='offset points',ha='center',weight='bold',color=color)
    ax.set(ylim=(-.5,2.6),xlabel='Percentage points',yticks=[0,1,2],yticklabels=['Forest + genera','Forest + species','Forest'] if metric=='mae' else [])
    ax.set_title(title,loc='left',fontsize=12)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.spines[['top','left','right']].set_visible(False)
    ax.tick_params(axis='y',length=0)
fig.subplots_adjust(left=.16,right=.97,bottom=.25,top=.74,wspace=.14)
fig.text(.035,.9,'What improves when traits are added to plant diet?',fontsize=16,weight='bold')
fig.text(.035,.06,'Same 73 capture records across 13 panels in 11 forests. Positive values favour traits.\nBars show descriptive 95% forest bootstrap intervals. Nominal effort ratio 6/7.',fontsize=9)
fig.savefig(out/'matched.pdf')
fig.savefig(out/'matched.png',dpi=145)
