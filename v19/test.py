from pathlib import Path
import pandas as pd,numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from itertools import combinations
o=Path(__file__).resolve().parent
a=pd.read_csv(o/'pred.csv').merge(pd.read_csv(o/'traits.csv'),on='pair_id',validate='m:1').merge(pd.read_csv(o/'forests.csv'),left_on='landscape_id',right_on='forest',how='left',validate='m:1')
a['forest']=a.landscape_id
a['obs']=a.upper_count/a.total_count
a['bias']=100*(a.predicted_mean_fraction-a.obs)
a['err']=abs(a.bias)
a['logn']=np.log(a.total_count)
a['corrected_sq']=a.bias**2-10000*a.obs*(1-a.obs)/(a.total_count-1)
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
u=a[['taxon_key']+cols].drop_duplicates()
assert len(u)==19 and len(a)==219
sd=u[cols].std()
pairs=[];summary=[];contexts=[];rosters=[]
def coef(t,x,y,controls):
    w=1/t.groupby('panel_id').pair_id.transform('size')/t.groupby('forest').panel_id.transform('nunique')
    z=[t[x]]
    for c in controls:
        if c in ['panel_id','taxon_key']:z.append(pd.get_dummies(t[c],dtype=float))
        else:z.append(t[c])
    X=pd.concat(z,axis=1).values
    if np.linalg.matrix_rank(X)==np.linalg.matrix_rank(X[:,1:]):return np.nan
    return np.linalg.lstsq(X*np.sqrt(w.values[:,None]),t[y]*np.sqrt(w),rcond=None)[0][0]
def loo(t,fn,k):
    v=[fn(t[t[k]!=i]) for i in t[k].unique()]
    return [np.nanmin(v),np.nanmax(v)]
for sc,d in a.groupby('scenario_id'):
    d=d.copy()
    assert len(d)==73 and d.pair_id.is_unique
    for panel,p in d.groupby('panel_id'):
        for name,c in [('near',cols),('wing',cols[:4])]:
            x=(p[c]/sd[c]).values
            dist=cdist(x,x)/np.sqrt(len(c))
            np.fill_diagonal(dist,np.inf)
            d.loc[p.index,name]=dist.min(1)
            if name=='near':
                for i,j in combinations(range(len(p)),2):
                    s,t=p.iloc[i],p.iloc[j]
                    diff=s.obs-t.obs; gap=s.predicted_mean_fraction-t.predicted_mean_fraction
                    pairs.append([sc,s.forest,panel,s.taxon_key,t.taxon_key,dist[i,j],abs(gap-diff)*100,abs(diff)*100,abs(gap)*100,(1+np.sign(gap*diff))/2 if diff else np.nan])
    rosters.append(d)
    for key in ['near','wing','novelty_6','logn']:
        for y in ['err','corrected_sq','bias']:
            for model,ctrl in [('panel',['panel_id']),('both',['panel_id','taxon_key']),('adj',['panel_id','taxon_key','logn','novelty_6'])]:
                fn=lambda t:coef(t,key,y,[c for c in ctrl if c!=key])
                summary.append([sc,key,y,model,fn(d),*loo(d,fn,'forest'),*loo(d,fn,'taxon_key')])
    f=d.groupby(['forest','panel_id'])[['err','canopy','low_0_10','centroid','novelty_6','logn','near']].mean().groupby(level=0).mean().reset_index()
    for key in f.columns[2:]:
        h=f.dropna(subset=[key]);fn=lambda t:spearmanr(t[key],t.err).statistic
        contexts.append([sc,key,len(h),fn(h),*loo(h,fn,'forest')])
    f.to_csv(o/('forest_'+sc+'.csv'),index=False)
r=pd.DataFrame(summary,columns=['sc','x','y','model','beta','min_f','max_f','min_sp','max_sp'])
r.to_csv(o/'slopes.csv',index=False)
print(r.query("sc=='nominal_6_7' and y=='err'").round(3).to_string(index=False))
h=pd.DataFrame(contexts,columns=['sc','x','n','rho','min_f','max_f'])
h.to_csv(o/'context.csv',index=False);print(h.round(3).to_string(index=False))
pd.concat(rosters).to_csv(o/'rows.csv',index=False)
b=pd.DataFrame(pairs,columns=['sc','forest','panel','i','j','dist','error','observed','predicted','correct'])
b.to_csv(o/'pairs.csv',index=False)
