"""Post-fit exploratory coarse diet code prediction, no local availability claim."""
from pathlib import Path
import numpy as np, pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
def read(p):return pd.read_csv(R/p,low_memory=False)
T=read('database/tables/traits.csv.gz').set_index('accepted_key')
S=read('database/tables/species.csv.gz').set_index('accepted_key')
D=read('analysis/ct_segment_roles_v1/total_traits.csv').query("dataset=='union_total'").set_index('key')
cols={'mass_g':'mass','forearm_mm':'fa','aspect_ratio':'ar','wing_loading_N_m2':'wl','peak_frequency_khz':'peak','call_bandwidth_khz':'band'}
X=T.rename(columns=cols).join(S[['family','genus']]).join(D[['t3','t5']])
for v in read('analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
    if v.key in X.index and v.trait in ['peak','band'] and pd.isna(X.at[v.key,v.trait]):X.at[v.key,v.trait]=v.value
X.loc[X.family.eq('Pteropodidae'),['peak','band']]=np.nan
for c in cols.values():X[c]=np.log(X[c].where(X[c]>0))
features={'digits':['mass','t3','t5'],'acoustics':['mass','peak','band'],'conventional':['mass','fa','ar','wl'],'joint':['mass','t3','t5','peak','band','fa','ar','wl']}
targets=['diet_invertebrate_pct','diet_vertebrate_pct','diet_fruit_pct','diet_nectar_pct']
res=[]
for tgt in targets:
    for spec,terms in features.items():
        q=X[X[tgt].between(0,100)].dropna(subset=terms+['family','genus']).copy()
        if len(q)<15:continue
        q['y']=q[tgt]/100.
        for axis in ['species','genus','family']:
            grp=q.index.to_series() if axis=='species' else q[axis]
            for h in sorted(grp.unique()):
                tr=q[grp.ne(h)];te=q[grp.eq(h)]
                if len(tr)<max(5,len(terms)+2):continue
                for model,terms1 in [('intercept',[]),('mass',['mass']),('traits',terms)]:
                    if len(terms1):
                        z=tr[terms1].to_numpy();v=te[terms1].to_numpy();mu=z.mean(0);sd=np.maximum(z.std(0),1e-9)
                        z=(z-mu)/sd;v=(v-mu)/sd
                        b=np.linalg.solve(z.T@z+np.eye(len(terms1)),z.T@(tr.y-tr.y.mean()))
                        yhat=np.clip(tr.y.mean()+v@b,0,1)
                    else:yhat=np.full(len(te),tr.y.mean())
                    for j,(key,row) in enumerate(te.iterrows()):
                        res.append((tgt,spec,axis,h,model,key,row.genus,row.family,row.y,yhat[j],len(tr)))
p=pd.DataFrame(res,columns=['target','spec','split','held','model','key','genus','family','observed','predicted','n_train'])
p['se']=(p.observed-p.predicted)**2
p.to_csv(O/'coarse_predictions.csv.gz',index=False,compression={'method':'gzip','mtime':0})
v=p.groupby(['target','spec','split','model']).agg(mse=('se','mean'),species=('key','nunique'),genera=('genus','nunique'),families=('family','nunique')).reset_index()
v.to_csv(O/'coarse_scores.csv',index=False)
b=v.pivot(index=['target','spec','split','species','genera','families'],columns='model',values='mse').reset_index()
b['gain_vs_mass']=b.mass-b.traits;b['gain_vs_intercept']=b.intercept-b.traits
b.to_csv(O/'coarse_gains.csv',index=False)
print(b.query("split in ['genus','family']").round(4).to_string(index=False))
