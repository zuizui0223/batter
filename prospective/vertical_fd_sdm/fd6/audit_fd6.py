"""Independent aggregation and pairwise Rao recheck of saved FD6 predictions.
Does not independently refit models or validate original field observations.
"""
from pathlib import Path
import json, numpy as np, pandas as pd
from scipy.spatial.distance import cdist
P=Path(__file__).resolve().parent;R=P/'results';ROOT=P.parent;checks=0;maxerr=0.
def ck(a,b,tol=1e-10):
 global checks,maxerr
 a,b=np.asarray(a),np.asarray(b); assert a.shape==b.shape,(a.shape,b.shape);e=float(np.max(np.abs(a-b)));checks+=a.size;maxerr=max(maxerr,e);assert e<tol,e
import zipfile,io
with zipfile.ZipFile('/mnt/data/crane-physical-lsa-crosswalk.zip') as f:
 t=pd.read_csv(io.BytesIO(f.read('primary_LSA_physical.csv')));t['species']=t['scientificName.iucn'].str.lower().str.replace(' ','_');t=t.set_index('species');z=np.log(t[['AR','WL_N_m2','mass_g_physical']]);z=(z-z.mean())/z.std(ddof=0)
with np.load(ROOT/'fd2/results/relative_profiles_and_fd.npz') as a:
 q=pd.Series(a['q'][2][:,8:].sum(1),index=a['species'])
w=pd.read_csv(R/'SA_weights.csv'); f=pd.read_csv(R/'SA_forests.csv'); p=pd.read_csv(R/'SA_pairs.csv'); s=pd.read_csv(R/'SA_summary.csv'); a=[]
for (lam,model,forest,condition),g in w.groupby(['lam','model','forest','condition']):
 g=g.sort_values('species');ns=g.species.tolist();weights=g.weight.to_numpy();sel=g.detected.to_numpy();ck(weights.sum(),1.);d=cdist(z.loc[ns],z.loc[ns]);v=q.loc[ns].to_numpy();j=np.column_stack([weights*(1-v),weights*v]);gq=np.sum(weights[:,None]*weights[None,:]*d);alpha=sum(np.sum(j[:,h,None]*j[None,:,h]*d)/j[:,h].sum() for h in range(2));bf=(gq-alpha)/gq;vals=weights[sel];other=weights[~sel];rank=float(np.mean((vals[:,None]>other[None,:])+.5*(vals[:,None]==other[None,:])));a.append(dict(lam=lam,model=model,forest=forest,beta=bf,gamma=gq,NLL=-np.log(vals).mean(),mass=vals.sum(),rank=rank))
a=pd.DataFrame(a).groupby(['lam','model','forest'],as_index=False).mean();f=f.merge(a,on=['lam','model','forest'],suffixes=('','_audit'),validate='one_to_one');ck(f.predicted,f.beta);ck(f.gamma,f.gamma_audit);ck(f.roster_NLL,f.NLL);ck(f.roster_mass,f.mass);ck(f.roster_AUC,f['rank']);ck(f.ae,abs(f.predicted-f.observed));ck(p.score,np.where(abs(p.pred_diff)<1e-12,.5,(np.sign(p.pred_diff)==np.sign(p.observed_diff)).astype(float)))
for g in s.itertuples():
 x=f[(f.lam==g.lam)&(f.model==g.model)];y=p[(p.lam==g.lam)&(p.model==g.model)];ck(x.ae.mean(),g.MAE);ck(x.roster_NLL.mean(),g.roster_NLL);ck(x.roster_mass.mean(),g.roster_mass);ck(x.roster_AUC.mean(),g.roster_AUC);ck(y.score.mean(),g.pair_concordance)
e=pd.read_csv(R/'EU_event_scores.csv');ef=pd.read_csv(R/'EU_folds.csv');es=pd.read_csv(R/'EU_summary.csv');ev=e[['event','source','cell','geo_fold','src_fold']].drop_duplicates();assert len(ev)==908 and ev.event.is_unique;assert ev.groupby('source').src_fold.nunique().max()==1
for g in es.itertuples():
 x=e[(e.lam==g.lam)&(e.model==g.model)];assert x.event.is_unique and len(x)==908;ck(x.groupby('source').NLL.mean().mean(),g.mean);ck(x.source.nunique(),g.count)
for g in ef.itertuples():
 x=e[(e.lam==g.lam)&(e.model==g.model)&(e.geo_fold==g.geo_fold)&(e.src_fold==g.src_fold)];ck(x.groupby('source').NLL.mean().mean(),g.NLL);ck(len(x),g.ntest);ck(x.source.nunique(),g.sources)
 # joint training excludes source fold and geography fold.
 ck(len(ev[(ev.geo_fold!=g.geo_fold)&(ev.src_fold!=g.src_fold)]),g.ntrain)
receipt={'checks':checks,'max_error':maxerr,'scope':'Independent pairwise Rao and held score aggregation from saved weights/scores, not independent model refit.'};(R/'audit.json').write_text(json.dumps(receipt,indent=2));print(receipt)
