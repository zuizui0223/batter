"""Paired native-profile center and spread diagnostics; see PLAN.md."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
import json
O=Path(__file__).resolve().parent; R=O.parents[1]; P=R/'analysis/trait_completion_v1'
if not (P/'direct/multilayer_profiles.csv').exists() or not (P/'direct_traits.csv').exists():
    import subprocess,sys
    for args in [['sources.py'],['build.py'],['rerun.py','direct']]:
        subprocess.run([sys.executable,*args],cwd=P,check=True)
d=pd.read_csv(P/'direct/multilayer_profiles.csv')
e=pd.read_csv(R/'analysis/gedi_multilayer_expansion_v1/environment_combined.csv')[['forest','upper30_z']]
assert not e.forest.duplicated().any()
d=d.merge(e,on='forest',validate='many_to_one')
# All metrics from the same effort-adjusted native-layer probability vector.
def metrics(count,eff):
    n=np.asarray(count,float);e=np.asarray(eff,float);L=len(n)
    p=n/e;p/=p.sum();z=np.linspace(0,1,L);mu=p@z;v=p@((z-mu)**2)
    j=min(int(np.floor(mu*(L-1)+1e-12)),L-2)
    low=z[j];hi=z[j+1]
    vmin=max(0.,(mu-low)*(hi-mu));vmax=mu*(1-mu);den=vmax-vmin
    assert vmin-1e-9<=v<=vmax+1e-9
    return mu,np.sqrt(v),np.clip((v-vmin)/den,0,1) if den>1e-9 else np.nan
# Check attainable extremes for 3 strata.
assert abs(metrics([0,10,0],[1,1,1])[2])<1e-12
assert abs(metrics([5,0,5],[1,1,1])[2]-1)<1e-12
assert np.isnan(metrics([10,0,0],[1,1,1])[2])
v=np.array([metrics(json.loads(r.counts),json.loads(r.efforts)) for r in d.itertuples()])
assert np.allclose(v[:,0],d.center) and np.allclose(v[:,1],d.width)
d['spread']=v[:,2]
F=['finger','peak','band','mass']
for c in F:d[c+'_env']=d[c]*d.upper30_z
def prune(q,cols,ys):
    q=q.dropna(subset=cols+ys).copy()
    while True:
        n=len(q)
        q=q[q.groupby('block').key.transform('size')>=2]
        q=q[q.groupby('key').forest.transform('nunique')>=2]
        if n==len(q):return q
def fit(q,y,cols):
    if not len(q):return None
    w=1/np.sqrt(q.groupby('forest').key.transform('size').to_numpy())
    block=pd.get_dummies(q.block,dtype=float)
    species=pd.get_dummies(q.key,dtype=float)
    A=np.c_[block,species]*w[:,None]
    Y=q[y].to_numpy()*w; X=q[cols].to_numpy()*w[:,None]
    r=Y-A@np.linalg.lstsq(A,Y,rcond=None)[0]
    if len(cols):
        Z=X-A@np.linalg.lstsq(A,X,rcond=None)[0]
        if np.linalg.matrix_rank(Z,tol=1e-9)<len(cols):return None
        b=np.linalg.lstsq(Z,r,rcond=None)[0]
    else:b=np.array([])
    c=np.linalg.lstsq(A,Y-X@b,rcond=None)[0]
    return b,pd.Series(c[block.shape[1]:],index=species.columns)
def cv(q,y,mods,cols,ys):
    rows=[]
    for f in sorted(q.forest.unique()):
        tr=prune(q[q.forest!=f],cols,ys)
        te=q[(q.forest==f)&q.key.isin(tr.key)].copy()
        te=te[te.groupby('block').key.transform('size')>=2]
        if len(te)<2 or not len(tr):continue
        fits={k:fit(tr,y,c) for k,c in mods.items()}
        if any(x is None for x in fits.values()):continue
        z=te[y]-te.groupby('block')[y].transform('mean')
        for m,c in mods.items():
            b,s=fits[m]
            p=te.key.map(s)+te[c].to_numpy()@b
            p-=p.groupby(te.block).transform('mean')
            rows.append((f,m,len(te),float(np.mean((z-p)**2))))
    return rows
def jack(q,y,cols,ys,coef):
    ans=[]
    for dim in ['forest','key']:
        vals=[]
        for val in q[dim].unique():
            a=prune(q[q[dim]!=val],cols,ys);b=fit(a,y,cols)
            if b is not None:vals.append(b[0])
        n=q[dim].nunique()
        if len(vals)==n and n>=3:
            z=np.array(vals);se=np.sqrt((n-1)/n*((z-z.mean(0))**2).sum(0))
        else:se=np.full(len(cols),np.nan)
        arr=np.array(vals) if len(vals) else np.full((1,len(cols)),np.nan)
        ans.append((se,arr,len(vals),n))
    se=np.maximum(ans[0][0],ans[1][0]);ci=t.ppf(.975,min(q.forest.nunique(),q.key.nunique())-1)*se
    return ci,ans
cov=[]; effects=[]; hold=[]; deletes=[]
known=['db_effort','simultaneous_equal_design','published_effort']
sets={'capture_all':d[d.method=='capture'],
      'capture_effort':d[(d.method=='capture')&d.basis.isin(known)],
      'capture_no_BDFFP':d[(d.method=='capture')&d.forest.ne('BDFFP')],
      'capture_no_Pakitza_Pedras':d[(d.method=='capture')&~d.forest.isin(['Pakitza','PedrasGrandes'])],
      'capture_no_BDFFP_Pakitza_Pedras':d[(d.method=='capture')&~d.forest.isin(['BDFFP','Pakitza','PedrasGrandes'])],
      'acoustic':d[d.method=='acoustic']}
for sample,h in sets.items():
    for spec,traits in [('peak_mass',['peak','mass']),('joint',F)]:
        cols=[c+'_env' for c in traits]
        mods={'species_only':[],'mass':['mass_env'],'peak_mass':['peak_env','mass_env']}
        if spec=='joint':mods.update(joint=cols,drop_peak=[c for c in cols if c!='peak_env'])
        for cohort,ys in [('paired',['center','width','spread']),('all_center',['center'])]:
            q=prune(h,cols,ys)
            cov.append([sample,spec,cohort,len(q),q.forest.nunique(),q.key.nunique(),q.block.nunique(),'|'.join(sorted(q.forest.unique())),q.forest.nunique()>=5 and q.key.nunique()>=12])
            if q.forest.nunique()<3 or q.key.nunique()<5:continue
            for y in ys:
                sol=fit(q,y,cols)
                if sol is None:continue
                b=sol[0]; ci,j=jack(q,y,cols,ys,b)
                for i,c in enumerate(cols):
                    effects.append([sample,spec,cohort,y,c,b[i],b[i]-ci[i],b[i]+ci[i],b[i]/q[y].std(),j[0][2],j[0][3],j[1][2],j[1][3]])
                    for dim,a in zip(['forest','species'],j):
                        deletes.append([sample,spec,cohort,y,c,dim,float(np.nanmin(a[1][:,i])) if a[2] else np.nan,float(np.nanmax(a[1][:,i])) if a[2] else np.nan])
                for f,m,n,mse in cv(q,y,mods,cols,ys):hold.append([sample,spec,cohort,y,f,m,n,mse])
def save(vals,cols,name):
    p=pd.DataFrame(vals,columns=cols);p.to_csv(O/(name+'.csv'),index=False);return p
save(cov,['sample','spec','cohort','rows','forests','species','blocks','forest_names','adequate'],'coverage')
save(effects,['sample','spec','cohort','outcome','term','beta','lo','hi','beta_outcome_SD','valid_forest_deletions','forests','valid_species_deletions','species'],'effects')
save(deletes,['sample','spec','cohort','outcome','term','delete','min','max'],'deletion_ranges')
v=save(hold,['sample','spec','cohort','outcome','forest','model','rows','mse'],'holdout')
v.groupby(['sample','spec','cohort','outcome','model']).agg(folds=('forest','nunique'),mse=('mse','mean')).reset_index().to_csv(O/'holdout_summary.csv',index=False)
d[['method','forest','source','panel','key','L','n','basis','center','width','spread','upper30_z','finger','peak','band','mass']].to_csv(O/'profiles.csv',index=False)
