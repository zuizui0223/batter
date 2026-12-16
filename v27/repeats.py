"""Panel contrasts. No merging of native and pooled capture counts."""
import sqlite3
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import gammaln, softmax
from common import clean,archive,z,rate,out
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
native=pd.read_sql_query("select * from native_observations where view_id='amana_capture_annex'",db)
db.close()
native['key']=native.taxon_original.str.lower().str.replace(' ','_',regex=False)
# Never use high-water igapo or varzea (no canopy effort).
native=native[native.panel_id.isin(['tf_dry','tf_wet','varzea_dry','igapo_dry'])]
assert native[native.panel_id=='tf_wet'].effort.isna().all()
a=native.pivot(index=['panel_id','key'],columns='layer',values='count').reset_index()
assert len(a)==240 and a.notna().all().all()
assert (a.groupby('panel_id')[['high','low']].sum().loc[['tf_dry','tf_wet']].values==[[49,138],[88,180]]).all()
a['n']=a.high+a.low
a['r']=.3 # nominal 3:10 at terra firme both seasons, and low water elsewhere
eff=native.dropna(subset=['effort']).pivot(index=['panel_id','key'],columns='layer',values='effort')
assert np.allclose(eff.high/eff.low,.3)
panels={p:g.set_index('key')[['high','n','r']] for p,g in a.groupby('panel_id')}
for (f,p),g in archive[archive.landscape_id.isin(['Madre_Selva','Pinkaiti'])].groupby(['landscape_id','condition']):
    name='pooled2004' if p=='pooled' else p
    panels[name]=g.set_index('taxon_key')[['upper_count','count_total','effort_ratio']].set_axis(['high','n','r'],axis=1)
contrasts=[
    ('Amana','tf_dry','tf_wet','season'),
    ('Madre_Selva','flooded2012','nonflooded2012','habitat'),
    ('Amana','igapo_dry','tf_dry','habitat'),
    ('Amana','tf_dry','varzea_dry','habitat'),
    ('Amana','igapo_dry','varzea_dry','habitat'),
    ('Madre_Selva','pooled2004','flooded2012','campaign_protocol'),
    ('Madre_Selva','pooled2004','nonflooded2012','campaign_protocol'),
    ('Pinkaiti','logged','unlogged','logging_flagged')]
def lchoose(n,k):
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def conditional(U,N,R,rng,B):
    # Fisher noncentral hypergeometric over two samples for each taxon
    scores=[]
    for (u,v),(n,m),(r,s) in zip(U.T,N.T,R.T):
        K=int(u+v)
        k=np.arange(max(0,K-m),min(n,K)+1)
        probs=softmax(lchoose(n,k)+lchoose(m,K-k)+k*np.log(r/s))
        draw=rng.choice(k,B,p=probs)
        scores.append([rate(draw,n,r),rate(K-draw,m,s)])
    return np.array(scores).transpose(1,2,0)
summ=[];detail=[];shifts=[];leave=[];outside=[]
B=49999
for threshold in [5,10]:
    for ci,(forest,p,q,kind) in enumerate(contrasts):
        d1,d2=[panels[k].query('n>=@threshold') for k in (p,q)]
        taxa=sorted(set(d1.index)&set(d2.index))
        if len(taxa)<2:continue
        U,N,R=np.array([d1.loc[taxa].values,d2.loc[taxa].values]).transpose(2,0,1)
        i,j=np.triu_indices(len(taxa),1)
        ext=clean[(clean.landscape_id!=forest)&(clean.count_total>=threshold)&clean.taxon_key.isin(taxa)].copy()
        # Only exact original binomial strings after whitespace and case normalization.
        for mode in ['effort','raw']:
            r=R if mode=='effort' else np.ones_like(R)
            Y=rate(U,N,r)
            rng=np.random.default_rng(20261216+threshold*100+ci)
            sims=conditional(U,N,r,rng,B)
            def change(y):
                g=np.abs(y[...,i]-y[...,j])
                return np.abs(g[0]-g[1])
            delta=change(Y)
            sim=change(sims).mean(axis=1)
            obs=delta.mean()
            meta=dict(forest=forest,p=p,q=q,kind=kind,threshold=threshold,mode=mode)
            ext['y']=rate(ext.upper_count,ext.count_total,ext.effort_ratio if mode=='effort' else 1.)
            m=ext.pivot(index=['landscape_id','panel_id'],columns='taxon_key',values='y').reindex(columns=taxa)
            G=np.abs(Y[:,i]-Y[:,j])
            diff=np.abs(m.values[:,i]-m.values[:,j])
            cross=np.abs(diff[None,:,:]-G[:,None,:]).mean(axis=0)
            by_forest=pd.DataFrame(cross,index=m.index).groupby(level=0).mean()
            between=by_forest.mean().values
            ok=np.isfinite(between)
            if mode=='effort':
                for k,t in enumerate(taxa):
                    shifts.append(dict(**meta,taxon=t,y_p=Y[0,k],y_q=Y[1,k],q_minus_p=Y[1,k]-Y[0,k],n_p=int(N[0,k]),n_q=int(N[1,k])))
                    keep=(i!=k)&(j!=k)
                    if keep.any():leave.append(dict(**meta,removed=t,within=delta[keep].mean(),matched_n=sum(keep&ok),between_minus_within=np.mean((between-delta)[keep&ok]) if (keep&ok).any() else np.nan))
                for k,(l,h) in enumerate(zip(i,j)):
                    keys=dict(a=taxa[l],b=taxa[h])
                    detail.append(dict(**meta,**keys,gap_p=G[0,k],gap_q=G[1,k],within=delta[k],external_forests=by_forest[k].notna().sum(),between=between[k]))
                    for f,x in by_forest[k].dropna().items():
                        outside.append(dict(**meta,**keys,external=f,mean_cross=x))
            matched=delta[ok].mean() if ok.any() else np.nan
            other=between[ok].mean() if ok.any() else np.nan
            summ.append(dict(**meta,taxa=len(taxa),pairs=len(i),within=obs,median=np.median(delta),null_mean=sim.mean(),
                        lo=np.quantile(sim,.025),hi=np.quantile(sim,.975),p_upper=(1+(sim>=obs-1e-10).sum())/(B+1),
                        matched_pairs=sum(ok),external_forests=len(by_forest.dropna(how='all')),matched_within=matched,
                        matched_between=other,between_minus_within=other-matched))
for name,rows in [('repeat_summary',summ),('repeat_dyads',detail),('repeat_species',shifts),('repeat_deletions',leave),('repeat_external',outside)]:
    df=pd.DataFrame(rows)
    df.to_csv(out/(name+'.csv'),index=False)
    if name=='repeat_summary': print(df.query("mode=='effort' or kind=='season'").round(3).to_string(index=False))
