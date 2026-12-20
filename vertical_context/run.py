"""Inference of species, forest and sampling-context components; no prediction gate."""
import sys, tempfile, sqlite3, itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from v27.common import raw,z,excluded,rate
import numpy as np
import pandas as pd
from scipy.linalg import block_diag, null_space, cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import spearmanr
out=Path(__file__).resolve().parent
rng=np.random.default_rng(20261220)
eligible=raw.query("paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and count_total>0").copy()
assert not eligible.taxon_key.isna().any()
cols=['method','landscape_id','panel_id','taxon_key','lower_count','upper_count','count_total','effort_ratio']
archive=eligible[cols].copy()
assert not archive.duplicated(['panel_id','taxon_key']).any()
# Native Amana seasons: preserve the original binomial labels. Exact string matching only.
with tempfile.NamedTemporaryFile() as f:
    f.write(z.read('BatVerticalDB_v0.9_design.sqlite')); f.flush()
    with sqlite3.connect(f.name) as c:
        native=pd.read_sql("select panel_id,taxon_original,layer,count from native_observations where panel_id in ('tf_dry','tf_wet')",c)
a=native.pivot(index=['panel_id','taxon_original'],columns='layer',values='count').reset_index()
a=a[a.taxon_original.str.match(r'^[A-Z][a-z]+ [a-z]+$') & ~a.taxon_original.str.endswith(' sp')].copy()
a['taxon_key']=a.taxon_original.str.lower().str.replace(' ','_',regex=False)
a['method']='capture'; a['landscape_id']='Amana'; a['panel_id']='Amana_'+a.panel_id
a['lower_count']=a.low; a['upper_count']=a.high; a['count_total']=a.low+a.high; a['effort_ratio']=.3
a=a.query('count_total>0')[cols]
tai=[]
for s,l,u,ll,uu in [('Epomops buettikoferi',16,1,12,16),('Hypsignathus monstrosus',41,30,13,18),('Myonycteris torquata',11,53,27,183),('Nanonycteris veldkampi',0,14,1,30),('Scotonycteris ophiodon',1,4,0,12),('Scotonycteris zenkeri',5,1,5,5)]:
    for p,L,U,r in [('Tai_1996',l,u,1080/972),('Tai_1997',ll,uu,1800.75/1201.25)]:
        tai.append(['capture','Tai',p,s.lower().replace(' ','_'),L,U,L+U,r])
t=pd.DataFrame(tai,columns=cols)
temporal=pd.concat([a,t],ignore_index=True)
temporal.to_csv(out/'native_temporal_input.csv',index=False)
expanded=pd.concat([archive[~((archive.method=='capture')&(archive.landscape_id=='Amana'))],a,t],ignore_index=True)
# Approximate log odds with Jeffreys pseudo-count; effective n sensitivity changes variance, not y.
def response(d,rho):
    u=d.upper_count.to_numpy(float); l=d.lower_count.to_numpy(float); n=u+l
    y=np.log((u+.5)/(l+.5))-np.log(d.effort_ratio.to_numpy(float))
    v=(1/(u+.5)+1/(l+.5))*(1+(n-1)*rho)
    return y,v
def eq(x):
    x=np.asarray(x); return (x[:,None]==x[None,:]).astype(float)
def fit_reml(y,v,groups,K,boots=0):
    # Orthonormal within-group contrast basis eliminates independent panel intercepts.
    order=np.argsort(np.asarray(groups),kind='stable')
    _,sizes=np.unique(np.asarray(groups)[order],return_counts=True)
    Q=block_diag(*[null_space(np.ones((1,n))).T for n in sizes])
    Y=Q@y[order]; H=np.stack([Q@k[np.ix_(order,order)]@Q.T for k in K]); C=(Q*v[order])@Q.T
    m=len(Y); I=np.eye(m)
    def run(Y,start=None):
        def obj(theta):
            A=C+np.einsum('i,ijk->jk',theta,H)
            ch=cho_factor(A,check_finite=False); b=cho_solve(ch,Y,check_finite=False)
            inv=cho_solve(ch,I,check_finite=False)
            val=2*np.log(np.diag(ch[0])).sum()+Y@b
            grad=np.einsum('ijk,jk->i',H,inv-np.outer(b,b))
            return val,grad
        res=minimize(obj,np.ones(len(K)) if start is None else start,jac=True,bounds=[(0,None)]*len(K),method='L-BFGS-B',options={'ftol':1e-10,'maxiter':300})
        if not res.success:
            res=minimize(obj,np.maximum(res.x,.01),jac=True,bounds=[(0,None)]*len(K),method='L-BFGS-B',options={'ftol':1e-9,'maxiter':500})
        assert res.success,res.message
        return res.x,res.fun
    theta,dev=run(Y)
    draws=[]
    if boots:
        ch=np.linalg.cholesky(C+np.einsum('i,ijk->jk',theta,H))
        for _ in range(boots):
            draws.append(run(ch@rng.normal(size=m),np.maximum(theta,.01))[0])
    return theta,dev,np.array(draws)
def summaries(th):
    s,f,*rest=th; p=rest[0] if rest else 0
    tot=s+f+p
    return np.array([s,f,p,s/tot if tot>0 else np.nan,.5+np.arcsin(np.clip(s/tot,0,1))/np.pi if tot>0 else np.nan,.5+np.arcsin(np.clip((s+f)/tot,0,1))/np.pi if tot>0 else np.nan,np.sqrt(2*(f+p)),np.sqrt(2*p)])
fields=['var_species','var_species_forest','var_species_panel','species_fraction','model_cross_forest_rank','model_same_forest_rank','sd_same_species_between_forest_log_odds','sd_same_species_within_forest_log_odds']
models=[]; contrasts=[]
def model(data,label,method,min_n,rho,strict=False,boots=0):
    d=data.query('method==@method and count_total>=@min_n').copy()
    if strict: d=d[~d.landscape_id.isin(excluded)]
    y,v=response(d,rho); sf=d.taxon_key+'|'+d.landscape_id
    repeated=int((d.groupby(['taxon_key','landscape_id']).panel_id.nunique()>1).sum())
    K=[eq(d.taxon_key),eq(sf)]
    if repeated: K.append(np.eye(len(d)))
    th,dev,bt=fit_reml(y,v,d.panel_id,K,boots)
    row=dict(cohort=label,method=method,min_n=min_n,rho=rho,strict=strict,n=len(d),taxa=d.taxon_key.nunique(),forests=d.landscape_id.nunique(),panels=d.panel_id.nunique(),repeated_species_forest=repeated,reml_deviance=dev,bootstrap_n=boots)
    row.update(dict(zip(fields,summaries(th))))
    row['sd_signed_dyad_gap_change_between_forest']=np.sqrt(2)*row['sd_same_species_between_forest_log_odds']
    row['sd_signed_dyad_gap_change_within_forest']=np.sqrt(2)*row['sd_same_species_within_forest_log_odds'] if repeated else np.nan
    # Under the latent Gaussian model, conditional gap variation among rank-preserving pairs.
    arng=np.random.default_rng(913)
    shared=arng.normal(size=100000)*np.sqrt(2*th[0])
    noise=arng.normal(size=(2,100000))*np.sqrt(2*sum(th[1:]))
    x,y2=shared+noise[0],shared+noise[1]
    stable=x*y2>0
    row['model_mean_abs_gap_change_given_stable_order_logodds']=np.mean(np.abs(np.abs(x[stable])-np.abs(y2[stable]))) if stable.any() else np.nan
    if not repeated:
        for k in ['var_species_panel','model_same_forest_rank','sd_same_species_within_forest_log_odds']:row[k]=np.nan
    if boots:
        stat=np.array([summaries(b) for b in bt])
        for k,lo,hi in zip(fields,np.nanquantile(stat,.025,axis=0),np.nanquantile(stat,.975,axis=0)):
            if not repeated and k in ['var_species_panel','model_same_forest_rank','sd_same_species_within_forest_log_odds']:lo=hi=np.nan
            row[k+'_boot_lo']=lo;row[k+'_boot_hi']=hi
    models.append(row)
    print(label,method,min_n,rho,strict,len(d),np.round(th,3),flush=True)
    return d
for method in ['capture','acoustic']:
    model(archive,'archive',method,5,0,boots=80)
    for rho in [.02,.1,.144]:
        model(archive,'archive',method,5,rho)
    for n in [1,10]:
        model(archive,'archive',method,n,0)
    if method=='capture':
        ok=eligible.loc[eligible.archive_zero_unverified==0,cols]
        model(ok,'exclude_unverified_zero',method,5,0)
        for rho in [0,.02,.1]:
            model(archive,'archive',method,5,rho,strict=True)
for rho in [0,.02,.1,.144]:
    model(expanded,'season_expanded', 'capture',5,rho,boots=80 if rho==0 else 0)
model(expanded,'season_expanded','capture',1,0)
alt=expanded.copy();alt.loc[alt.panel_id=='Amana_tf_wet','effort_ratio']=1.
model(alt,'season_expanded_wet_effort1','capture',5,0)
pd.DataFrame(models).to_csv(out/'variance_components.csv',index=False)
# Observed contrasts, one row per panel pair, using shared taxa only. Dyads not independent.
def panel_pairs(data,cohort,method,min_n):
    d=data.query('method==@method and count_total>=@min_n').copy()
    d['p']=rate(d.upper_count,d.count_total,d.effort_ratio)
    d['eta']=response(d,0)[0]
    for (p,x),(q,y) in itertools.combinations(d.groupby('panel_id'),2):
        m=x.merge(y,on='taxon_key',suffixes=('_a','_b'))
        if len(m)<2:continue
        fa,fb=x.landscape_id.iloc[0],y.landscape_id.iloc[0]
        i,j=np.triu_indices(len(m),1)
        da=m.p_a.to_numpy()[i]-m.p_a.to_numpy()[j];db=m.p_b.to_numpy()[i]-m.p_b.to_numpy()[j]
        la=m.eta_a.to_numpy()[i]-m.eta_a.to_numpy()[j];lb=m.eta_b.to_numpy()[i]-m.eta_b.to_numpy()[j]
        same=da*db>0;rev=da*db<0;non=same|rev
        contrasts.append(dict(cohort=cohort,method=method,min_n=min_n,panel_a=p,panel_b=q,forest_a=fa,forest_b=fb,same_forest=fa==fb,shared_taxa=len(m),dyads=len(da),same=int(same.sum()),reverse=int(rev.sum()),ties=int((~non).sum()),rank_same=same.sum()/non.sum() if non.sum() else np.nan,spearman=spearmanr(m.p_a,m.p_b).statistic if m.p_a.nunique()>1 and m.p_b.nunique()>1 else np.nan,mean_species_shift_pp=np.mean(abs(m.p_b-m.p_a)),mean_abs_gap_change_pp=np.mean(abs(abs(da)-abs(db))),mean_abs_logodds_gap_change=np.mean(abs(abs(la)-abs(lb))),stable_gap_a_pp=np.mean(abs(da[same])) if same.any() else np.nan,stable_gap_b_pp=np.mean(abs(db[same])) if same.any() else np.nan,stable_abs_gap_change_pp=np.mean(abs(abs(da[same])-abs(db[same]))) if same.any() else np.nan))
for method in ['capture','acoustic']:
    for n in [1,5,10]:
        panel_pairs(archive,'archive',method,n)
for n in [1,5,10]:panel_pairs(expanded,'season_expanded','capture',n)
panel_pairs(alt,'season_expanded_wet_effort1','capture',5)
cp=pd.DataFrame(contrasts);cp.to_csv(out/'panel_pair_rank_gap.csv',index=False)
cp[cp.same_forest].to_csv(out/'within_forest_rank_gap.csv',index=False)
# Equal forest-pair weighting; descriptive, no dyad-level p values.
metrics=['rank_same','spearman','mean_species_shift_pp','mean_abs_gap_change_pp','mean_abs_logodds_gap_change','stable_abs_gap_change_pp']
cf=cp.groupby(['cohort','method','min_n','same_forest','forest_a','forest_b'],as_index=False)[metrics].mean()
cf.groupby(['cohort','method','min_n','same_forest'])[metrics].agg(['mean','count']).to_csv(out/'forest_pair_summary.csv')
# Forest deletion sensitivity for cross-forest descriptive summaries.
deletions=[]
for (cohort,method,n),d in cf[~cf.same_forest].groupby(['cohort','method','min_n']):
    for f in sorted(set(d.forest_a)|set(d.forest_b)):
        r=d[(d.forest_a!=f)&(d.forest_b!=f)]
        deletions.append(dict(cohort=cohort,method=method,min_n=n,deleted_forest=f,**r[metrics].mean().to_dict()))
pd.DataFrame(deletions).to_csv(out/'forest_deletion.csv',index=False)
# Temporal contrasts on matched species, forest-specific random slope dispersion around
# shared seasonal/year shift. Not a replication of season across forests.
tem=[]; matched=[]
for name,d in temporal.groupby('landscape_id'):
    for min_n in [1,5,10]:
        for rho in [0,.02,.1,.144]:
            x=d.query('count_total>=@min_n').copy()
            x['eta'],x['var']=response(x,rho)
            ps=sorted(x.panel_id.unique())
            if len(ps)!=2:continue
            m=x[x.panel_id==ps[0]].merge(x[x.panel_id==ps[1]],on='taxon_key',suffixes=('_a','_b'))
            if len(m)<3:continue
            delta=(m.eta_b-m.eta_a).to_numpy(); v=(m.var_a+m.var_b).to_numpy()
            if min_n==5 and rho==0:
                for j,r in m.iterrows():
                    matched.append(dict(forest=name,taxon_key=r.taxon_key,panel_a=ps[0],panel_b=ps[1],n_a=r.count_total_a,n_b=r.count_total_b,upper_share_a=rate(r.upper_count_a,r.count_total_a,r.effort_ratio_a),upper_share_b=rate(r.upper_count_b,r.count_total_b,r.effort_ratio_b),delta_logodds=delta[j],sampling_se=np.sqrt(v[j])))
            th,dev,b=fit_reml(delta,v,np.repeat(name,len(m)),[np.eye(len(m))],80 if min_n==5 and rho==0 else 0)
            w=1/(v+th[0]); mu=np.sum(w*delta)/w.sum(); se=np.sqrt(1/w.sum())
            tem.append(dict(forest=name,panel_a=ps[0],panel_b=ps[1],min_n=min_n,rho=rho,matched_taxa=len(m),mean_shift_logodds=mu,mean_shift_lo=mu-1.96*se,mean_shift_hi=mu+1.96*se,species_shift_sd=np.sqrt(th[0]),sd_boot_lo=np.sqrt(np.quantile(b,.025)) if len(b) else np.nan,sd_boot_hi=np.sqrt(np.quantile(b,.975)) if len(b) else np.nan))
pd.DataFrame(tem).to_csv(out/'temporal_hierarchical.csv',index=False)

pd.DataFrame(matched).to_csv(out/'matched_temporal_species.csv',index=False)
