"""Exploratory recheck following PR137. No new full-trait imputations."""
from pathlib import Path
import sys, json, hashlib
import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.stats import f
O=Path(__file__).resolve().parent
R=O.parents[1]
sys.path.insert(0,str(O.parent/'trait_block_synthesis_v1'))
import run as M
rub=R/'analysis/complete_v1/inputs/rubio2014_annex1.csv'
r=pd.read_csv(rub).set_index('species')
np.testing.assert_allclose(r.D3partial,r.M3+r.FI3+r.FII3)
np.testing.assert_allclose(r.D5,r.M5+r.FI5+r.FII5)
r['partial_ratio']=r.D3partial/r.D5
r['partial_finger']=(np.log(r.partial_ratio)-np.log(r.partial_ratio).mean())/np.log(r.partial_ratio).std(ddof=0)
r.reset_index().to_csv(O/'measured_partial_digits.csv',index=False)
d=M.d.copy().join(r[['partial_finger']],on='key')
d=d[d.basis.isin(M.known)&d.method.isin(['capture','acoustic'])].copy()
# Validate inherited outcome and retain only genuine native layer profiles
for row in d.itertuples():
    n,e=np.array(json.loads(row.counts)),np.array(json.loads(row.efforts))
    assert len(n)==len(e)==row.L and len(n)>=3 and np.all(e>0) and n.sum()>=10
    p=n/e;p/=p.sum();z=np.linspace(0,1,len(n));mu=p@z;w=np.sqrt(p@((z-mu)**2))
    np.testing.assert_allclose([mu,w],[row.center,row.width],atol=1e-12)
d['center2']=d.center**2
# Compiled, not newly source-verified. Trace canonical source matches and paired sensitivity.
tv=pd.read_csv(R/'database/tables/trait_values.csv.gz',low_memory=False)
t=M.T
u=M.U
s=M.s
ov=pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv')
audit=[]
for key in sorted(d.key.unique()):
    a=tv[(tv.accepted_key==key)&tv.trait.isin(['peak_frequency_khz','call_bandwidth_khz'])]
    for trait,dbfield in [('peak','peak_frequency_khz'),('band','call_bandwidth_khz')]:
        val=np.exp(u.loc[key,trait]*s.loc[trait,'sd_log']+s.loc[trait,'mean_log']) if pd.notna(u.loc[key,trait]) else np.nan
        rows=a[(a.trait==dbfield)&np.isclose(a.value,val,rtol=1e-6,atol=1e-8)]
        ors=ov[(ov.key==key)&(ov.trait==trait)&(ov.tier=='direct')&(ov.status=='filled')&np.isclose(ov.value,val,rtol=1e-6,atol=1e-8)]
        sources=sorted(set(rows.source.dropna())|set(ors.source.dropna()))
        nonestimated=bool((rows.estimated.astype(str)=='0').any() or (pd.to_numeric(rows.estimated,errors='coerce')==0).any() or not ors.empty)
        audit.append(dict(key=key,trait=trait,value_khz=val,canonical_db=t.loc[key,dbfield],nonestimated=nonestimated,
                          functional_source=any('db:functional' in x for x in sources),sources='; '.join(sources)))
audit=pd.DataFrame(audit);audit.to_csv(O/'acoustic_provenance.csv',index=False)
def both(flag):
    a=audit.pivot(index='key',columns='trait',values=flag)
    return set(a.index[a['peak']&a['band']])
both_compiled=both('nonestimated');both_functional=both('functional_source')
d['acoustic_ok']=d.key.isin(both_compiled)
d['functional_pair']=d.key.isin(both_functional)
d.loc[~d.acoustic_ok,['peak','band']]=np.nan
# Paired re-source for the documented alternative same-species records; never use a congener.
v=tv[tv.source.eq('measured_traits.csv (sister species)') & tv.trait.isin(['peak_frequency_khz','call_bandwidth_khz'])].copy()
v=v[v.estimated.astype(str).isin(['0','0.0'])]
v=v.pivot_table(index='accepted_key',columns='trait',values='value',aggfunc='first').dropna()
dp=d.copy()
for key,row in v.iterrows():
    if key not in both_compiled:continue
    for f0,c in [('peak','peak_frequency_khz'),('band','call_bandwidth_khz')]:
        dp.loc[dp.key.eq(key),f0]=(np.log(row[c])-s.loc[f0,'mean_log'])/s.loc[f0,'sd_log']
# explicitly report used/replaced rows
d[['method','forest','panel_block','block','guild','key','L','n','counts','efforts','basis','center','width','spread','finger','partial_finger','peak','band','mass','functional_pair','acoustic_ok']].to_csv(O/'profiles.csv',index=False)
def prepare(h,y,terms,lut):
    q=h[h.key.isin(lut)].dropna(subset=[y]+terms).copy()
    q=q[q.groupby('block').key.transform('nunique')>=2]
    return q.reset_index(drop=True)
def design(q,y,terms,lut,K):
    if q.empty or q.duplicated(['block','key']).any():return None
    keys=sorted(q.key.unique());ids=[lut[k] for k in keys]
    if len(set(ids))!=len(ids):return None
    A=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).values
    XX=[];YY=[];ZZ=[]
    for ii in q.groupby('block').indices.values():
        H=helmert(len(ii),full=False)
        XX.append(H@q[terms].values[ii]);YY.append(H@q[y].values[ii]);ZZ.append(H@A[ii])
    X=np.vstack(XX);Y=np.concatenate(YY);Z=np.vstack(ZZ)
    if len(Y)-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
    return X,Y,np.array([Z@Z.T,Z@K[np.ix_(ids,ids)]@Z.T])
def fits(des,rr,terms):
    full=M.fit(des,rr,range(len(terms)))
    base_idx=[i for i,t in enumerate(terms) if t not in ('peak','band')]
    base=M.fit(des,rr,base_idx)
    return full,base,1-full[2]/base[2]
def holm(vals):
    vals=pd.Series(vals).dropna().sort_values()
    return pd.Series(np.minimum(1,np.maximum.accumulate(vals.to_numpy()*np.arange(len(vals),0,-1))),index=vals.index)
coverage=[];effects=[];blocks=[];deletions=[];holdout=[]
def run(h,label,y,terms,tree='full',primary=False):
    lut,K=(M.pi,M.pk) if tree=='mean20' else (M.ix,M.K)
    q=prepare(h,y,terms,lut)
    nsp=q.key.nunique();nf=q.forest.nunique();nb=q.block.nunique()
    ident=dict(cohort=label,outcome=y,tree=tree,primary=primary)
    rec=dict(**ident,raw_rows=len(h),rows=len(q),forests=nf,species=nsp,blocks=nb,
             contains_obscurus='artibeus_obscurus' in set(q.key),contains_fimbriatus='artibeus_fimbriatus' in set(q.key),
             terms=';'.join(terms),coverage_gate=nf>=3 and nsp>=10,fit=False,inference=False,reason='')
    coverage.append(rec)
    if nf<2 or nsp<4:rec['reason']='insufficient coverage';return
    des=design(q,y,terms,lut,K)
    if des is None:rec['reason']='rank or residual df';return
    rr=M.reml(des,tree=='no_phy')
    if rr is None:rec['reason']='REML';return
    (b,C,rss),base,r2=fits(des,rr,terms)
    rec['fit']=True;df=min(nf,nsp)-1
    # Interior variance is often tiny with three sites. Retain full baseline and deletion diagnostics.
    Cs=[C];ranges=[];r2ranges=[]
    for dim in ['forest','key']:
        vals=[];rv=[]
        for k in sorted(q[dim].unique()):
            sub=prepare(q[q[dim]!=k],y,terms,lut);dd=design(sub,y,terms,lut,K)
            if dd is None:continue
            (bb,_,_),_,r2d=fits(dd,rr,terms)
            vals.append(bb);rv.append(r2d)
            deletions.append(dict(**ident,deleted_dimension=dim,deleted=k,rows=len(sub),species=sub.key.nunique(),forests=sub.forest.nunique(),partial_r2=r2d,**dict(zip(terms,bb))))
        if len(vals)==q[dim].nunique() and len(vals)>=3:
            v=np.array(vals);v0=v-v.mean(0);Cs.append((len(v)-1)/len(v)*v0.T@v0)
        else:Cs.append(np.full_like(C,np.nan))
        ranges.append((np.min(vals,axis=0),np.max(vals,axis=0)) if vals else (np.full(len(terms),np.nan),)*2)
        r2ranges.append((min(rv),max(rv)) if rv else (np.nan,np.nan))
    rec['inference']=bool(rec['coverage_gate'] and all(np.isfinite(c).all() for c in Cs))
    rec['reason']='ok' if rec['inference'] else ('coverage gate' if not rec['coverage_gate'] else 'deletion rank')
    ids=[terms.index(x) for x in ['peak','band']]
    p=[M.wald(b,c,ids,df) for c in Cs]
    # Optional inferential numbers only when gates and covariance pass; 3 forests still exploratory.
    pp=max(p) if rec['inference'] and np.isfinite(p).all() else np.nan
    blocks.append(dict(**ident,rows=len(q),species=nsp,forests=nf,residual_df=len(des[1])-len(terms),df_conservative=df,
                       partial_r2=r2,rss_base=base[2],rss_full=rss,p_model=p[0],p_forest=p[1],p_species=p[2],p=pp,
                       forest_r2_min=r2ranges[0][0],forest_r2_max=r2ranges[0][1],species_r2_min=r2ranges[1][0],species_r2_max=r2ranges[1][1],
                       iid_species_ratio=rr[0],phylo_ratio=rr[1]))
    for i,t0 in enumerate(terms):
        effects.append(dict(**ident,term=t0,beta=b[i],se_model=np.sqrt(Cs[0][i,i]),se_forest=np.sqrt(Cs[1][i,i]),se_species=np.sqrt(Cs[2][i,i]),forest_min=ranges[0][0][i],forest_max=ranges[0][1][i],species_min=ranges[1][0][i],species_max=ranges[1][1][i]))
    if primary:
        # Predict held forest's within-panel contrasts, not absolute values or species BLUPs.
        for forest in sorted(q.forest.unique()):
            train=prepare(q[q.forest!=forest],y,terms,lut)
            test=prepare(q[q.forest==forest],y,terms,lut)
            de=design(train,y,terms,lut,K)
            # held panel may have rank < full, but predictions are valid without full rank.
            if de is None: continue
            pr=M.reml(de,tree=='no_phy')
            if pr is None:continue
            (bf,_,_), (bb,_,_),_=fits(de,pr,terms)
            xs=[];ys=[]
            for ii in test.groupby('block').indices.values():
                H=helmert(len(ii),full=False);xs.append(H@test[terms].values[ii]);ys.append(H@test[y].values[ii])
            if not xs:continue
            X,Y=np.vstack(xs),np.concatenate(ys)
            baseidx=[i for i,t0 in enumerate(terms) if t0 not in ('peak','band')]
            mse0=np.mean((Y-X[:,baseidx]@bb)**2);mse1=np.mean((Y-X@bf)**2)
            holdout.append(dict(**ident,held_forest=forest,train_rows=len(train),train_species=train.key.nunique(),test_rows=len(test),test_contrasts=len(Y),mse_mass=mse0,mse_full=mse1,delta_mse=mse0-mse1))
    print(label,y,tree,nf,nsp,len(q),rec['reason'],round(r2,4),p,flush=True)

fruit=d[(d.method=='capture')&(d.guild=='fruit')]
ac=['peak','band','mass']
for outcome in ['width','spread']:
    run(fruit,'fruit_acoustic_available',outcome,ac,primary=True)
    run(fruit,'fruit_acoustic_available',outcome,ac,tree='mean20')
    run(fruit,'fruit_acoustic_available',outcome,ac,tree='no_phy')
    run(fruit,'fruit_full_wing_matched_acoustic',outcome,ac+['finger'])
    run(fruit.dropna(subset=['finger']),'fruit_full_wing_matched_no_wing',outcome,ac)
    run(fruit,'fruit_Rubio_partial_measured',outcome,ac+['partial_finger'])
    run(fruit[fruit.functional_pair],'fruit_functional_pair',outcome,ac)
    run(dp[(dp.method=='capture')&(dp.guild=='fruit')],'fruit_alternative_paired_source',outcome,ac)
    run(fruit[fruit.basis!='simultaneous_equal_design'],'fruit_quantified_effort_only',outcome,ac)
    for (method,guild),h in d.groupby(['method','guild']):
        if (method,guild)!=('capture','fruit'):
            run(h,method+'_'+guild+'_coverage',outcome,ac)
run(fruit,'fruit_acoustic_center_conditioned','width',ac+['center','center2'])
C=pd.DataFrame(coverage);B=pd.DataFrame(blocks);B['p_holm']=np.nan
sel=B.primary&B.p.notna();B.loc[sel,'p_holm']=holm(B.loc[sel,'p'])
C.to_csv(O/'coverage.csv',index=False);B.to_csv(O/'block_tests.csv',index=False)
pd.DataFrame(effects).to_csv(O/'coefficients.csv',index=False)
pd.DataFrame(deletions).to_csv(O/'deletions.csv',index=False)
pd.DataFrame(holdout).to_csv(O/'holdout.csv',index=False)
paths=set(M.inputs)|{rub,R/'database/tables/trait_values.csv.gz',O.parent/'trait_block_synthesis_v1/run.py'}
pd.DataFrame([dict(path=str(p.relative_to(R)),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(paths)]).to_csv(O/'input_receipts.csv',index=False)
