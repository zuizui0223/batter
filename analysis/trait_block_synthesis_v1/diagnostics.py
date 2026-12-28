"""Post-fit acoustic PCA and capture congeneric influence diagnostics."""
import numpy as np
import pandas as pd
import run as M

pca=[];rows=[];membership=[];influence=[]
def models(q):
    des=M.design(q,'center',M.ix,M.K)
    rr=M.reml(des)
    b,C,p=M.decomposition(des,rr)
    j=[]
    for axis in ['forest','key']:
        dd=[]
        for u in q[axis].unique():
            qr=M.prepare(q[q[axis]!=u],'center',M.ix)
            d=M.design(qr,'center',M.ix,M.K)
            if d is not None:dd.append(M.fit(d,rr)[0])
        if len(dd)!=q[axis].nunique():j.append(np.full((4,4),np.nan))
        else:
            dd=np.array(dd);v=dd-dd.mean(0);j.append((len(v)-1)/len(v)*(v.T@v))
    return b,[C]+j,rr,p

for method,guild in M.cohorts:
    h=M.sets[('binary',method)];h=h if guild=='pooled' else h[h.guild==guild]
    q=M.prepare(h,'center',M.ix)
    unique=q.drop_duplicates('key')[['peak','band']].to_numpy()
    sd=unique.std(axis=0,ddof=1);z=(unique-unique.mean(0))/sd
    eig,V=np.linalg.eigh(np.cov(z.T));order=np.argsort(eig)[::-1];V=V[:,order];eig=eig[order]
    if V[:,0].sum()<0:V[:,0]*=-1
    if V[0,1]<0:V[:,1]*=-1
    # transform original slopes into coefficients per within-cohort acoustic PC score
    b,C,rr,_=models(q);W=np.zeros((2,4));W[:,1:3]=V.T*sd
    pc_b=W@b;pc_C=[W@z@W.T for z in C]
    # Check reconstruction and full model invariance: every original acoustic contribution is unchanged.
    x=q[['peak','band']].to_numpy();x=x-unique.mean(0)
    np.testing.assert_allclose((x/sd@V)@pc_b,x@b[1:3],rtol=1e-10,atol=1e-10)
    df=min(q.forest.nunique(),q.key.nunique())-1
    for j in range(2):
        ps=[M.wald(pc_b,c,[j],df) for c in pc_C]
        rows.append(dict(method=method,guild=guild,forests=q.forest.nunique(),species=q.key.nunique(),pc=j+1,
                         loading_peak=V[0,j],loading_band=V[1,j],trait_variance_fraction=eig[j]/eig.sum(),
                         beta=pc_b[j],se_model=np.sqrt(pc_C[0][j,j]),se_forest=np.sqrt(pc_C[1][j,j]),
                         se_species=np.sqrt(pc_C[2][j,j]),p=max(ps) if np.isfinite(ps).all() else np.nan))
P=pd.DataFrame(rows);P['holm_exploratory']=np.nan;p=P.p.dropna().sort_values();P.loc[p.index,'holm_exploratory']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
P.to_csv(M.O/'acoustic_pca_rotation.csv',index=False)
h=M.sets[('binary','capture')].dropna(subset=['genus']).copy()
h['block']=h.block+'|'+h.genus;q=M.prepare(h,'center',M.ix)
b,C,rr,p=models(q)
for k,h0 in q.groupby('key'):
    membership.append(dict(key=k,guild=h0.guild.iloc[0],genus=h0.genus.iloc[0],forests=h0.forest.nunique(),rows=len(h0)))
influence.append(dict(delete_axis='none',deleted='',guild='',rows=len(q),species=q.key.nunique(),forests=q.forest.nunique(),beta=b[0],wing_unique=p['wing_unique']))
for axis in ['key','genus','guild']:
    for u in q[axis].unique():
        h=q[q[axis]==u];qr=M.prepare(q[q[axis]!=u],'center',M.ix);des=M.design(qr,'center',M.ix,M.K)
        v=M.decomposition(des,rr) if des is not None else None
        influence.append(dict(delete_axis=axis,deleted=u,guild=';'.join(sorted(set(h.guild))),rows=len(qr),species=qr.key.nunique(),forests=qr.forest.nunique(),beta=v[0][0] if v else np.nan,wing_unique=v[2]['wing_unique'] if v else np.nan))
pd.DataFrame(membership).to_csv(M.O/'congeneric_membership.csv',index=False)
pd.DataFrame(influence).to_csv(M.O/'congeneric_influence.csv',index=False)
print(P.round(5).to_string(index=False))
print(pd.DataFrame(membership).to_string(index=False))
print(pd.DataFrame(influence).round(5).to_string(index=False))

# Coverage-only planning: hypothetical recovery of a missing measured trait set,
# never assign values or fit a model to those records.
targets=[];attr=[]
for method in ['capture','acoustic']:
    for sample in ['binary','native_effort']:
        h0=M.sets[(sample,method)]
        y='center' if sample=='binary' else 'width'
        for guild in M.guilds:
            h=h0 if guild=='pooled' else h0[h0.guild==guild]
            h=h[h[y].notna() & (h.family!='Pteropodidae')].copy()
            eligible=h[h.key.isin(M.ix)].copy()
            observed=eligible[M.F].notna().all(axis=1)
            def match(d):return d[d.groupby('block').key.transform('nunique')>=2]
            q=match(eligible[observed])
            attr.append(dict(method=method,sample=sample,guild=guild,reviewed_rows=len(h),
                reviewed_species=h.key.nunique(),tree_rows=len(eligible),tree_species=eligible.key.nunique(),
                complete_rows=int(observed.sum()),complete_species=eligible[observed].key.nunique(),
                matched_rows=len(q),matched_species=q.key.nunique(),matched_forests=q.forest.nunique()))
            for key,gg in eligible[~observed].groupby('key'):
                # Each trait is species-level; recover the missing set jointly, not a partial observation.
                missing=[x for x in M.F if gg[x].isna().all()]
                if not missing:continue
                z=match(eligible[observed | eligible.key.eq(key)])
                gains=(len(z)-len(q),z.key.nunique()-q.key.nunique(),z.forest.nunique()-q.forest.nunique())
                targets.append(dict(method=method,sample=sample,guild=guild,key=key,missing_traits=';'.join(missing),
                    source_rows=len(gg),source_forests=gg.forest.nunique(),gain_rows=gains[0],gain_species=gains[1],gain_forests=gains[2],
                    matched_species_after=z.key.nunique(),matched_forests_after=z.forest.nunique()))
pd.DataFrame(attr).to_csv(M.O/'coverage_attrition.csv',index=False)
pd.DataFrame(targets).sort_values(['method','sample','guild','gain_rows','gain_forests'],ascending=[True,True,True,False,False]).to_csv(M.O/'trait_acquisition_targets.csv',index=False)
