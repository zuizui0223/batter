"""Matched trait-block commonality and conditional Wald tests; see PLAN.md."""
from pathlib import Path
import hashlib, json
import numpy as np
import pandas as pd
from scipy.linalg import helmert, cho_factor, cho_solve, null_space
from scipy.optimize import minimize
from scipy.stats import f

O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables'
F=['finger','peak','band','mass']
inputs=[]
def rd(p,**kwargs):
    p=Path(p); inputs.append(p);return pd.read_csv(p,**kwargs)
def db(name):return rd(D/(name+'.csv.gz'),low_memory=False)
T=db('traits').set_index('accepted_key');S=db('species').set_index('accepted_key')
B=db('trait_basis').query("trait=='digit3_over_digit5'").set_index('accepted_key').basis
U=pd.DataFrame({'finger':T.digit3_over_digit5.where(B.isin(['used in the synthesis','measured digits','one adult CT specimen'])),
                'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda x:x>0)
for v in rd(R/'analysis/trait_completion_v1/trait_overlay.csv').query("tier=='direct' and status=='filled'").itertuples():
    if v.key in U.index and pd.isna(U.loc[v.key,v.trait]):U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
s=rd(R/'analysis/niche_three_traits_v1/scaling.csv',index_col=0)
U=(np.log(U)-s.mean_log)/s.sd_log
U=U.join(S[['family','genus']]).join(T.foraging_group).rename(columns={'foraging_group':'guild'})
A=db('forest_species')
A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])]
a=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&(a.n>=10)].copy();a['block']=a.method+'|'+a.forest+'|'+a.panel
d=rd(R/'analysis/niche_three_traits_v1/multilayer_profiles.csv').drop(columns=F+['family','genus'])
def spread(r):
    n=np.array(json.loads(r.counts));e=np.array(json.loads(r.efforts));p=n/e;p/=p.sum();L=len(p);z=np.linspace(0,1,L);mu=p@z;v=p@((z-mu)**2);j=min(int(np.floor(mu*(L-1)+1e-12)),L-2);vmin=max(0,(mu-z[j])*(z[j+1]-mu));den=mu*(1-mu)-vmin
    return np.clip((v-vmin)/den,0,1) if den>1e-9 else np.nan
d['spread']=[spread(r) for r in d.itertuples()]
a=a.join(U,on='key').dropna(subset=['guild']);d=d.join(U,on='key').dropna(subset=['guild'])
for z in (a,d):
    z['panel_block']=z.block
    z['block']=z.block+'|'+z.guild
r=db('relatedness');names=sorted(set(r.species_a)|set(r.species_b));ix={k:i for i,k in enumerate(names)}
K0=np.eye(len(names));i=r.species_a.map(ix);j=r.species_b.map(ix)
assert len(r)==len(names)*(len(names)-1)//2 and not r[['species_a','species_b']].duplicated().any()
K0[i,j]=K0[j,i]=r.shared_history
eig,V=np.linalg.eigh(K0);K=(V*np.maximum(eig,1e-6))@V.T;sd=np.sqrt(K.diagonal());K/=sd[:,None]*sd[None,:]
p=R/'analysis/voice_bone_v1/inputs/phylogeny_mean20.npz';inputs.append(p)
phy=np.load(p);pn=list(phy['names']);pk=phy['K'];pi={k:i for i,k in enumerate(pn)}
for v in rd(R/'analysis/new_sources_v1/inputs/keys.csv').itertuples():
    if v.taxon_key in pi and v.accepted_key not in pi:pi[v.accepted_key]=pi[v.taxon_key]
    if v.taxon_key in ix and v.accepted_key not in ix:ix[v.accepted_key]=ix[v.taxon_key]
known=['db_effort','simultaneous_equal_design','published_effort']
sets={('binary',m):a[a.method==m] for m in ['capture','acoustic']}
sets.update({('native_effort',m):d[(d.method==m)&d.basis.isin(known)] for m in ['capture','acoustic']})
sets.update({('native_all',m):d[d.method==m] for m in ['capture','acoustic']})
guilds=['pooled','fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
assert set(a.guild.unique()).issubset(guilds) and set(d.guild.unique()).issubset(guilds)
cohorts=[('capture','pooled'),('capture','fruit'),('acoustic','pooled'),('acoustic','aerial')]
blocks={'wing_unique':[0],'acoustic_unique':[1,2],'all_traits':[0,1,2]}
cov=[];parts=[];coef=[];tests=[]

def prepare(h,y,lut):
    q=h[h.key.isin(lut)].dropna(subset=F+[y]).copy()
    q=q[q.groupby('block').key.transform('nunique')>=2]
    return q.reset_index(drop=True)

def design(q,y,lut,mat):
    keys=sorted(q.key.unique());inds=[lut[k] for k in keys]
    if len(set(inds))!=len(keys):return None
    if q.duplicated(['block','key']).any():return None
    A=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).values
    X=q[F].values;Y=q[y].values;XX=[];YY=[];ZZ=[]
    for ids in q.groupby('block').indices.values():
        H=helmert(len(ids),full=False);XX.append(H@X[ids]);YY.append(H@Y[ids]);ZZ.append(H@A[ids])
    if not XX:return None
    X=np.vstack(XX);Y=np.concatenate(YY);Z=np.vstack(ZZ)
    if len(Y)-len(F)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(F):return None
    return X,Y,np.array([Z@Z.T,Z@mat[np.ix_(inds,inds)]@Z.T])

def reml(des,no_phy=False):
    X,Y,H=des;Q=null_space(X.T);v=Q.T@Y;G=np.array([Q.T@h@Q for h in H]);I=np.eye(len(v))
    def obj(z):
        rr=np.expm1(z) if not no_phy else np.r_[np.expm1(z),0.]
        try:
            C=cho_factor(I+np.tensordot(rr,G,axes=1),check_finite=False)
            return 2*np.log(np.diag(C[0])).sum()+len(v)*np.log(max(v@cho_solve(C,v,check_finite=False)/len(v),1e-15))
        except (ValueError,np.linalg.LinAlgError):return 1e100
    k=1 if no_phy else 2
    opts=[minimize(obj,np.full(k,z),bounds=[(0,np.log1p(1e4))]*k,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-10}) for z in [0.,.25,2.]]
    ok=[o for o in opts if o.success and np.isfinite(o.fun)]
    if not ok:return None
    opt=min(ok,key=lambda o:o.fun);rr=np.expm1(opt.x)
    return np.r_[rr,0.] if no_phy else rr

def fit(des,rr,cols=range(4)):
    X,Y,H=des;X=X[:,list(cols)]
    C=cho_factor(np.eye(len(Y))+np.tensordot(rr,H,axes=1),check_finite=False)
    W=cho_solve(C,X,check_finite=False);inv=np.linalg.inv(X.T@W)
    b=inv@W.T@Y;e=Y-X@b
    rss=e@cho_solve(C,e,check_finite=False)
    return b,inv*rss/(len(Y)-len(cols)),float(rss)

def decomposition(des,rr):
    b,v,rss=fit(des,rr)
    rm=fit(des,rr,[3])[2]
    rw=fit(des,rr,[0,3])[2]
    ra=fit(des,rr,[1,2,3])[2]
    if rm<=1e-15 or min(ra,rw)<=1e-15:return None
    total=(rm-rss)/rm;uw=(ra-rss)/rm;ua=(rw-rss)/rm
    assert min(total,uw,ua)>-1e-8
    return b,v,dict(rss_mass=rm,rss_wing_mass=rw,rss_acoustic_mass=ra,rss_full=rss,
        total=total,wing_unique=uw,acoustic_unique=ua,shared=total-uw-ua,
        wing_partial=(ra-rss)/ra,acoustic_partial=(rw-rss)/rw)

def wald(b,C,ids,df):
    bb=b[ids];cc=C[np.ix_(ids,ids)]
    if not np.isfinite(cc).all() or np.linalg.matrix_rank(cc)<len(ids) or np.linalg.eigvalsh(cc).min()<=0:return np.nan
    return float(f.sf(bb@np.linalg.solve(cc,bb)/len(ids),len(ids),df))
    
def run(h,lab,m,g,y,restriction='guild',tree='full',primary=False,tag='all'):
    lut,mat=(pi,pk) if tree=='mean20' else (ix,K)
    h=h.copy()
    if restriction=='panel_only':h['block']=h.panel_block
    if restriction in ['family','genus']:
        h=h.dropna(subset=[restriction]);h['block']=h.block+'|'+h[restriction]
    q=prepare(h,y,lut)
    nsp=q.key.nunique();nf=q.forest.nunique();nb=q.block.nunique()
    base=dict(sample=lab,method=m,guild=g,outcome=y,restriction=restriction,tree=tree,tag=tag,primary=primary)
    c=dict(**base,raw_rows=len(h),raw_species=h.key.nunique(),complete_rows=len(h.dropna(subset=F+[y])),
           rows=len(q),forests=nf,species=nsp,blocks=nb,fit=False,inference=False,gate='')
    cov.append(c)
    if nf<3 or nsp<10:c['gate']='coverage';return q
    des=design(q,y,lut,mat)
    if des is None:c['gate']='rank_or_duplicate';return q
    rr=reml(des,tree=='no_phy')
    if rr is None:c['gate']='REML';return q
    decomp=decomposition(des,rr)
    if decomp is None:c['gate']='zero_RSS';return q
    b,vc,p=decomp;c['fit']=True;df=min(nf,nsp)-1;C=[vc];deletes=[];part_del=[]
    for axis in ['forest','key']:
        vals=[];pv=[]
        for u in q[axis].unique():
            qr=prepare(q[q[axis]!=u],y,lut);dd=design(qr,y,lut,mat)
            if dd is None:continue
            try:
                s=decomposition(dd,rr)
                if s is not None:vals.append(s[0]);pv.append(s[2])
            except (ValueError,np.linalg.LinAlgError):continue
        if len(vals)!=q[axis].nunique() or len(vals)<3:
            C.append(np.full((4,4),np.nan));deletes.append(np.full((2,4),np.nan));part_del.append([])
        else:
            r=np.array(vals);rrc=r-r.mean(0);C.append((len(r)-1)/len(r)*(rrc.T@rrc));deletes.append([r.min(0),r.max(0)]);part_del.append(pv)
    c['gate']='ok' if all(np.isfinite(x).all() for x in C) else 'deletion_rank'
    c['inference']=c['gate']=='ok'
    for k,term in enumerate(F):
        coef.append(dict(**base,term=term,rows=len(q),forests=nf,species=nsp,beta=b[k],
                         se_model=np.sqrt(C[0][k,k]),se_forest=np.sqrt(C[1][k,k]),se_species=np.sqrt(C[2][k,k]),
                         forest_min=deletes[0][0][k],forest_max=deletes[0][1][k],species_min=deletes[1][0][k],species_max=deletes[1][1][k],
                         iid_species_ratio=rr[0],phylo_ratio=rr[1]))
    p2=dict(**base,rows=len(q),forests=nf,species=nsp,contrast_df=len(des[1])-4,**p)
    for nm,ds in zip(['forest','species'],part_del):
        for t0 in ['total','wing_unique','acoustic_unique','shared']:
            p2[nm+'_'+t0+'_min']=min((v[t0] for v in ds),default=np.nan)
            p2[nm+'_'+t0+'_max']=max((v[t0] for v in ds),default=np.nan)
    parts.append(p2)
    for bname,ids in blocks.items():
        pp=[wald(b,z,ids,df) for z in C]
        tests.append(dict(**base,block_test=bname,df_num=len(ids),df_den=df,rows=len(q),forests=nf,species=nsp,
                          p_model=pp[0],p_forest=pp[1],p_species=pp[2],p=max(pp) if np.isfinite(pp).all() else np.nan))
    print(lab,m,g,y,restriction,tree,tag,nf,nsp,'block',round(p['total'],3),'unique',round(p['wing_unique'],3),round(p['acoustic_unique'],3),flush=True)
    return q

if __name__=='__main__':
    for (lab,m),h0 in sets.items():
        for g in guilds:
            h=h0 if g=='pooled' else h0[h0.guild==g]
            ys=['center'] if lab=='binary' else ['center','width','spread']
            for y in ys:
                pri=(lab=='binary' or lab=='native_effort' and y!='spread')
                q=run(h,lab,m,g,y,primary=pri)
                if lab=='binary' and (m,g) in cohorts:
                    # Same cohort for panel-only comparison, then same taxonomy restriction (all observed rows).
                    if g=='pooled':
                        run(q,lab,m,g,y,restriction='panel_only',tag='matched_guild_rows')
                    for rest in ['family','genus']:run(h,lab,m,g,y,restriction=rest,tag='taxonomy_restricted')
                    common=h[h.key.isin(pi)&h.key.isin(ix)]
                    run(common,lab,m,g,y,tag='tree_matched')
                    run(common,lab,m,g,y,tree='mean20',tag='tree_matched')
                    run(h,lab,m,g,y,tree='no_phy',tag='no_phy_sensitivity')
    
    C=pd.DataFrame(cov);P=pd.DataFrame(parts);E=pd.DataFrame(coef);Q=pd.DataFrame(tests);Q['p_holm']=np.nan
    sel=Q.primary & Q.p.notna()
    p=Q.loc[sel,'p'].sort_values();Q.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
    C.to_csv(O/'coverage.csv',index=False);P.to_csv(O/'variance_partition.csv',index=False);E.to_csv(O/'coefficients.csv',index=False);Q.to_csv(O/'block_tests.csv',index=False)
    # Cross-check exact inherited #134 primary joint results, not a new replication.
    old=rd(R/'analysis/within_guild_phylo_niche_v1/effects.csv')
    old=old[(old.tree=='full')&(old.spec=='joint')&old.primary]
    new=E[E.primary]
    k=['sample','method','guild','outcome','term']
    audit=old.merge(new,on=k,suffixes=('_134','_new'),how='outer',indicator=True)
    assert audit._merge.eq('both').all(),audit[audit._merge!='both'][k+['_merge']]
    for name in ['rows','forests','species']:assert (audit[name+'_134']==audit[name+'_new']).all()
    np.testing.assert_allclose(audit.beta_134,audit.beta_new,rtol=1e-5,atol=1e-7)
    audit=audit[k+['rows_134','forests_134','species_134','beta_134','beta_new']];audit['abs_difference']=(audit.beta_new-audit.beta_134).abs();audit.to_csv(O/'pr134_replay.csv',index=False)
    print('PR134 replay PASS',len(audit),'coefficients / max abs difference',audit.abs_difference.max())
    pd.DataFrame([{'path':str(p.relative_to(R)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
    print('PRIMARY TESTS',sel.sum())
    print(Q[Q.primary][['sample','method','guild','outcome','block_test','forests','species','p','p_holm']].to_string(index=False))
