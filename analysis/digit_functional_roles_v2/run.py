"""Public direct digit lengths: static vertical position versus repeated-species structure response."""
from pathlib import Path
import hashlib, json, warnings
import numpy as np
import pandas as pd
from scipy.linalg import null_space, cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import t
O=Path(__file__).resolve().parent; R=O.parents[1]; DB=R/'database/tables'
G=['fruit','aerial','animal_glean','nectar','omnivore','flutter','trawl','blood']
SKE=['d3','d5','fa','mass']; ACO=SKE+['peak','band']; GEO=SKE+['ar','wl']; FULL=ACO+['ar','wl']
MODELS={'skeleton':SKE,'acoustic':ACO,'geometry':GEO,'full':FULL}
inputs=[]
def load(p):
    p=R/p; inputs.append(p); return pd.read_csv(p,low_memory=False)
def read(f): return load('database/tables/'+f+'.csv.gz')
T=read('traits').set_index('accepted_key'); S=read('species').set_index('accepted_key')
V=read('trait_values'); B=read('trait_basis')
# Rebuild exactly the reviewed source-specific triplets, never infer missing phalanges.
fields=['digit3_mm','digit5_mm','forearm_mm']
ok=V.source.str.contains(r'Castillo-Figueroa 2020|Husson 1962|Byamungu et al. 2021|Roemer et al. 2019 table IV|EuroBaTrait.*CACCHI',regex=True,na=False)
x=V[ok&V.trait.isin(fields)&V.estimated.eq(0)&V.accepted_key.notna()&V.unit.eq('mm')&V.value.gt(0)&~V.life_stage.fillna('').str.contains('subadult|juvenile',case=False)].copy()
x=x[~((x.accepted_key=='molossops_temminckii')&x.source.str.contains('Castillo'))&~x.note.fillna('').str.startswith('hold')]
x['specimen']=x.specimen.fillna('source_summary')
idx=['accepted_key','source','specimen']
m=x.pivot_table(index=idx,columns='trait',values='value',aggfunc='mean').dropna(subset=fields)
n=x.pivot_table(index=idx,columns='trait',values='n',aggfunc='min').reindex(m.index)
m['min_n']=n.reindex(columns=fields).min(axis=1,skipna=False); m=m.reset_index()
m.to_csv(O/'source_triplets.csv',index=False)
assert len(m)==208 and m.accepted_key.nunique()==133
assert 'artibeus_obscurus' not in set(m.accepted_key)
for f in fields:m['log_'+f]=np.log(m[f])
lf=['log_'+f for f in fields]
def agg(h):
    b=h.groupby(['accepted_key','source'])[lf].mean().groupby('accepted_key').mean()
    return pd.DataFrame({'d3':b.log_digit3_mm-b.log_forearm_mm,'d5':b.log_digit5_mm-b.log_forearm_mm,'fa':b.log_forearm_mm})
raw={'direct':agg(m),'castillo':agg(m[m.source.str.contains('Castillo')]),'castillo_n3':agg(m[m.source.str.contains('Castillo')&m.min_n.ge(3)])}
mu=raw['direct'].mean();sd=raw['direct'].std()
assert (sd>0).all()
digit={k:(v-mu)/sd for k,v in raw.items()}
scales=[dict(trait=c,mean_log=mu[c],sd_log=sd[c],n=raw['direct'][c].count()) for c in ['d3','d5','fa']]
# Acoustic and body size preserve #134's compiled source/overlay rules.
U=pd.DataFrame({'peak':T.peak_frequency_khz,'band':T.call_bandwidth_khz,'mass':T.mass_g}).where(lambda z:z>0)
over=load('analysis/trait_completion_v1/trait_overlay.csv')
for v in over.query("tier=='direct' and status=='filled'").itertuples():
    if v.key in U.index and v.trait in U.columns and pd.isna(U.loc[v.key,v.trait]):U.loc[v.key,v.trait]=v.value
U.loc[S.family.reindex(U.index).eq('Pteropodidae'),['peak','band']]=np.nan
us=load('analysis/niche_three_traits_v1/scaling.csv').set_index('Unnamed: 0')
for c in U.columns:scales.append(dict(trait=c,mean_log=us.loc[c,'mean_log'],sd_log=us.loc[c,'sd_log'],n=U[c].count()))
# In particular A. fimbriatus acoustic missingness was not filled in this analysis.
assert U.loc['artibeus_fimbriatus',['peak','band']].isna().any()
U=(np.log(U)-us.mean_log.reindex(U.columns))/us.sd_log.reindex(U.columns)
for c,f in [('ar','aspect_ratio'),('wl','wing_loading_N_m2')]:
    elig=B[B.trait.eq(f)].set_index('accepted_key').basis.isin(['median of measured sources','value used in the synthesis'])
    measured=V[V.trait.eq(f)&V.estimated.eq(0)&V.value.gt(0)].accepted_key
    v=np.log(T[f].where(T[f].gt(0)&elig.reindex(T.index,fill_value=False)&T.index.isin(measured)))
    U[c]=(v-v.mean())/v.std()
    scales.append(dict(trait=c,mean_log=v.mean(),sd_log=v.std(),n=v.count()))
sc=pd.DataFrame(scales);sc.to_csv(O/'trait_scales.csv',index=False)
sdmap=sc.set_index('trait').sd_log.to_dict()
U=U.join(S[['family','genus']]).join(T.foraging_group.rename('guild'))
fulltraits=U.join(digit['direct'])
fulltraits.loc[raw['direct'].index].reset_index().to_csv(O/'traits.csv',index=False)
# Matched direct ratios must equal species log(D3)-log(D5) from the original source groups.
assert np.allclose(raw['direct'].d3-raw['direct'].d5, (m.groupby(['accepted_key','source'])[lf].mean().groupby('accepted_key').mean().eval('log_digit3_mm-log_digit5_mm')).reindex(raw['direct'].index))
A=read('forest_species')
A=A[~A.landscape_id.isin(['Greensboro','Morro_do_Elefante'])&~A.panel.str.contains('A[+]:erasmy|A:Madre_Selva_2012',na=False)&A.value_kind.str.startswith('share')&A.method.isin(['capture','acoustic'])]
a=A.groupby(['method','landscape_id','panel','accepted_key']).agg(center=('upper_share','mean'),n=('records','sum')).reset_index().rename(columns={'landscape_id':'forest','accepted_key':'key'})
a=a[a.center.between(0,1)&a.n.ge(10)].copy()
a['block0']=a.method+'|'+a.forest+'|'+a.panel
d=load('analysis/niche_three_traits_v1/multilayer_profiles.csv').drop(columns=['finger','peak','band','mass','family','genus']).rename(columns={'block':'block0'})
def profile(r):
    n=np.array(json.loads(r.counts)); e=np.array(json.loads(r.efforts)); assert len(n)==len(e)==r.L and r.L>=3 and (e>0).all() and (n>=0).all()
    p=n/e;p/=p.sum();z=np.linspace(0,1,len(p));u=p@z;v=p@((z-u)**2)
    j=min(int(np.floor(u*(len(z)-1)+1e-12)),len(z)-2)
    vmin=max(0.,(u-z[j])*(z[j+1]-u));den=u*(1-u)-vmin
    return u,np.sqrt(v),np.clip((v-vmin)/den,0,1) if den>1e-9 else np.nan
pr=np.asarray([profile(r) for r in d.itertuples()])
assert np.allclose(pr[:,:2],d[['center','width']],atol=1e-9)
d[['center','width','spread']]=pr
d=d[d.basis.isin(['db_effort','published_effort','simultaneous_equal_design'])].copy()
def attach(h,source='direct'):
    q=h.join(U,on='key').join(digit[source],on='key')
    q=q[q.guild.isin(G)&q.family.notna()].copy()
    q['block']=q.block0+'|'+q.guild+'|'+q.family
    assert not q[['block','key']].duplicated().any()
    return q.reset_index(drop=True)
env=pd.concat([load('analysis/gedi_layer_gap_v1/environment.csv'),load('analysis/acoustic_gedi_expansion_v1/environment_new.csv')],ignore_index=True)
es=load('analysis/gedi_layer_gap_v1/environment_scale.csv').set_index('Unnamed: 0')
metrics=['upper30','upper','lower']
env[metrics]=(env[metrics]-es.loc[metrics,'mean'])/es.loc[metrics,'sd']
assert not env[['forest','support']].duplicated().any()
def get_env(h,support='primary'):
    return h.join(env[env.eligible&env.support.eq(support)].set_index('forest')[metrics],on='forest',how='inner')
# Canonical phylogeny matrices, exact aliases only, never use genus fallback.
r=read('relatedness');names=sorted(set(r.species_a)|set(r.species_b));ix={k:i for i,k in enumerate(names)}
K0=np.eye(len(names));i=r.species_a.map(ix);j=r.species_b.map(ix)
assert len(r)==len(names)*(len(names)-1)//2 and not r[['species_a','species_b']].duplicated().any()
K0[i,j]=K0[j,i]=r.shared_history
ev,P=np.linalg.eigh(K0);K=(P*np.maximum(ev,1e-6))@P.T;ss=np.sqrt(K.diagonal());K/=ss[:,None]*ss[None,:]
f=R/'analysis/voice_bone_v1/inputs/phylogeny_mean20.npz';inputs.append(f)
p=np.load(f);pi={k:i for i,k in enumerate(p['names'])};PK=p['K']
for z in load('analysis/new_sources_v1/inputs/keys.csv').itertuples():
    for l in (ix,pi):
        if z.taxon_key in l and z.accepted_key not in l:l[z.accepted_key]=l[z.taxon_key]
pd.DataFrame([dict(taxa=len(names),min_eig_before=ev.min(),max_abs_repair=np.abs(K-K0).max(),min_eig_after=np.linalg.eigvalsh(K).min())]).to_csv(O/'phylogeny_audit.csv',index=False)
def cohort(h,name):
    if name=='capture_phyllo' or name=='capture_phyllo_broad':
        q=h[h.method.eq('capture')&h.family.eq('Phyllostomidae')].copy()
        if name.endswith('broad'):q['block']=q.block0+'|'+q.family
        return q
    if name in ['capture_fruit','capture_nonfruit']:
        z=h[h.method.eq('capture')&h.family.eq('Phyllostomidae')]
        return z[z.guild.eq('fruit') if name.endswith('_fruit') else z.guild.ne('fruit')]
    if name=='acoustic_aerial':return h[h.method.eq('acoustic')&h.guild.eq('aerial')]
    return h[h.method.eq(name.split('_')[0])]
def prep(h,terms,y,lookup,ee):
    q=h.loc[h.key.isin(lookup)].dropna(subset=terms+[y]+ee).copy()
    while True:
        n=len(q);q=q[q.groupby('block').key.transform('nunique').ge(2)]
        if ee:q=q[q.groupby('key').forest.transform('nunique').ge(2)]
        if len(q)==n:break
    return q.reset_index(drop=True)
def terms_for(cols,ee):return [c+'@'+e for e in ee for c in cols] if ee else cols.copy()
def design(q,cols,y,lookup,mat,ee,min_df=4,equal=True):
    if not len(q):return None
    keys=sorted(q.key.unique());ind=[lookup[k] for k in keys]
    if len(set(ind))!=len(keys):return None
    Z=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).values
    B0=pd.get_dummies(q.block,dtype=float).values
    C=np.column_stack([B0,Z]) if ee else B0
    w=np.sqrt(len(q)/q.forest.nunique()/q.groupby('forest').key.transform('size').values) if equal else np.ones(len(q))
    Q=null_space((C*w[:,None]).T).T
    X=np.column_stack([q[cols].values*q[e].values[:,None] for e in ee]) if ee else q[cols].values
    X=Q@(X*w[:,None]);Y=Q@(q[y].values*w)
    if len(Y)-X.shape[1]<min_df or np.linalg.matrix_rank(X,tol=1e-9)<X.shape[1]:return None
    M=mat[np.ix_(ind,ind)]
    # random species/shared-history intercepts or environment-weighted species slopes;
    # for dual environments two independent slope matrices with equal variance parameters.
    H=np.zeros((2,len(Y),len(Y)))
    for e in ee or [None]:
        W=Q@(Z*w[:,None]*(q[e].values[:,None] if e else 1.))
        H+=np.array([W@W.T,W@M@W.T])
    return X,Y,H
def gls(des,ratios=None,no_phy=False):
    if des is None:return None
    X,Y,H=des;n,p=X.shape
    if ratios is None:
        Q=null_space(X.T);r=Q.T@Y;G0=np.array([Q.T@h@Q for h in H]);I=np.eye(len(r))
        def obj(v):
            rr=np.expm1(v) if not no_phy else np.r_[np.expm1(v),0.]
            try:
                C=cho_factor(I+np.tensordot(rr,G0,axes=1),check_finite=False)
                return 2*np.log(np.diag(C[0])).sum()+len(r)*np.log(max(r@cho_solve(C,r,check_finite=False)/len(r),1e-15))
            except (ValueError,np.linalg.LinAlgError):return 1e100
        k=1 if no_phy else 2
        oo=[minimize(obj,np.full(k,v),bounds=[(0,np.log1p(1e4))]*k,method='L-BFGS-B',options={'maxiter':200,'ftol':1e-10}) for v in [0.,.25,2.]]
        good=[o for o in oo if o.success and np.isfinite(o.fun)];o=min(good or oo,key=lambda u:u.fun)
        ratios=np.expm1(o.x);ratios=np.r_[ratios,0.] if no_phy else ratios
        conv=bool(good)
    else:conv=True
    try:
        C=cho_factor(np.eye(n)+np.tensordot(ratios,H,axes=1),check_finite=False)
        W=cho_solve(C,X,check_finite=False);inv=np.linalg.inv(X.T@W)
        b=inv@W.T@Y;res=Y-X@b;loss=res@cho_solve(C,res,check_finite=False)
        se=np.sqrt(np.maximum(0,np.diag(inv)*loss/(n-p)))
        return b,se,ratios,conv,inv*loss/(n-p),C
    except (ValueError,np.linalg.LinAlgError):return None
def loss(X,Y,C):
    if not X.shape[1]:return float(Y@cho_solve(C,Y))
    W=cho_solve(C,X);b=np.linalg.solve(X.T@W,W.T@Y);v=Y-X@b
    return float(v@cho_solve(C,v))
def transformed(des,cols,ee):
    X,Y,H=des;Z=X.copy()
    a=cols.index('d3');b=cols.index('d5')
    for j in range(len(ee) or 1):
        i=j*len(cols)+a;k=j*len(cols)+b
        D=X[:,i]*sdmap['d3'];V=X[:,k]*sdmap['d5']
        Z[:,i]=D-V;Z[:,k]=(D+V)/2
    return Z
def contrast_matrix(cols,ee):
    terms=terms_for(cols,ee);C=list(np.eye(len(terms)));labels=terms.copy()
    for j,e in enumerate(ee or ['static']):
        u=np.zeros(len(terms));v=u.copy();i=j*len(cols)+cols.index('d3');k=j*len(cols)+cols.index('d5')
        u[i]=np.log(1.1)/sdmap['d3'];u[k]=-np.log(1.1)/sdmap['d5'];v[i]=u[i];v[k]=-u[k]
        C.extend([u,v]);labels.extend(['d3_minus_d5_10pct@'+e,'d3_plus_d5_10pct@'+e])
    return np.array(C),labels
coverage=[];effects=[];nested=[];deletions=[];diagnostics=[];hold=[];mainfits=[]
PRIMARY=['capture_phyllo','acoustic_aerial']
def analyze(h,lab,dataset,y,model,ee=(),subset='all',tree='full',primary=False,matched_keys=None, equal=True):
    ee=list(ee);cols=MODELS[model];terms=terms_for(cols,ee)
    lookup,mat=(pi,PK) if tree=='mean20' else (ix,K)
    complete=h.dropna(subset=cols+[y]+ee)
    if matched_keys is not None:h=h[h[['block','key']].apply(tuple,axis=1).isin(matched_keys)]
    q=prep(h,cols,y,lookup,ee)
    row=dict(cohort=lab,dataset=dataset,outcome=y,model=model,environment='+'.join(ee) or 'static',subset=subset,tree=tree,primary=primary,raw_rows=len(h),complete_rows=len(complete),missing_tree_species=complete[~complete.key.isin(lookup)].key.nunique(),rows=len(q),forests=q.forest.nunique(),species=q.key.nunique(),blocks=q.block.nunique(),repeat_species=int(q.groupby('key').forest.nunique().ge(2).sum()),terms=len(terms),dims=0,fit=False,converged=False,complete_deletions=False,forest_names='|'.join(sorted(q.forest.unique())))
    coverage.append(row)
    nsp=row['species'];nf=row['forests']
    if nf<4 or nsp<max(10,len(terms)+3):return None
    ds=design(q,cols,y,lookup,mat,ee,equal=equal)
    if ds is None:return None
    X,Y,H=ds;row['dims']=len(Y)
    so=gls(ds,no_phy=tree=='no_phy')
    if so is None:return None
    b,se,ratios,conv,V,C=so;row['fit']=True;row['converged']=conv
    M,names=contrast_matrix(cols,ee);bb=M@b;se=np.sqrt(np.maximum(0,np.diag(M@V@M.T)))
    dvs=[];exts=[]
    for axis in ['forest','key']:
        vals=[]
        for k in sorted(q[axis].unique()):
            z=prep(q[q[axis]!=k],cols,y,lookup,ee)
            w=gls(design(z,cols,y,lookup,mat,ee,min_df=2,equal=equal),ratios)
            if w is not None:
                co=M@w[0];vals.append(co)
                if primary:
                    for j,term in enumerate(names):deletions.append(dict(cohort=lab,outcome=y,environment=row['environment'],delete=axis,id=k,term=term,beta=co[j]))
        if len(vals)==q[axis].nunique() and len(vals)>=3:
            v=np.array(vals);dvs.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)));exts.append([v.min(0),v.max(0)])
        else:dvs.append(np.full(len(names),np.nan));exts.append([np.full(len(names),np.nan)]*2)
    row['complete_deletions']=bool(np.isfinite(dvs).all())
    err=np.maximum.reduce([se]+dvs) if conv else np.full(len(names),np.nan);df=min(nf,nsp)-1
    full=loss(X,Y,C);null=loss(X[:,:0],Y,C)
    for i,term in enumerate(names):
        p=2*t.sf(abs(bb[i]/err[i]),df) if np.isfinite(err[i]) and err[i]>0 else np.nan
        ci=t.ppf(.975,df)*err[i]
        effects.append(dict(**row,term=term,beta=bb[i],lo=bb[i]-ci,hi=bb[i]+ci,p=p,se_model=se[i],se_forest=dvs[0][i],se_species=dvs[1][i],forest_delete_min=exts[0][0][i],forest_delete_max=exts[0][1][i],species_delete_min=exts[1][0][i],species_delete_max=exts[1][1][i],iid_species_ratio=ratios[0],phylo_ratio=ratios[1]))
    z=X/np.linalg.norm(X,axis=0);corr=z.T@z;vif=np.diag(np.linalg.inv(corr))
    diagnostics.append(dict(**row,condition=np.linalg.cond(z),d3_d5_r=corr[0,1],max_vif=vif.max(),max_vif_term=terms[int(vif.argmax())],vif_json=json.dumps(dict(zip(terms,vif))),full_R2=1-full/null))
    Z=transformed(ds,cols,ee);rot=loss(Z,Y,C);assert np.isclose(rot,full,rtol=1e-7,atol=1e-12),(rot,full)
    if model=='full' and subset=='all' and tree=='full':
        groups={'d3':['d3'],'d5':['d5'],'digits':['d3','d5'],'audio':['peak','band'],'geometry':['ar','wl'],'peak':['peak'],'band':['band'],'mass':['mass'],'fa':['fa']}
        for nm,rr in groups.items():
            jj=[i for i,c in enumerate(terms) if c.split('@')[0] not in rr]
            red=loss(X[:,jj],Y,C)
            nested.append(dict(**row,drop=nm,full_R2=1-full/null,reduced_R2=1-red/null,conditional_partial_R2=(red-full)/red,full_loss=full,reduced_loss=red,rotation_loss=rot))
    return q,ds,so
# Synthetic exact FE recovery and rotation before using the biological response.
def synthetic():
    rng=np.random.default_rng(8011);n=12;keys=[str(k) for k in range(n)]
    lookup={k:i for i,k in enumerate(keys)}
    z=pd.DataFrame(rng.normal(size=(n,len(SKE))),index=keys,columns=SKE)
    h=[]
    for f,e in enumerate([-1.2,-.5,.2,1.4,1.9]):
        for i,k in enumerate(keys):
            h.append(dict(key=k,forest=str(f),block=str(f),upper30=e,center=0,**z.loc[k].to_dict()))
    h=pd.DataFrame(h); b=np.array([.11,-.09,.04,.02])
    for ee in [[],['upper30']]:
        X=h[SKE].values*(h.upper30.values[:,None] if ee else 1.)
        h['center']=X@b+h.forest.astype(int)*.07+(h.key.astype(int)*.05 if ee else 0.)
        ds=design(h,SKE,'center',lookup,np.eye(n),ee)
        fit=np.linalg.lstsq(ds[0],ds[1],rcond=None)[0];assert np.allclose(fit,b,atol=1e-10)
        assert np.allclose(ds[1],ds[0]@fit,atol=1e-10)
synthetic()
# Main all-forest position and structural response: no dyad duplication.
labels=PRIMARY+['capture_all','capture_fruit','capture_nonfruit','acoustic_all','capture_phyllo_broad']
aa=attach(a);dd=attach(d)
for lab in labels:
    h=cohort(aa,lab)
    for ee in [[],['upper30'],['lower']]:
        if ee and lab=='capture_phyllo_broad':continue
        data=get_env(h) if ee else h
        for model in MODELS:
            pri=lab in PRIMARY and model=='full'
            out=analyze(data,lab,'binary','center',model,ee,primary=pri)
            if pri and out is not None:
                mainfits.append((lab,ee,out[0]))
        print(lab,ee or 'static','done',flush=True)
# Focused robustness: source, stricter capture threshold, equal vs row weight, ancestry.
for lab in PRIMARY+['capture_nonfruit']:
    for ee in [[],['upper30'],['lower']]:
        h=cohort(aa,lab);data=get_env(h) if ee else h
        for m0 in ['skeleton','full']:
            for s0 in ['castillo','castillo_n3']:
                z=cohort(attach(a,s0),lab);z=get_env(z) if ee else z
                analyze(z,lab,'binary','center',m0,ee,subset=s0)
            analyze(data[data.n.ge(20)],lab,'binary','center',m0,ee,subset='n20')
            analyze(data[data.forest.ne('BDFFP')],lab,'binary','center',m0,ee,subset='no_BDFFP')
            if ee==['upper30']:
                analyze(get_env(h),lab,'binary','center',m0,['upper'],subset='upper20')
                analyze(get_env(h,'near'),lab,'binary','center',m0,['upper'],subset='near20')
        if ee==['upper30']:
            for m0 in ['skeleton','full']:analyze(data,lab,'binary','center',m0,['upper30','lower'],subset='both_envs')
# Same rows for ancestry and weighting sensitivities of primary full model.
for lab,ee,q in mainfits:
    mt=set(map(tuple,q[['block','key']].to_numpy()))
    analyze(q,lab,'binary','center','full',ee,subset='matched_full',tree='no_phy',matched_keys=mt)
    q1=prep(q,FULL,'center',pi,ee)
    common=set(map(tuple,q1[['block','key']].to_numpy()))
    analyze(q1,lab,'binary','center','full',ee,subset='matched_mean20',tree='mean20',matched_keys=common)
    analyze(q1,lab,'binary','center','full',ee,subset='matched_mean20',tree='full',matched_keys=common)
    analyze(q,lab,'binary','center','full',ee,subset='row_equal',equal=False)
# Post-fit diagnostics motivated by high VIF and guild-block attenuation.
# These are not additional primary tests. Exact full rows are retained.
MODELS.update({'matched_skeleton':SKE,'matched_acoustic':ACO,'matched_geometry':GEO,
               'one_size_FA':[c for c in FULL if c!='mass'],
               'one_size_mass':[c for c in FULL if c!='fa']})
for lab,ee,q in mainfits:
    for m0 in ['matched_skeleton','matched_acoustic','matched_geometry','one_size_FA','one_size_mass']:
        analyze(q,lab,'binary','center',m0,ee,subset='postfit_same_full_rows')
    if lab=='capture_phyllo' and not ee:
        broad=q.copy();broad['block']=broad.block0+'|'+broad.family
        for m0 in ['full','one_size_FA','one_size_mass']:
            analyze(broad,'capture_phyllo_broad','binary','center',m0,subset='postfit_same_within_guild_rows')
# Test broad cross-guild associations under the direct source and less redundant size controls.
hb=cohort(aa,'capture_phyllo_broad')
for m0 in ['one_size_FA','one_size_mass']:
    analyze(hb,'capture_phyllo_broad','binary','center',m0,subset='postfit_broad_available')
for src0 in ['castillo','castillo_n3']:
    hb0=cohort(attach(a,src0),'capture_phyllo_broad')
    analyze(hb0,'capture_phyllo_broad','binary','center','full',subset='postfit_'+src0)
for lab0,hh in [('postfit_n20',hb[hb.n.ge(20)]),('postfit_no_BDFFP',hb[hb.forest.ne('BDFFP')])]:
    analyze(hh,'capture_phyllo_broad','binary','center','full',subset=lab0)
hn=cohort(aa,'capture_nonfruit').copy();hn['block']=hn.block0+'|'+hn.family
for m0 in ['skeleton','acoustic','geometry','full']:
    analyze(hn,'capture_nonfruit_broad','binary','center',m0,subset='postfit_guilds_pooled')
# Native effort-only: audit all intended combinations, keep distinct ordinal endpoints.
for lab in PRIMARY+['capture_fruit','capture_nonfruit']:
    h=cohort(dd,lab)
    for y in ['center','width','spread']:
        for ee in [[],['upper30'],['lower']]:
            data=get_env(h) if ee else h
            for m0 in MODELS:analyze(data,lab,'native_effort',y,m0,ee)
print('native complete',flush=True)
# Common full-cohort held forest, then held forest+genus, static only.
for lab,ee,q in mainfits:
    if ee:continue
    for f in sorted(q.forest.unique()):
        test=q[q.forest.eq(f)].reset_index(drop=True)
        for fold in ['forest','forest_genus']:
            tr=q[q.forest.ne(f)]
            if fold=='forest_genus':tr=tr[~tr.genus.isin(test.genus)]
            tr=prep(tr,FULL,'center',ix,[])
            ds=design(tr,FULL,'center',ix,K,[],min_df=4)
            so=gls(ds) if ds is not None and tr.forest.nunique()>=3 else None
            if so is None or not so[3]:
                hold.append(dict(cohort=lab,forest=f,fold=fold,model='not_estimable',train_rows=len(tr),test_rows=len(test),mse=np.nan));continue
            X,Y,H=ds;C=so[-1]
            xx=test[FULL]-test.groupby('block')[FULL].transform('mean')
            yy=test.center-test.groupby('block').center.transform('mean')
            for label,jj in [('full',list(range(8))),('size',[2,3]),('skeleton',[0,1,2,3]),('no_d3',[1,2,3,4,5,6,7]),('no_d5',[0,2,3,4,5,6,7]),('no_audio',[0,1,2,3,6,7]),('no_geometry',[0,1,2,3,4,5]),('no_digits',[2,3,4,5,6,7])]:
                X0=X[:,jj];W=cho_solve(C,X0)
                b=np.linalg.solve(X0.T@W,W.T@Y)
                pred=xx.iloc[:,jj].values@b
                hold.append(dict(cohort=lab,forest=f,fold=fold,model=label,train_rows=len(tr),test_rows=len(test),mse=np.mean((yy-pred)**2)))
            xr=transformed(ds,FULL,[]);xv=xx.values.copy();D=xv[:,0]*sdmap['d3'];V0=xv[:,1]*sdmap['d5'];xv[:,0]=D-V0
            jj=[0,2,3,4,5,6,7];X0=xr[:,jj];W=cho_solve(C,X0);b=np.linalg.solve(X0.T@W,W.T@Y)
            hold.append(dict(cohort=lab,forest=f,fold=fold,model='ratio_full_controls',train_rows=len(tr),test_rows=len(test),mse=np.mean((yy-xv[:,jj]@b)**2)))
C=pd.DataFrame(coverage);E=pd.DataFrame(effects);E['p_holm']=np.nan
sel=E.primary&E.term.str.split('@').str[0].isin(['d3','d5','peak','band'])&E.p.notna()
p=E.loc[sel,'p'].sort_values()
assert len(p)<=24
if len(p):E.loc[p.index,'p_holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(24,24-len(p),-1)))
C.to_csv(O/'coverage.csv',index=False);E.drop(columns=['forest_names']).to_csv(O/'effects.csv',index=False)
pd.DataFrame(nested).drop(columns=['forest_names']).to_csv(O/'nested.csv',index=False);pd.DataFrame(diagnostics).drop(columns=['forest_names']).to_csv(O/'diagnostics.csv',index=False)
pd.DataFrame(deletions).to_csv(O/'primary_deletions.csv',index=False)
H=pd.DataFrame(hold);H.to_csv(O/'holdout.csv',index=False)
if len(H):H.groupby(['cohort','fold','model']).agg(folds=('mse','count'),mean_mse=('mse','mean')).reset_index().to_csv(O/'holdout_summary.csv',index=False)
else:pd.DataFrame(columns=['cohort','fold','model','folds','mean_mse']).to_csv(O/'holdout_summary.csv',index=False)
pd.DataFrame([dict(path=str(f.relative_to(R)),sha256=hashlib.sha256(f.read_bytes()).hexdigest(),bytes=f.stat().st_size) for f in sorted(set(inputs))]).to_csv(O/'input_receipts.csv',index=False)
print('Primary coverage:');print(C[C.primary][['cohort','environment','rows','forests','species','dims','fit','complete_deletions']].to_string(index=False))
print('Primary coefficients:');print(E[E.primary][['cohort','environment','term','beta','lo','hi','p','p_holm']].to_string(index=False))
print('PASS: 208 direct groups / 133 species; native effort replay, synthetic FE, signed rotation and exact key gates')
