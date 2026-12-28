"""Joint wing/acoustic effects on static niche position vs within-species plasticity."""
from pathlib import Path
p=Path(__file__).resolve().parent.parent/'wing_geometry_gedi_spacing_v1/run.py'
exec(compile(p.read_text().split('def pairify(')[0],str(p),'exec'))
from scipy.linalg import null_space
phy_design,phy_solve=design,solve
for h in [a,d]:
    for c in Z.columns:h[c]=h.key.map(Z[c])
F=['finger','ar','wl','mass','peak','band']; focal=['finger','ar','wl','peak','band']
effects=[];coverage=[];nested=[];cohorts=[]
def prep(h,terms,mode):
    q=h.dropna(subset=terms+['center']).copy()
    while True:
        n=len(q);q=q[q.groupby('block').key.transform('nunique')>=2]
        if mode=='plasticity':q=q[q.groupby('key').forest.transform('nunique')>=2]
        if len(q)==n:return q.reset_index(drop=True)
def decompose(q,terms,mode,phy=False,envs=()):
    if not len(q):return None
    w=1/np.sqrt(q.groupby('forest').key.transform('size').to_numpy(float))
    D=pd.get_dummies(q.block,dtype=float).to_numpy()
    if mode=='plasticity':D=np.c_[D,pd.get_dummies(q.key,dtype=float)]
    D*=w[:,None];N=np.c_[q[terms].to_numpy(),q.center.to_numpy()]*w[:,None]
    if phy:
        if not q.key.isin(ix).all():return None
        Q=null_space(D.T);r=Q.T@N;X,Y=r[:,:-1],r[:,-1]
        keys=sorted(q.key.unique());idx=[ix[k] for k in keys]
        if len(set(idx))!=len(idx):return None
        A=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).to_numpy()
        if mode=='plasticity':A=A*q[envs[0]].to_numpy()[:,None]
        A=Q.T@(A*w[:,None]);H=np.array([A@A.T,A@K[np.ix_(idx,idx)]@A.T])
        if len(Y)-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
        return X,Y,H
    b,_,rank,_=np.linalg.lstsq(D,N,rcond=1e-10);r=N-D@b;X,Y=r[:,:-1],r[:,-1]
    if len(q)-rank-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
    return X,Y
def part(X,Y):
    denom=Y@Y;loss={}
    for name,cols in [('full',list(range(6))),('controls',[3]),('bones',[0,3]),('wing',[1,2,3]),('acoustic',[3,4,5]),('wing_bones',[0,1,2,3]),('wing_acoustic',[1,2,3,4,5]),('bone_acoustic',[0,3,4,5])]+[('drop_'+c,[i for i in range(6) if i!=j]) for j,c in enumerate(F)]:
        A=X[:,cols];l=Y-A@np.linalg.lstsq(A,Y,rcond=None)[0];loss[name]=l@l
    return dict(**{'R2_'+k:1-v/denom for k,v in loss.items() if not k.startswith('drop_')},partial_bone=1-loss['full']/loss['wing_acoustic'],partial_wing=1-loss['full']/loss['bone_acoustic'],partial_acoustic=1-loss['full']/loss['wing_bones'],**{'partial_'+c:1-loss['full']/loss['drop_'+c] for c in F})
def analyze(h,m,g,mode,sample,envs=(),cols=F,primary=False,phy=False,details=False):
    h=h.copy();terms=cols.copy() if mode=='center' else []
    if mode=='plasticity':
        for e in envs:
            for c in cols:
                k=c+'@'+e;h[k]=h[c]*h[e];terms.append(k)
    if phy:h=h[h.key.isin(ix)]
    q=prep(h,terms,mode);ns=q.key.nunique();nf=q.forest.nunique()
    row=dict(method=m,guild=g,mode=mode,sample=sample,env='+'.join(envs) or 'none',model='+'.join(cols),phy=phy,primary=primary,raw_rows=len(h),rows=len(q),species=ns,forests=nf,blocks=q.block.nunique(),fit=False,complete_deletions=False);coverage.append(row)
    if ns<10 or nf<3:return q
    def design0(z):
        if phy and mode=='center':return phy_design(z,terms,'center',ix,K)
        return decompose(z,terms,mode,phy,envs)
    des=design0(q)
    if des is None:return q
    rr=None;se_model=None
    if phy:
        sol=phy_solve(des)
        if sol is None:return q
        b,se_model,rr,conv=sol
        if not conv:return q
    else:
        X,Y=des;b=np.linalg.lstsq(X,Y,rcond=None)[0]
    row['fit']=True
    se=[];ranges=[]
    for axis in ['forest','key']:
        v=[]
        for k in q[axis].unique():
            z=prep(q[q[axis]!=k],terms,mode);dd=design0(z)
            if dd is None:continue
            if phy:
                sol=phy_solve(dd,rr)
                if sol is not None:v.append(sol[0])
            else:v.append(np.linalg.lstsq(dd[0],dd[1],rcond=None)[0])
        if len(v)==q[axis].nunique() and len(v)>=3:
            v=np.array(v);se.append(np.sqrt((len(v)-1)/len(v)*np.sum((v-v.mean(0))**2,axis=0)));ranges.append((v.min(0),v.max(0)))
        else:se.append(np.full(len(b),np.nan));ranges.append((np.full(len(b),np.nan),np.full(len(b),np.nan)))
    row['complete_deletions']=bool(np.isfinite(se).all());err=np.maximum.reduce(se+([se_model] if phy else []));df=min(nf,ns)-1
    if details and not phy:
        X,Y=des;zz=X/np.linalg.norm(X,axis=0);vif=np.diag(np.linalg.inv(zz.T@zz))
        nested.append(dict(**row,**part(X,Y),condition=np.linalg.cond(zz),**{'VIF_'+c:v for c,v in zip(F,vif)}))
        for o in q.itertuples():cohorts.append(dict(method=m,guild=g,mode=mode,sample=sample,forest=o.forest,block=o.block,key=o.key,center=o.center,**{c:getattr(o,c) for c in F}))
    for j,k in enumerate(terms):
        e=err[j];ci=t.ppf(.975,df)*e;pv=2*t.sf(abs(b[j]/e),df) if e>0 and np.isfinite(e) else np.nan
        effects.append(dict(**row,term=k,beta=b[j],lo=b[j]-ci,hi=b[j]+ci,p=pv,forest_delete_min=ranges[0][0][j],forest_delete_max=ranges[0][1][j],species_delete_min=ranges[1][0][j],species_delete_max=ranges[1][1][j],iid_ratio=rr[0] if phy else np.nan,phylo_ratio=rr[1] if phy else np.nan))
    return q
for m in ['capture','acoustic']:
    fg='fruit' if m=='capture' else 'aerial'
    for g in ['pooled']+G:
        h=a[a.method==m];h=h if g=='pooled' else h[h.guild==g]
        z=merge_env(h)
        q=analyze(h,m,g,'center','all',primary=g==fg,details=g in [fg,'pooled'])
        r=analyze(z,m,g,'plasticity','primary',['upper30'],primary=g==fg,details=g in [fg,'pooled'])
        if g not in [fg,'pooled']:continue
        print(m,g,'coverage',len(q),q.key.nunique(),q.forest.nunique(),len(r),r.key.nunique(),r.forest.nunique(),flush=True)
        analyze(z,m,g,'center','GEDI_matched',details=True)
        analyze(r,m,g,'center','recurrent_matched',details=True)
        if g==fg:
            analyze(h,m,g,'center','all_phylo',phy=True)
            analyze(r,m,g,'center','recurrent_phylo',phy=True)
            analyze(r,m,g,'plasticity','primary_phylo',['upper30'],phy=True)
        for mode,s,envs in [('center',q,()),('plasticity',r,['upper30'])]:
            for lab,w,cs in [('reduced_matched',s,['finger','mass','peak','band']),('forearm_adjusted',s,F+['fa']),('n20',s[s.n>=20],F),('no_BDFFP',s[s.forest!='BDFFP'],F)]:
                analyze(w,m,g,mode,lab,envs,cs)
            zz=s.dropna(subset=['ar_crane','wl_crane'])
            analyze(zz,m,g,mode,'crane_matched_canonical',envs)
            analyze(zz,m,g,mode,'crane_matched_paired',envs,['finger','ar_crane','wl_crane','mass','peak','band'])
        for label,zz,ee in [('reference_only',merge_env(h,exclude=('Nouragues','Redwood_CA')),['upper30']),('upper20',z,['upper']),('near20',merge_env(h,'near'),['upper']),('lower',z,['lower']),('pgap',z,['pgap']),('trough',z,['trough']),('lower_adjusted',z,['upper30','lower'])]:
            analyze(zz,m,g,'plasticity',label,ee)
        for lab,w in [('native_effort',d[d.basis.isin(known)]),('native_all',d)]:
            w=w[w.method==m];w=w if g=='pooled' else w[w.guild==g]
            analyze(w,m,g,'center',lab)
            analyze(merge_env(w),m,g,'plasticity',lab,['upper30'])
        print(m,g,'done',flush=True)
E=pd.DataFrame(effects);C=pd.DataFrame(coverage);E['p_holm']=np.nan
i=E.index[E.primary & E.term.str.split('@').str[0].isin(focal)&E.p.notna()];i=E.loc[i].sort_values('p').index
E.loc[i,'p_holm']=np.minimum(1,np.maximum.accumulate(E.loc[i,'p'].to_numpy()*np.arange(20,20-len(i),-1)))
C.to_csv(O/'coverage.csv',index=False);E.to_csv(O/'effects.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested_models.csv',index=False);pd.DataFrame(cohorts).to_csv(O/'cohorts.csv',index=False)
print(C[C.primary].to_string(index=False));print(E[E.primary][['method','guild','mode','term','beta','lo','hi','p','p_holm']].to_string(index=False))
