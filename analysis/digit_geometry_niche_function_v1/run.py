"""Joint source-matched digit lengths, overall wing geometry and calls across three outcomes."""
from pathlib import Path
src=Path(__file__).resolve().parent.parent/'wing_geometry_niche_center_plasticity_v1/run.py'
exec(compile(src.read_text().split("F=['finger','ar','wl','mass','peak','band']; focal")[0],str(src),'exec'))
F=['d3rel','d5rel','fa_direct','mass','ar','wl','peak','band']
C=[c+'_abs' for c in F];A=C+['ar_crane_abs','wl_crane_abs'];E=env
rank_src=R/'analysis/wing_traits_rank_retention_plasticity_v1/run.py';rs=rank_src.read_text()
exec(compile(rs[rs.index('def transitions('):rs.index('def prep(')],str(rank_src),'exec'))
# source-specific measured triplets from PR140
B={k:pd.read_csv(R/'analysis/digit_specific_gedi_spacing_v1'/('traits_'+k+'.csv'),index_col='accepted_key') for k in ['direct','castillo','castillo_n3']}
def attach(h,k):
    b=B[k][['d3_rel','d5_rel','fa']].rename(columns={'d3_rel':'d3rel','d5_rel':'d5rel','fa':'fa_direct'})/np.log(1.1)
    return h.drop(columns=['d3rel','d5rel','fa_direct'],errors='ignore').join(b,on='key')
def pairify(h):
    rows=[]
    for block,g in h.dropna(subset=F).groupby('block'):
        assert not g.key.duplicated().any()
        for x,y in itertools.combinations(g.sort_values('key').itertuples(),2):
            p=x.key+'|'+y.key
            rows.append(dict(method=x.method,forest=x.forest,block=block,guild=x.guild,family=x.family,pair=p,a=x.key,b=y.key,n=min(x.n,y.n),signed_gap=x.center-y.center,shared_food=p in food_pairs,congeneric=x.genus==y.genus,**{c+'_abs':abs(getattr(x,c)-getattr(y,c)) for c in F+['ar_crane','wl_crane']}))
    return pd.DataFrame(rows)
def prep(h,terms,mode):
    y='rank' if mode=='rank' else 'center';q=h.dropna(subset=terms+[y]).copy()
    if mode=='rank':return q[q.groupby('block').pair.transform('nunique')>=2].reset_index(drop=True)
    while True:
        n=len(q);q=q[q.groupby('block').key.transform('nunique')>=2]
        if mode=='plasticity':q=q[q.groupby('key').forest.transform('nunique')>=2]
        if len(q)==n:return q.reset_index(drop=True)
def design0(q,terms,mode,phy,envs):
    if not len(q):return None
    if phy and mode=='center':return phy_design(q,terms,'center',ix,K)
    w=1/np.sqrt(q.groupby('pair' if mode=='rank' else 'forest').block.transform('size').to_numpy(float))
    y='rank' if mode=='rank' else 'center'
    if mode=='rank':
        z=q[terms+[y]];w2=pd.Series(w**2,index=q.index);r=z-z.mul(w2,axis=0).groupby(q.block).transform('sum').div(w2.groupby(q.block).transform('sum'),axis=0)
        X=r[terms].to_numpy()*w[:,None];Y=r[y].to_numpy()*w;rank=q.block.nunique()
        if len(q)-rank-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
        return X,Y
    D=pd.get_dummies(q.block,dtype=float).to_numpy()
    if mode=='plasticity':D=np.c_[D,pd.get_dummies(q.key,dtype=float)]
    D*=w[:,None];N=np.c_[q[terms].to_numpy(),q[y].to_numpy()]*w[:,None]
    if phy:
        if not q.key.isin(ix).all():return None
        Q=null_space(D.T);r=Q.T@N;X,Y=r[:,:-1],r[:,-1];keys=sorted(q.key.unique());idx=[ix[k] for k in keys]
        if len(set(idx))!=len(idx):return None
        Z=pd.get_dummies(q.key,dtype=float).reindex(columns=keys).to_numpy()*q[envs[0]].to_numpy()[:,None]
        Z=Q.T@(Z*w[:,None]);H=np.array([Z@Z.T,Z@K[np.ix_(idx,idx)]@Z.T])
        if len(Y)-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
        return X,Y,H
    b,_,rank,_=np.linalg.lstsq(D,N,rcond=1e-10);r=N-D@b;X,Y=r[:,:-1],r[:,-1]
    if len(q)-rank-len(terms)<4 or np.linalg.matrix_rank(X,tol=1e-9)<len(terms):return None
    return X,Y
coverage=[];effects=[];nested=[];cohorts=[]
def analyze(h,m,g,mode,sample,envs=(),cols=F,primary=False,phy=False,detail=False):
    h=h.copy();terms=cols.copy() if mode=='center' else [c+'_abs' for c in cols] if mode=='rank' else []
    for e in envs:
        for c in cols:
            k=c+'@'+e;h[k]=h[c]*h[e];terms.append(k)
    if phy:h=h[h.key.isin(ix)]
    q=prep(h,terms,mode)
    if mode=='rank':fs=sorted(set(q.f1)|set(q.f2));sp=sorted(set(q.a)|set(q.b));ps=sorted(q.pair.unique())
    else:fs=sorted(q.forest.unique());sp=sorted(q.key.unique());ps=[]
    nf,ns,npair=map(len,(fs,sp,ps))
    row=dict(method=m,guild=g,mode=mode,sample=sample,env='+'.join(envs) or 'none',model='+'.join(cols),phy=phy,primary=primary,raw_rows=len(h),rows=len(q),forests=nf,species=ns,pairs=npair,blocks=q.block.nunique(),fit=False,complete_deletions=False);coverage.append(row)
    if nf<3 or ns<10 or (mode=='rank' and npair<10):return q
    des=design0(q,terms,mode,phy,envs)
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
    # First two terms always III and V; exact linear rotation only on signed lengths.
    M=np.eye(len(terms));contrast=np.zeros(len(terms));contrast[0]=1;contrast[1]=-1
    M=np.vstack([M,contrast]);names=terms+['D3_minus_D5']
    if mode!='rank':
        ext=np.zeros(len(terms));ext[:2]=1
        M=np.vstack([M,contrast/2,ext]);names+=['ratio_rotation','extent_rotation']
    b=M@b
    if phy:
        # Only coefficient SEs from prior solver; contrast uncertainty uses deletion SE and conservative sum of marginal SEs.
        se_model=np.abs(M)@se_model
    ses=[];ranges=[]
    for axis,keys in [('forest',fs),('species',sp)]+([('pair',ps)] if mode=='rank' else []):
        vs=[]
        for k in keys:
            mask=((q.f1!=k)&(q.f2!=k) if axis=='forest' else (q.a!=k)&(q.b!=k) if axis=='species' else q.pair!=k) if mode=='rank' else (q.forest!=k if axis=='forest' else q.key!=k)
            zz=prep(q[mask],terms,mode);dd=design0(zz,terms,mode,phy,envs)
            if dd is None:continue
            if phy:
                v=phy_solve(dd,rr)
                if v is not None:vs.append(M@v[0])
            else:vs.append(M@np.linalg.lstsq(dd[0],dd[1],rcond=None)[0])
        if len(vs)==len(keys) and len(vs)>=3:
            v=np.array(vs);ses.append(np.sqrt((len(v)-1)/len(v)*((v-v.mean(0))**2).sum(0)));ranges.append((v.min(0),v.max(0)))
        else:ses.append(np.full(len(b),np.nan));ranges.append((np.full(len(b),np.nan),np.full(len(b),np.nan)))
    row['complete_deletions']=bool(np.isfinite(ses).all());se=np.maximum.reduce(ses+([se_model] if phy else []));df=min([nf,ns]+([npair] if mode=='rank' else []))-1
    for i,c in enumerate(names):
        ci=t.ppf(.975,df)*se[i];pv=2*t.sf(abs(b[i]/se[i]),df) if np.isfinite(se[i]) and se[i]>0 else np.nan
        effects.append(dict(**row,term=c,beta=b[i],lo=b[i]-ci,hi=b[i]+ci,p=pv,forest_delete_min=ranges[0][0][i],forest_delete_max=ranges[0][1][i],species_delete_min=ranges[1][0][i],species_delete_max=ranges[1][1][i],pair_delete_min=ranges[2][0][i] if mode=='rank' else np.nan,pair_delete_max=ranges[2][1][i] if mode=='rank' else np.nan,phylo_ratio=rr[1] if phy else np.nan))
    if detail and not phy:
        loss=((Y-X@np.linalg.lstsq(X,Y,rcond=None)[0])**2).sum();ss=Y@Y;vif=np.diag(np.linalg.inv((X/np.linalg.norm(X,axis=0)).T@(X/np.linalg.norm(X,axis=0))))
        v={}
        for nm,jj in [('digits',[0,1]),('d3',[0]),('d5',[1]),('wing',[4,5]),('acoustic',[6,7])]:
            W=X[:,[j for j in range(len(terms)) if j not in jj]];l=((Y-W@np.linalg.lstsq(W,Y,rcond=None)[0])**2).sum();v['partial_'+nm]=1-loss/l
        nested.append(dict(**row,R2=1-loss/ss,condition=np.linalg.cond(X/np.linalg.norm(X,axis=0)),**v,**{'VIF_'+c:v for c,v in zip(cols,vif)}))
        for v in q.itertuples():
            cohorts.append(dict(method=m,guild=g,mode=mode,sample=sample,block=v.block,id=v.pair if mode=='rank' else v.key,y=v.rank if mode=='rank' else v.center,forest=v.f1+'|'+v.f2 if mode=='rank' else v.forest))
    return q
allh=attach(a,'direct');native=attach(d,'direct');P=pairify(allh);P.to_csv(O/'pairs.csv',index=False)
base=transitions(P);gedi=transitions(P,'primary')
for m in ['capture','acoustic']:
    fg='fruit' if m=='capture' else 'aerial'
    for g in ['pooled']+G:
        def sub(h):return h[h.method.eq(m)&(True if g=='pooled' else h.guild.eq(g))]
        h=sub(allh);z=merge_env(h);b=sub(base);j=sub(gedi)
        q=analyze(h,m,g,'center','all',primary=g==fg,detail=g in [fg,'pooled'])
        r=analyze(z,m,g,'plasticity','primary',['upper30'],primary=g==fg,detail=g in [fg,'pooled'])
        rk=analyze(b,m,g,'rank','all',primary=g==fg,detail=g in [fg,'pooled'])
        if g not in [fg,'pooled']:continue
        print(m,g,'coverage',len(q),q.key.nunique(),len(r),r.key.nunique(),len(rk),rk.pair.nunique(),flush=True)
        analyze(z,m,g,'center','GEDI_matched',detail=True)
        analyze(r,m,g,'center','recurrent_matched',detail=True)
        analyze(j,m,g,'rank','GEDI_matched',detail=True)
        if g==fg:
            analyze(h,m,g,'center','all_phylo',phy=True)
            analyze(r,m,g,'center','recurrent_phylo',phy=True)
            analyze(r,m,g,'plasticity','primary_phylo',['upper30'],phy=True)
        for mode,hh,ee in [('center',q,()),('plasticity',r,['upper30']),('rank',rk,())]:
            for lab,cs in [('no_wing',[c for c in F if c not in ['ar','wl']]),('mass_only',[c for c in F if c!='fa_direct']),('FA_only',[c for c in F if c!='mass'])]:
                analyze(hh,m,g,mode,lab,ee,cs)
            w=hh[(hh.f1!='BDFFP')&(hh.f2!='BDFFP')] if mode=='rank' else hh[hh.forest!='BDFFP']
            analyze(w,m,g,mode,'no_BDFFP',ee)
            w=hh.dropna(subset=['ar_crane_abs','wl_crane_abs'] if mode=='rank' else ['ar_crane','wl_crane'])
            analyze(w,m,g,mode,'crane_canonical',ee)
            analyze(w,m,g,mode,'crane_paired',ee,['d3rel','d5rel','fa_direct','mass','ar_crane','wl_crane','peak','band'])
        for mode,hh,ee in [('center',q,()),('plasticity',r,['upper30'])]:
            analyze(hh[hh.n>=20],m,g,mode,'n20',ee)
        analyze(sub(transitions(P,n=20)),m,g,'rank','n20')
        analyze(sub(transitions(P,near=.05)),m,g,'rank','near_tie')
        for k in ['castillo','castillo_n3']:
            hh=attach(h[h.key.isin(B[k].index)],k);dd=h[h.key.isin(B[k].index)]
            for lab,ww in [(k+'_matched_direct',dd),(k,hh)]:
                analyze(ww,m,g,'center',lab)
                analyze(merge_env(ww),m,g,'plasticity',lab,['upper30'])
                pp=pairify(ww)
                if len(pp):analyze(transitions(pp),m,g,'rank',lab)
        for lab,zz,ee in [('upper20',z,['upper']),('lower',z,['lower']),('pgap',z,['pgap']),('lower_adjusted',z,['upper30','lower']),('near20',merge_env(h,'near'),['upper'])]:
            analyze(zz,m,g,'plasticity',lab,ee)
        for lab,w in [('native_effort',native[native.basis.isin(known)]),('native_all',native)]:
            w=sub(w);analyze(w,m,g,'center',lab);analyze(merge_env(w),m,g,'plasticity',lab,['upper30'])
        print(m,g,'done',flush=True)
V=pd.DataFrame(effects);V['p_holm']=np.nan
ii=V.index[V.primary&V.term.isin(['d3rel','d5rel','d3rel_abs','d5rel_abs','d3rel@upper30','d5rel@upper30'])&V.p.notna()];ii=V.loc[ii].sort_values('p').index
V.loc[ii,'p_holm']=np.minimum(1,np.maximum.accumulate(V.loc[ii,'p'].to_numpy()*np.arange(12,12-len(ii),-1)))
pd.DataFrame(coverage).to_csv(O/'coverage.csv',index=False);V.to_csv(O/'effects.csv',index=False);pd.DataFrame(nested).to_csv(O/'nested.csv',index=False);pd.DataFrame(cohorts).to_csv(O/'cohorts.csv',index=False)
print(pd.DataFrame(coverage).query('primary').to_string(index=False));print(V[V.primary&V.term.str.startswith(('d3','d5','D3','ratio','extent'))][['method','guild','mode','term','beta','lo','hi','p','p_holm']].to_string(index=False))
