"""python3 run.py : see PLAN.md"""
import os,sys,importlib.util as U; HERE=os.path.dirname(os.path.abspath(__file__)); sp=U.spec_from_file_location('share',os.path.join(HERE,'../species_share_v1/run.py')); M=U.module_from_spec(sp); sp.loader.exec_module(M); S0=M.S.copy(); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1')); from lib import *; os.chdir(HERE)
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA; from sklearn.metrics import balanced_accuracy_score as BA
t=pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key'); f=pd.read_csv('../../database/tables/species.csv.gz').set_index('accepted_key').family; D=pd.read_csv('../digit_decomposition_v1/traits_direct.csv').set_index('accepted_key'); DIET=['diet_fruit_pct','diet_invertebrate_pct','diet_nectar_pct','diet_vertebrate_pct']
T=pd.DataFrame(dict(bone=D.ratio,d3=D.d3_rel,d5=D.d5_rel,fa=D.log_forearm_mm)); T['mass']=np.log(t.mass_g.reindex(T.index)); T['low']=-np.log(t.peak_frequency_khz.reindex(T.index)); T['guild']=t.foraging_group.reindex(T.index); T[DIET]=t[DIET].reindex(T.index)/100; T['fam']=f.reindex(T.index); T=T[T.fam!='Pteropodidae']; z=lambda s:(s-s.mean())/s.std()
full=T.dropna(subset=['bone','mass','guild']+DIET); d=S0[(S0.method=='capture')&(S0.n>=5)&S0.key.isin(full.index)].drop(columns=['bone','mass','family'],errors='ignore').reset_index(drop=True); d=d[d.groupby('landscape_id').key.transform('size')>=2].reset_index(drop=True); sp_=np.array(sorted(d.key.unique())); X=full.loc[sp_]; ix=pd.Index(sp_).get_indexer(d.key); print('forests',d.landscape_id.nunique(),'species',len(sp_),'rows',len(d),'guild',X.guild.value_counts().to_dict())
G=pd.get_dummies(X.guild).drop(columns='fruit').values.astype(float); F=X[DIET].values; F=F[:,F.std(0)>0]; B=z(X.bone).values[:,None]; Ma=z(X.mass).values[:,None]; g=np.random.default_rng(1)
def V(E): return M.comp(d,np.column_stack([np.ones(len(d))]+([E[ix]] if E is not None else [])))[0]
b0=V(None); print('species variance',round(b0[1],2),'species x forest',round(b0[2],2)); R=[]
for nm,E in(('diet (4 percentages)',F),('foraging mode',G),('bone',B),('mass',Ma),('bone + mass',np.hstack([B,Ma])),('diet + bone',np.hstack([F,B])),('foraging mode + bone',np.hstack([G,B])),('family',pd.get_dummies(X.fam,drop_first=True).values.astype(float))):
    r=1-V(E)[1]/b0[1]; n=[1-V(E[g.permutation(len(E))])[1]/b0[1] for _ in range(199)]; R.append(dict(model=nm,terms=E.shape[1],removed=r,by_chance=np.mean(n),beyond_chance=(r-np.mean(n))/(1-np.mean(n)),p_shuffle=(1+np.sum(np.array(n)>=r))/200)); print({k:(round(float(v),3) if isinstance(v,float) else v) for k,v in R[-1].items()},flush=True)
pd.DataFrame(R).to_csv('results/variance.csv',index=False)
L=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in sp_]))+1e-6*np.eye(len(sp_)))
def tval(E,x,c=None):
    a,b,cc=c if c is not None else V(np.hstack([E,x[:,None]]))[:3]; q=np.column_stack([np.ones(len(d)),E[ix],x[ix]]); fi=pd.factorize(d.landscape_id)[0]; W=a*(fi[:,None]==fi)+b*(ix[:,None]==ix)+np.diag(cc+d.v.values); Wi=np.linalg.inv(W); C=np.linalg.pinv(q.T@Wi@q); be=C@(q.T@Wi@d.y.values); return be[-1]/np.sqrt(C[-1,-1]),be[-1]
print('\nbone after food'); one=np.zeros((len(sp_),0))
for nm,E in(('alone',one),('mass held',Ma),('diet held',F),('foraging mode held',G),('diet + mass held',np.hstack([F,Ma]))):
    x=B[:,0]; c=V(np.hstack([E,B]))[:3]; o,be=tval(E,x,c); Zc=np.column_stack([np.ones(len(x)),E]); H=Zc@np.linalg.pinv(Zc); u=(L@g.standard_normal((len(x),999))).T; u=u-u@H; r=x-H@x; n=[tval(E,(H@x)+v/v.std()*r.std(),c)[0] for v in u]; print(f'  bone, {nm:20s} beta {be:+.2f} t {o:+.2f} P tree {(1+np.sum(np.abs(n)>=abs(o)))/1000:.3f}   bone variance left {1-np.var(H@x)/np.var(x):.2f}')
print('\ntraits to foraging mode, whole genus left out')
def cls(A,cols,perm=99):
    A=A.dropna(subset=cols+['guild']); A=A[A.groupby('guild').guild.transform('size')>=3]; ge=A.index.str.split('_').str[0]; Y=A.guild.values
    def go(Q): 
        p=np.empty(len(Y),object)
        for u in set(ge): te=ge==u; m,s=Q[~te].mean(0),Q[~te].std(0); c=LDA(solver='lsqr',shrinkage='auto').fit((Q[~te]-m)/s,Y[~te]); p[te]=c.predict((Q[te]-m)/s)
        return p
    p=go(A[cols].values); n=[BA(Y,go(A[cols].values[g.permutation(len(A))])) for _ in range(perm)]; print(f"  {'+'.join(cols):28s} species {len(A)} modes {len(set(Y))} accuracy {np.mean(p==Y):.2f} (majority {pd.Series(Y).value_counts(normalize=True).iloc[0]:.2f}) balanced {BA(Y,p):.2f} chance {np.mean(n):.2f} P {(1+np.sum(np.array(n)>=BA(Y,p)))/(perm+1):.2f} | per mode",{k:f'{np.mean(p[Y==k]==k):.2f} of {np.sum(Y==k)}' for k in sorted(set(Y))})
cls(T,['d3','d5','fa','mass']); cls(T,['mass']); vo=T.dropna(subset=['low']); cls(vo,['d3','d5','fa','mass']); cls(vo,['low']); cls(vo,['d3','d5','fa','mass','low'])
print('\nchain, forest and all its genera left out'); d['r']=d.k/d.n; A_=T.dropna(subset=['d3','d5','fa','mass','guild']); A_=A_[A_.groupby('guild').guild.transform('size')>=3]; ga=A_.index.str.split('_').str[0]; gen=d.key.str.split('_').str[0]; modes=sorted(A_.guild.unique()); TR=['d3','d5','fa','mass']; err={}; sc={}
def reg(Etr,ytr,wtr,Ete,ftr,lam=1.):
    q=pd.DataFrame(Etr); m=q.groupby(ftr).transform('mean').values; yy=ytr-pd.Series(ytr).groupby(ftr).transform('mean').values; Q=Etr-m; s=np.sqrt((Etr**2).mean(0)-Etr.mean(0)**2)+1e-9; Q=Q/s; be=np.linalg.solve((Q*wtr[:,None]).T@Q+lam*np.eye(Q.shape[1]),(Q*wtr[:,None]).T@yy); return (Ete/s)@be
for fo in sorted(d.landscape_id.unique()):
    te=d.landscape_id==fo; tr=~te&~gen.isin(set(gen[te])); tr=tr&(d[tr].groupby('landscape_id').key.transform('size').reindex(d.index).fillna(0)>=2)
    if te.sum()<3 or d[tr].landscape_id.nunique()<4: continue
    ft=pd.factorize(d.landscape_id[tr])[0]; w=(1/np.bincount(ft))[ft]; yt=d.r[tr].values; k=~ga.isin(set(gen[te])); q=A_[k]; q=q[q.groupby('guild').guild.transform('size')>=2]; mu,sd=q[TR].mean(),q[TR].std(); c=LDA(solver='lsqr',shrinkage='auto').fit(((q[TR]-mu)/sd).values,q.guild.values); pr=lambda ks:pd.DataFrame(c.predict_proba(((full.loc[ks,TR]-mu)/sd).values),columns=c.classes_).reindex(columns=modes,fill_value=0).values; gd=lambda ks:pd.get_dummies(pd.Categorical(full.loc[ks,'guild'],modes)).values.astype(float); a,b=d.key[tr].values,d.key[te].values; y=d.r[te].values-d.r[te].mean()
    P=dict(null=np.zeros(len(b)),mass=reg(full.loc[a,['mass']].values,yt,w,full.loc[b,['mass']].values,ft),traits=reg(full.loc[a,TR].values,yt,w,full.loc[b,TR].values,ft),ratio=reg(full.loc[a,['bone']].values,yt,w,full.loc[b,['bone']].values,ft),chain=reg(gd(a),yt,w,pr(b),ft),mode=reg(gd(a),yt,w,gd(b),ft),diet=reg(full.loc[a,DIET].values,yt,w,full.loc[b,DIET].values,ft),mode_ratio=reg(np.hstack([gd(a),full.loc[a,['bone']].values]),yt,w,np.hstack([gd(b),full.loc[b,['bone']].values]),ft))
    for n_,p in P.items(): p=p-p.mean(); err.setdefault(n_,[]).append(np.mean((y-p)**2)); sc.setdefault(n_,[]).append(pd.Series(p).corr(pd.Series(y),method='spearman') if p.std()>0 else np.nan)
E=pd.DataFrame(err); E.to_csv('results/chain.csv',index=False); print('forests scored',len(E))
for n_ in E: print(f"  {n_:11s} error {E[n_].mean():.4f} against null {1-E[n_].mean()/E.null.mean():+.0%} | better than mass in {(E[n_]<E.mass).sum()} forests | mean rank correlation {np.nanmean(sc[n_]):+.2f}")
