"""python3 fd.py : functional diversity of the upper and lower layer. A) counts in Neotropical forests, with two nulls. B) the same measure on archived species lists of 619 cells, using measured mean positions. Exploratory; rules fixed before the first run."""
import os; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H+'/../meta_v1')
exec(open('analyse.py').read().split("B=synth(PH,'bone')")[0]); os.chdir(H); os.makedirs('results',exist_ok=True); rng=np.random.default_rng(1225)
NEO='Amana BCI BDFFP Belem Caparu Carlos_Botelho Catuaba Dzibilchaltun Guacharacal Guaribas_SEMA3 Iwokrama Madre_Selva Mocoa MorroSaoPedro Pakitza Paracou Paranapiacaba PedrasGrandes Pinkaiti RioDoce Rio_Itaya SaltoMorato San_Rafael Tolima Yurubi'.split()
N0=CAP[CAP.landscape_id.isin(NEO)]; P0=N0[N0.family=='Phyllostomidae'].groupby(['landscape_id','taxon_key']).agg(q=('q','mean'),n=('n','sum')).reset_index()
A=N0.drop_duplicates('taxon_key').set_index('taxon_key')[['mass','ar','wl','guild','family']].copy(); A.loc[['dermanura_anderseni','vampyriscus_brocki'],'mass']=np.nan; A.loc[A.guild.isin(['unknown']),'guild']=np.nan
def dist(sp,dims=('size','wing','food')):
    a=A.loc[sp]; out=[]
    def ab(c): v=a[c].values.astype(float); return np.abs(v[:,None]-v[None])/np.ptp(A.loc[A.family=='Phyllostomidae',c].dropna())
    if 'size' in dims: out.append(ab('mass'))
    if 'wing' in dims:
        with np.errstate(all='ignore'): import warnings; warnings.simplefilter('ignore'); out.append(np.nanmean([ab('ar'),ab('wl')],0))
    if 'food' in dims: g=a.guild.values.astype(object); ok=~pd.isna(g); f=(g[:,None]!=g[None]).astype(float); f[~(ok[:,None]&ok[None])]=np.nan; out.append(f)
    d=np.nanmean(out,0); np.fill_diagonal(d,0); return d
rao=lambda p,d:np.einsum('...i,...j,ij->...',p,p,d) if d.ndim==2 else np.einsum('...i,...j,...ij->...',p,p,d)
def forests(dims,mode,nul=1999):
    S=np.array(sorted(P0.taxon_key.unique())); S=S[[pd.notna(A.guild[s]) for s in S]] if 'food' in dims else S; d=dist(S,dims); keep=np.isfinite(d).sum(0)>.5*len(S); S=S[keep]; d=np.where(np.isfinite(d),d,np.nanmean(d))[np.ix_(keep,keep)]; ix=pd.Index(S); K=cm.cov_of(S); BM=rng.standard_normal((nul,len(S)))@np.linalg.cholesky(K+1e-8*np.eye(len(S))).T; SH=np.array([rng.permutation(len(S)) for _ in range(nul)]); R=[];ns=0;nt=0;W=0
    for f,h in P0[P0.taxon_key.isin(S)].groupby('landscape_id'):
        if len(h)<5 or np.ptp(h.q)==0: continue
        i=ix.get_indexer(h.taxon_key); q=h.q.values; n=h.n.values if mode=='abundance' else np.ones(len(h)); nz=lambda p:p/np.maximum(p.sum(-1,keepdims=True),1e-12); u,l=nz(n*q),nz(n*(1-q)); D0=d[np.ix_(i,i)]; w=len(h)-3
        R.append(dict(forest=f,species=len(h),w=w,upper=rao(u,D0),lower=rao(l,D0),total=rao(nz(n*1.),D0)))
        j=SH[:,i]; Ds=d[j[:,:,None],j[:,None,:]]; ns=ns+w*(rao(np.broadcast_to(l,(nul,len(l))),Ds)-rao(np.broadcast_to(u,(nul,len(u))),Ds))
        qs=np.sort(q)[np.argsort(np.argsort(BM[:,i],1),1)]; nt=nt+w*(rao(nz(n*(1-qs)),D0)-rao(nz(n*qs),D0)); W+=w
    R=pd.DataFrame(R); R['diff']=R.lower-R.upper; ob=(R.w*R['diff']).sum()/W; p=lambda z:(1+(np.abs(z/W-(z/W).mean())>=abs(ob-(z/W).mean())).sum())/(nul+1); m=lambda c:(R.w*R[c]).sum()/W
    return R,dict(traits='+'.join(dims),weights=mode,forests=len(R),species=len(S),upper=m('upper'),lower=m('lower'),diff=ob,lower_higher=int((R['diff']>0).sum()),p_shuffle=p(ns),p_tree=p(nt))
O=[];keepR=None
for mode in('species','abundance'):
    for dims in(('size','wing','food'),('size',),('wing',),('food',)):
        r,o=forests(dims,mode); O.append(o)
        if mode=='species' and len(dims)==3: r.to_csv('results/forests.csv',index=False); keepR=r
O=pd.DataFrame(O); O.to_csv('results/tests.csv',index=False); print(O.round(3).to_string()); print(keepR.round(3).to_string())
# B map
C=pd.read_csv('../community_map_pilot/neotropical_cells.csv.gz',usecols=['cell','lat','lon','canopy','roster']); ph=sorted({s for r in C.roster for s in r.split(';') if A.family.get(s)=='Phyllostomidae'}); d=dist(ph); d=np.where(np.isfinite(d),d,np.nanmean(d)); U=P0.groupby('taxon_key').q.mean().reindex(ph).values; M=np.array([[s in set(r.split(';')) for s in ph] for r in C.roster]).astype(float)
def layers(M,U,d): nz=lambda p:p/p.sum(1,keepdims=True); a,b,t=nz(M*U),nz(M*(1-U)),nz(M); return np.einsum('ci,cj,ij->c',a,a,d),np.einsum('ci,cj,ij->c',b,b,d),np.einsum('ci,cj,ij->c',t,t,d)
C['richness']=M.sum(1); C['fd_upper'],C['fd_lower'],C['fd_total']=layers(M,U,d); C['fd_diff']=C.fd_lower-C.fd_upper; C['upper_species']=(M*U).sum(1); C['lower_species']=(M*(1-U)).sum(1); C.drop(columns='roster').to_csv('results/map_619_first_version.csv',index=False); print(len(ph),'species on map'); print(C[['richness','upper_species','lower_species','fd_upper','fd_lower','fd_total','fd_diff']].describe().round(3).to_string()); print(C[['richness','fd_upper','fd_lower','fd_total','fd_diff','lat','canopy']].corr('spearman').round(2).to_string())
nu=[]; 
for _ in range(999): p=rng.permutation(len(ph)); a,b,t=layers(M,U,d[np.ix_(p,p)]); nu.append(((b-a).mean(),(b-a>0).mean()))
nu=np.array(nu); print('map mean diff',C.fd_diff.mean(),'cells lower>upper',(C.fd_diff>0).mean(),'shuffle P',(1+(abs(nu[:,0])>=abs(C.fd_diff.mean())).sum())/1000)
# C map rule against counts: positions of a forest predicted from other forests only
V=[]
for f,h in P0.groupby('landscape_id'):
    o=P0[P0.landscape_id!=f].groupby('taxon_key').q.mean(); h=h[h.taxon_key.isin(o.index)&h.taxon_key.map(lambda s:pd.notna(A.guild.get(s)))]
    if len(h)<5 or np.ptp(h.q)==0: continue
    D0=dist(list(h.taxon_key)); D0=np.where(np.isfinite(D0),D0,np.nanmean(D0)); z=[layers(np.ones((1,len(h))),x,D0) for x in(h.q.values,o[h.taxon_key].values)]; V.append((f,len(h),*[(b-a)[0] for a,b,_ in z]))
V=pd.DataFrame(V,columns=['forest','species','observed','from_other_forests']); V.to_csv('results/check_map_rule.csv',index=False); print('forests',len(V),'same sign',(V.observed*V.from_other_forests>0).sum(),'rho',spearmanr(V.observed,V.from_other_forests) if 'spearmanr' in globals() else np.corrcoef(rankdata(V.observed),rankdata(V.from_other_forests))[0,1])
