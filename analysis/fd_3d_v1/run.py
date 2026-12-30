"""python3 run.py : see PLAN.md"""
import os,io,contextlib; HF=os.path.dirname(os.path.abspath(__file__)); TN=os.path.join(HF,'../trait_niche_map_v1'); src=open(os.path.join(TN,'run.py')).read().split("if __name__=='__main__':")[0].replace('os.path.dirname(os.path.abspath(__file__))','TN',1); os.chdir(TN)
with contextlib.redirect_stdout(io.StringIO()): exec(src)
os.chdir(HF); sv=pd.read_csv('../complete_v1/inputs/surveys.csv'); K_=pd.read_csv('../new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; sv['key']=sv.taxon_key.map(K_).fillna(sv.taxon_key); sv=sv[(sv.method=='capture')&(sv.landscape_id!='Greensboro')&sv.n.notna()&sv.q.notna()]; dup=sv.landscape_id.eq('Madre_Selva')&~sv.panel_id.str.contains('pooled',na=False); KN=sv[~sv.origin.str.contains('effort unknown',case=False,na=False)&~dup]; AL=sv[~dup]
zs=lambda v:(v-np.nanmean(v))/np.nanstd(v); w_all=np.array(sorted(R)); wv=lambda q:lg(q).reindex(w_all).values.astype(float); TV=pd.DataFrame({'v1':zs(-wv('peak_frequency_khz')),'v2':zs(wv('call_duration_ms')),'f':zs(U.finger.reindex(w_all).values.astype(float))},index=w_all); TRT={'voice':['v1','v2'],'finger':['f']}
def table(S,famset): S=S[S.key.map(fam).isin(famset)] if famset else S; h=S.assign(k=S.n*S.q).groupby(['landscape_id','key'])[['k','n']].sum().reset_index(); h['y']=np.log((h.k+.5)/(h.n-h.k+.5)); h['v']=1/(h.k+.5)+1/(h.n-h.k+.5); return h
def position(h,var=None):
    """species part of a mixed model (forest, species, species x forest), shrunk; returned as an upper share at equal effort in an average forest"""
    y,v=h.y.values,h.v.values; fi,fk=pd.factorize(h.landscape_id); si,sk=pd.factorize(h.key); 
    if var is None: var=M.fit(y,v,fi,si)[0]
    Vc=var[0]*(fi[:,None]==fi)+var[1]*(si[:,None]==si)+np.diag(var[2]+v); W=np.linalg.inv(Vc); mu=(W@y).sum()/W.sum(); u=var[1]*((si[:,None]==np.arange(len(sk))).T@W@(y-mu)); return pd.Series(1/(1+np.exp(-(mu+u))),index=np.array(sk,dtype=object)),var
def rao(P,D_): P=P/np.maximum(P.sum(-1,keepdims=True),1e-12); return np.einsum('...i,...i->...',P@D_,P)
def dm(ks,tr): Y=TV.loc[ks,TRT[tr]].values; return np.sqrt(((Y[:,None]-Y[None])**2).sum(-1))
Kc=lambda ks:np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in ks],dtype=object))+1e-6*np.eye(len(ks)))
gc=pd.read_csv('../map3d_check/cells3d.csv.gz').set_index('id'); NEO=c.index[(c.lon<-30)&(c.lat<30)&(gc.forest.reindex(c.index)==1).values] if 'forest' in gc else c.index[(c.lon<-30)&(c.lat<30)]
ALLM={k:set(v) for k,v in R.items()}; NB=1999
def run(nm,S,famset,write=False):
    h=table(S,famset); pos_,var=position(h); print('\n##',nm,'forests',h.landscape_id.nunique(),'species',len(pos_),'variances',np.round(var,2)); out=[]; mp=None
    fk=[k for k in R if (fam.get(k) in famset if famset else True)]; tot=np.zeros(len(NEO)); ci=pd.Series(np.arange(len(NEO)),index=NEO)
    for k in fk: i=ci.reindex(R[k]).dropna().astype(int).values; tot[i]+=1
    for tr in TRT:
        ks=np.array([k for k in pos_.index if k in TV.index and np.isfinite(TV.loc[k,TRT[tr]].values.astype(float)).all()]); X=np.zeros((len(NEO),len(ks)),np.float32)
        for j,k in enumerate(ks): X[ci.reindex(R[k]).dropna().astype(int).values,j]=1
        n=X.sum(1); m=(n>=8)&(n>=.5*tot) if famset else (n>=8); X=X[m]; D_=dm(ks,tr); p=pos_[ks].values; up,lo=rao(X*p,D_),rao(X*(1-p),D_); ob=(lo-up).mean(); g=np.random.default_rng(6); L_=Kc(ks); ns,nt=[],[]
        for _ in range(NB):
            q=g.permutation(p); ns.append((rao(X*(1-q),D_)-rao(X*q,D_)).mean()); q=np.sort(p)[np.argsort(np.argsort(L_@g.standard_normal(len(ks))))]; nt.append((rao(X*(1-q),D_)-rao(X*q,D_)).mean())
        pv=lambda z,o:(1+(np.abs(np.array(z)-np.mean(z))>=abs(o-np.mean(z))-1e-12).sum())/(len(z)+1); F=[]
        for f_,q in h.groupby('landscape_id'):
            q=q[q.key.isin(ks)]; o=position(h[h.landscape_id!=f_],var)[0]; q=q[q.key.isin(o.index)]
            if len(q)<5: continue
            a=((q.k+.25)/(q.n+.5)).values; F.append((f_,q.key.values,a,dm(q.key.values,tr)))
        df=lambda x,D0:float(rao(1-x,D0)-rao(x,D0)); y=np.array([df(a,D0) for _,_,a,D0 in F]); x=np.array([df(position(h[h.landscape_id!=f_],var)[0][k].values,D0) for f_,k,_,D0 in F]); cr=lambda a,b:np.corrcoef(rankdata(a),rankdata(b))[0,1]; r=cr(x,y); zs_,zt=[],[]
        for _ in range(NB): q=pd.Series(g.permutation(p),ks); zs_.append(cr([df(q[k].values,D0) for _,k,_,D0 in F],y)); q=pd.Series(np.sort(p)[np.argsort(np.argsort(L_@g.standard_normal(len(ks))))],ks); zt.append(cr([df(q[k].values,D0) for _,k,_,D0 in F],y))
        out.append(dict(sample=nm,trait=tr,species=len(ks),cells=int(m.sum()),upper=up.mean(),lower=lo.mean(),diff=ob,cells_lower_higher=(lo>up).mean(),P_map=max(pv(ns,ob),pv(nt,ob)),P_map_shuffle=pv(ns,ob),forests=len(F),same_sign=int((x*y>0).sum()),forests_lower_higher=int((y>0).sum()),forest_diff=y.mean(),rho=r,P_forest=max((1+(np.array(zs_)>=r).sum())/(NB+1),(1+(np.array(zt)>=r).sum())/(NB+1)))); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in out[-1].items()},flush=True)
        if write:
            o=pd.DataFrame({'n':n[m],'upper':up,'lower':lo},index=NEO[m]).add_prefix(tr+'_'); mp=o if mp is None else mp.join(o,how='outer'); pd.DataFrame(dict(forest=[f[0] for f in F],species=[len(f[1]) for f in F],observed=y,predicted=x)).to_csv(f'results/forests_{tr}.csv',index=False)
    if write: mp.join(c[['row','col','lon','lat']]).to_csv('results/map.csv.gz'); pos_.rename('upper_share').to_csv('results/positions.csv')
    return pd.DataFrame(out)
PH={'Phyllostomidae'}; A=run('leaf-nosed bats, known effort',KN,PH,True); p=np.r_[A.P_map.values,A.P_forest.values]; i=p.argsort(); hh=np.zeros(4); k=0
for a,b in enumerate(i): k=max(k,min(1,p[b]*(4-a))); hh[b]=k
print('MAIN Holm: map voice %.3f, map finger %.3f, forests voice %.3f, forests finger %.3f'%tuple(hh)); B=run('leaf-nosed bats, unknown effort in',AL,PH); C_=run('all netted families, known effort',KN,None); pd.concat([A,B,C_]).to_csv('results/tests.csv',index=False)
