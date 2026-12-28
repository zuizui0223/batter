"""python3 run.py : see PLAN.md"""
import os,sys; import numpy as np,pandas as pd; from scipy.optimize import minimize; HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE)
S=pd.read_csv('../complete_v1/inputs/surveys.csv'); K=pd.read_csv('../new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(K).fillna(S.taxon_key); S=S[(S.landscape_id!='Greensboro')&S.n.notna()&S.q.notna()].copy(); S.loc[S.bone_level>3,'bone']=np.nan
S=S.groupby(['method','landscape_id','key']).agg(k=('n',lambda x:(x*S.loc[x.index,'q']).sum()),n=('n','sum'),bone=('bone','first'),mass=('mass','first'),peak=('peak','first'),family=('family','first'),inv=('invertebrate_diet','first'),hd=('high_duty','first')).reset_index(); S['y']=np.log((S.k+.5)/(S.n-S.k+.5)); S['v']=1/(S.k+.5)+1/(S.n-S.k+.5)
def fit(y,v,f,s,X=None,start=None):
    n=len(y); Zf=(f[:,None]==np.unique(f)).astype(float); Zs=(s[:,None]==np.unique(s)).astype(float); Kf,Ks=Zf@Zf.T,Zs@Zs.T; X=np.ones((n,1)) if X is None else X
    def nll(t):
        a,b,c=np.exp(t); V=a*Kf+b*Ks; V[np.diag_indices(n)]+=c+v; L=np.linalg.cholesky(V); A=np.linalg.solve(L,np.column_stack([X,y])); XX=A[:,:-1].T@A[:,:-1]; q=A[:,:-1].T@A[:,-1]; r=A[:,-1]@A[:,-1]-q@np.linalg.solve(XX,q); return np.log(np.diag(L)).sum()+.5*np.linalg.slogdet(XX)[1]+.5*r
    o=minimize(nll,np.zeros(3) if start is None else start,method='L-BFGS-B',bounds=[(-9,5)]*3); return np.exp(o.x),o.x
def comp(d,X=None,start=None): return fit(d.y.to_numpy(float),d.v.to_numpy(float),pd.factorize(d.landscape_id)[0],pd.factorize(d.key)[0],X,start)
R=[]
def rep(name,d,B=0):
    (a,b,c),t=comp(d); z=[]; g=np.random.default_rng(1); fs=d.landscape_id.unique(); G={f:h for f,h in d.groupby('landscape_id')}
    lg=lambda x:np.log(x/(1-x)); ex=lambda x:1/(1+np.exp(-x)); share=min(max(b/(b+c),1e-6),1-1e-6); fi,si=pd.factorize(d.landscape_id)[0],pd.factorize(d.key)[0]; v=d.v.to_numpy(float)
    for _ in range(B):
        y=np.sqrt(a)*g.standard_normal(fi.max()+1)[fi]+np.sqrt(b)*g.standard_normal(si.max()+1)[si]+np.sqrt(c+v)*g.standard_normal(len(d)); (p,q,r_),_t=fit(y,v,fi,si,start=t); z.append(q/(q+r_))
    J=[]
    if B:
        for f in fs: (p,q,r_),_t=comp(d[d.landscape_id!=f],start=t); J.append(q/(q+r_))
    J=np.array(J); n=len(fs); se=np.sqrt((n-1)/n*((lg(np.clip(J,1e-6,1-1e-6))-lg(np.clip(J,1e-6,1-1e-6)).mean())**2).sum()) if B else np.nan; pl,ph=(np.quantile(z,[.025,.975]) if B else (np.nan,np.nan)); jl,jh=ex(lg(share)-2.03*se),ex(lg(share)+2.03*se)
    r=dict(sample=name,forests=n,species=d.key.nunique(),repeated=int((d.groupby('key').size()>1).sum()),rows=len(d),var_forest=a,var_species=b,var_interaction=c,mean_error=v.mean(),species_share=share,sim_lo=pl,sim_hi=ph,jack_lo=jl,jack_hi=jh,loo_min=J.min() if B else np.nan,loo_max=J.max() if B else np.nan,share_of_all=b/(a+b+c)); R.append(r); print({k:(round(float(x),3) if isinstance(x,(float,np.floating)) else x) for k,x in r.items()},flush=True); return r
if __name__=='__main__':
    C_=S[S.method=='capture']; A=S[(S.method=='acoustic')]; big=lambda d,m:d[d.n>=m]
    rep('MAIN captures, 5 or more records',big(C_,5),500); rep('recordings, 5 or more records',big(A,5),500)
    rep('captures, 10 or more',big(C_,10),300); rep('captures, 20 or more',big(C_,20),300); d=big(C_,5); rep('captures, species in 2 or more forests',d[d.groupby('key').key.transform('size')>1],300); rep('captures, Phyllostomidae',d[d.family=='Phyllostomidae'],300); rep('captures, other families',d[d.family!='Phyllostomidae'],300)
    pd.DataFrame(R).to_csv('results/shares.csv',index=False)
    Z=lambda x:(x-x.mean())/x.std()
    for nm,h,cols in(('Phyllostomidae captures',d[d.family=='Phyllostomidae'],['bone','mass']),('insect-eaters recorded',big(A,5)[lambda q:(q.inv.fillna(100)>=90)&~q.hd.astype(bool)],['peak','mass'])):
        h=h.dropna(subset=cols); (a,b,c),_=comp(h); print(nm,'rows',len(h),'species',h.key.nunique(),'species variance',round(b,2),end=' ')
        for u in([cols[0]],[cols[1]],cols): (p,q,r),_=comp(h,np.column_stack([np.ones(len(h))]+[Z(h[x]) for x in u])); print('| with','+'.join(u),round(q,2),f'({1-q/b:.0%} removed)',end=' ')
        print()
    # a species' mean in the other forests as the prediction, scored within forest
    for nm,h in(('captures',d),('recordings',big(A,5))):
        e0=e1=0;m=0; rs=[]
        for f,g in h.groupby('landscape_id'):
            o=h[h.landscape_id!=f]; o=o.assign(r=o.y-o.groupby('landscape_id').y.transform('mean')); u=o.groupby('key').r.agg(['sum','size']); g=g[g.key.isin(u.index)]
            if len(g)<4: continue
            p=(u['sum']/(u['size']+1)).reindex(g.key).values; y=g.y.values-g.y.mean(); p=p-p.mean(); e0+=np.mean(y**2); e1+=np.mean((y-p)**2); m+=1; rs.append(pd.Series(p).corr(pd.Series(y),method='spearman'))
        print(nm,'forests',m,'error removed by knowing the species elsewhere',f'{1-e1/e0:.0%}','median rank correlation',round(np.nanmedian(rs),2),'positive',int((np.array(rs)>0).sum()))
