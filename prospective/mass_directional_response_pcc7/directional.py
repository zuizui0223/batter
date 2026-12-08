"""PCC7: fixed species/forest intercepts, directional trait x environment block."""
from pathlib import Path
import importlib.util,json,hashlib
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
src=HERE.parent/'resource_access_context_pcc5'/'fit.py'
spec=importlib.util.spec_from_file_location('pcc5',src)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
AX=['canopy','profile','roughness'];PLANT=['det_fruit','det_nect','det_seed','det_plantother']
EXT=m.m.EXT
def pinned(path,expected):
    b=path.read_bytes()
    assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==expected,path
    return b
def read():
    raw,a,K=m.read()
    e=pd.read_csv(m.m.H)
    e=e[e.containing_complete & e.profile.notna()][['forest','profile']]
    c=pd.read_csv(m.m.P/'sdm_forest_inputs.csv')[['forest','canopy']]
    path=HERE.parent/'phylogenetic_geometry_pcc3'/'GEOMETRY_SOURCE_READBACK.json'
    g=pd.DataFrame(json.loads(pinned(path,'3eda34d8c3dc154dc5c4649c5b23d610e42adcb6'))['metrics'])
    g=g[(g.radius==1000)&g.eligible&(g.coverage>=.9)][['forest','roughness']]
    e=e.merge(c,on='forest',validate='one_to_one').merge(g,on='forest',validate='one_to_one')
    assert len(e)==11 and np.isfinite(e[AX]).all().all()
    return raw,a,K,e
def panel(raw,a,e,joint=False,minimum=5,cap=30):
    d=m.panel(raw,a,'capture',joint,minimum,cap).dropna(subset=['mass'])
    d=d.merge(e,on='forest',validate='many_to_one')
    d=d[d.groupby(['forest','condition']).forest.transform('size')>=2].copy()
    d['plant']=d[PLANT].sum(axis=1)/100
    pre=m.support(d)
    while True:
        n=len(d)
        d=d[d.groupby('species').forest.transform('nunique')>=2]
        d=d[d.groupby('forest').species.transform('nunique')>=3]
        if len(d)==n:break
    return d.reset_index(drop=True),pre
def supports(d):
    return dict(m.support(d),threeplus=int((d.groupby('species').forest.nunique()>=3).sum()),mass_range=np.exp([d.mass.min(),d.mass.max()]).tolist())
def prepare(tr,te,traits):
    species=sorted(tr.species.unique());forests=sorted(tr.forest.unique())
    if not set(te.species)<=set(species):raise ValueError('unknown species')
    ts=tr.drop_duplicates('species')[traits];es=tr.drop_duplicates('forest')[AX]
    tm=ts.mean();td=ts.std(ddof=0);em=es.mean();ed=es.std(ddof=0)
    if (td<=1e-12).any() or (ed<=1e-12).any():raise ValueError('constant predictor')
    terms=[f'{t}:{x}' for t in traits for x in AX]
    def mat(d):
        s=(d.species.to_numpy()[:,None]==np.asarray(species)[None,:]).astype(float)
        f=(d.forest.to_numpy()[:,None]==np.asarray(forests[1:])[None,:]).astype(float)
        t=((d[traits]-tm)/td).to_numpy();e=((d[AX]-em)/ed).to_numpy()
        inter=(t[:,:,None]*e[:,None,:]).reshape(len(d),len(terms))
        return np.column_stack([s,f,inter])
    X=mat(tr);T=mat(te);rank=np.linalg.matrix_rank(X);cond=np.linalg.cond(X)
    if rank!=X.shape[1] or cond>1e8:raise ValueError(f'fixed design rank {rank}/{X.shape[1]}, condition {cond}')
    support=((te[AX]>=es.min())&(te[AX]<=es.max())).all(axis=1).to_numpy()
    return X,T,terms,dict(rank=int(rank),condition=float(cond),species=species,forests=forests,trait_mean=tm.to_dict(),trait_sd=td.to_dict(),env_mean=em.to_dict(),env_sd=ed.to_dict()),support
def fit(tr,te,K,traits):
    X,T,terms,info,within=prepare(tr,te,traits);n,p=X.shape
    y=tr.y.to_numpy();v=tr.v.to_numpy();tip=tr.tip.to_numpy();f=tr.forest.to_numpy()
    F=(f[:,None]==f).astype(float);S=(tip[:,None]==tip).astype(float);P=K[np.ix_(tip,tip)]
    mats=np.stack([S*F,P*F]);eye=np.eye(n)
    def obj(t,detail=False):
        C=np.einsum('i,ijk->jk',t,mats);C[np.diag_indices(n)]+=v
        L=cho_factor(C,lower=True,check_finite=False);U=cho_solve(L,X,check_finite=False);cy=cho_solve(L,y,check_finite=False)
        A=X.T@U;LA=cho_factor(A,lower=True,check_finite=False);Ai=cho_solve(LA,np.eye(p),check_finite=False);beta=Ai@(X.T@cy);al=cy-U@beta
        val=.5*(2*np.log(np.diag(L[0])).sum()+2*np.log(np.diag(LA[0])).sum()+y@al)
        if detail:return val,beta,Ai
        inv=cho_solve(L,eye,check_finite=False);grad=.5*np.einsum('ij,kij->k',inv-U@Ai@U.T-np.outer(al,al),mats)
        return val,grad
    starts=[[.2,.8],[.8,.2]]
    opt=[minimize(obj,a,jac=True,bounds=[(0,None)]*2,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':2000}) for a in starts]
    kkt=[float(np.max(np.abs(np.where(r.x<1e-8,np.minimum(r.jac,0),r.jac)))) for r in opt];gap=abs(opt[0].fun-opt[1].fun)
    if gap>1e-5 or max(kkt)>1e-4:raise RuntimeError((gap,kkt,[str(r.message) for r in opt]))
    r=min(opt,key=lambda r:r.fun);val,b,Ai=obj(r.x,True)
    coefs={}
    for i,t in enumerate(terms):
        k=p-len(terms)+i;est=float(b[k]);se=float(np.sqrt(Ai[k,k]))
        coefs[t]=dict(estimate=est,se=se,lo=est-1.96*se,hi=est+1.96*se)
        if t.startswith('mass:'):
            coefs[t]['doubling_per_env_sd']=est*np.log(2)/info['trait_sd']['mass']
    q=te[['forest','condition','species','y']].copy();q['pred']=T@b;q['within']=within
    return dict(t=r.x.tolist(),objective=float(val),kkt=max(kkt),gap=float(gap),design=info,coefs=coefs,pred=q.to_dict('records'))
def score(models):
    pred=[]
    for key,v in models.items():
        for name,r in v.items():pred.extend(dict(fold=key,model=name,**x) for x in r['pred'])
    q=pd.DataFrame(pred)
    if not len(q):return None
    assert not q.duplicated(['forest','condition','species','model']).any()
    assert q.groupby(['forest','condition','species']).model.nunique().eq(2).all()
    s=q.groupby(['forest','species','model']).agg(y=('y','mean'),pred=('pred','mean'),within=('within','all')).reset_index()
    by=[]
    for f,a in s.groupby('forest'):
        z={}
        for name,b in a.groupby('model'):
            o=b.y.to_numpy();p=b.pred.to_numpy();o=o-o.mean();p=p-p.mean()
            i,j=np.triu_indices(len(o),1);prod=(o[i]-o[j])*(p[i]-p[j])
            z[name]=dict(mse=float(np.mean((p-o)**2)),mae=float(np.mean(np.abs(p-o))),rank=float(np.mean(np.where(prod>1e-12,1,np.where(prod< -1e-12,0,.5)))))
        assert len(z)==2
        by.append(dict(forest=f,taxa=int(len(a)/2),within=bool(a.within.all()),**z))
    out=dict(rows=len(q)//2,taxa=q.species.nunique(),forests=len(by),by_forest=by,means={},gain={})
    for k in ['mse','mae','rank']:
        out['means'][k]={name:float(np.mean([r[name][k] for r in by])) for name in ['A','B']}
        diff=np.array([r['A'][k]-r['B'][k] for r in by]) if k!='rank' else np.array([r['B'][k]-r['A'][k] for r in by])
        out['gain'][k]=dict(mean=float(diff.mean()),wins=int((diff>1e-6).sum()),losses=int((diff< -1e-6).sum()),ties=int((np.abs(diff)<=1e-6).sum()),loo_min=float(min(np.delete(diff,i).mean() for i in range(len(diff)))) if len(diff)>1 else None)
    return out
def evaluate(d,K,joint,hold):
    traits=['plant']+(['ar','pf'] if joint else [])
    folds=[(f,{f}) for f in sorted(d.forest.unique())] if hold=='one' else [('five',EXT)]
    out={};failure=[];attr=[]
    for key,held in folds:
        tr=d[~d.forest.isin(held)];raw=d[d.forest.isin(held)]
        te=raw[raw.species.isin(tr.species)].copy()
        te=te[te.groupby('forest').species.transform('nunique')>=3]
        attr.append(dict(fold=key,train=supports(tr),test_raw=len(raw),test_eligible=len(te),test_forests=sorted(te.forest.unique()),unknown_or_sparse=len(raw)-len(te)))
        if not len(te):continue
        try:out[key]={'A':fit(tr,te,K,traits),'B':fit(tr,te,K,traits+['mass'])}
        except Exception as ex:failure.append(dict(fold=key,error=str(ex)))
    s=score(out) if out and not failure else None
    if s is not None:
        denom=sum(r['test_raw'] for r in attr);s['coverage']=s['rows']/denom
        s['gate']=bool(s['forests']>=(8 if hold=='one' else 4) and s['coverage']>=.8 and s['gain']['mse']['mean']>1e-6 and s['gain']['mse']['wins']>s['forests']/2 and s['gain']['mae']['mean']>=-1e-6 and s['gain']['mse']['loo_min']>1e-6)
        coefs={}
        for axis in AX:
            v=[r['B']['coefs']['mass:'+axis]['estimate'] for r in out.values()]
            coefs[axis]=dict(min=min(v),max=max(v),positive=sum(x>0 for x in v),negative=sum(x<0 for x in v))
        s['coefficient_fold_ranges']=coefs
    return dict(summary=s,folds=out,failures=failure,attrition=attr)
def main():
    raw,a,K,e=read();result={}
    for name,joint,minimum,cap,want in [('primary',False,5,30,(133,30,11)),('joint',True,5,30,(120,25,11)),('min10',False,10,30,(83,20,11)),('cap100',False,5,100,(133,30,11))]:
        d,pre=panel(raw,a,e,joint,minimum,cap);sp=supports(d);assert tuple(sp[k] for k in ('rows','species','forests'))==want,(name,sp)
        print('SUPPORT',name,json.dumps(dict(pre=pre,retained=sp)),flush=True)
        traits=['plant']+(['ar','pf'] if joint else [])
        full={};err=[]
        for k,t in [('A',traits),('B',traits+['mass'])]:
            try:full[k]=fit(d,d.iloc[0:0],K,t)
            except Exception as ex:err.append(dict(model=k,error=str(ex)))
        print('FULL',name,json.dumps(dict(models=full,failures=err)),flush=True)
        holds={k:evaluate(d,K,joint,k) for k in ['one','five']}
        for k,r in holds.items():
            print('RESULT',name,k,json.dumps({i:j for i,j in r.items() if i!='folds'}),flush=True)
        result[name]=dict(support=sp,pre=pre,full=full,full_failures=err,holds=holds)
    (HERE/'PCC7_RESULT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
