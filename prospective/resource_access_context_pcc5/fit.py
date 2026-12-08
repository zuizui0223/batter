"""PCC5 fixed dietary/access similarity context kernels; no local-resource inference."""
from pathlib import Path
import importlib.util,json,hashlib
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve,solve_triangular
from scipy.optimize import minimize
from scipy.special import expit
from scipy.spatial.distance import cdist
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('pcc2',HERE.parent/'phylogenetic_gradient_pcc2'/'gradient.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
D=['det_inv','det_vend','det_vect','det_vfish','det_vunk','det_scav','det_fruit','det_nect','det_seed','det_plantother']
X=['ar','pf','mass']
GH,W=hermgauss(30);W/=np.sqrt(np.pi)
BASE=[0,1,2,3,4]
MODELS={'N':BASE,'R':BASE+[5],'T':BASE+[6],'RT':BASE+[5,6],'RTX':BASE+[5,6,7]}
def read():
    raw,_,K=m.read()
    for name,h in [('traits.csv','4918c802c8eced5472e6e6bf791ee597abd6973f'),('reported_traits.csv','8a3a615e08a42f15df6baf319bd5393d13d801fa')]:
        b=(HERE/'sources'/name).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==h,name
    di=pd.read_csv(HERE/'sources/traits.csv')
    di=di[di[D].notna().all(axis=1)&di[D].ge(0).all(axis=1)&np.isclose(di[D].sum(axis=1),100,rtol=0,atol=1e-7)].copy()
    di['mass']=np.log(di.adult_mass_g.where(di.adult_mass_g>0))
    tr=pd.read_csv(HERE/'sources/reported_traits.csv')
    tr['ar']=np.log(tr['aspect.ratio'].where(tr['aspect.ratio']>0));tr['pf']=np.log(tr['peak.f'].where(tr['peak.f']>0))
    a=di[['species','mass']+D].merge(tr[['species','ar','pf']],how='left',on='species',validate='one_to_one')
    return raw,a,K
def panel(raw,a,method,joint,minimum=5,cap=30):
    d=raw[(raw.method==method)&(raw.records>=minimum)&raw.tip.notna()&raw.forest.ne('PedrasGrandes')].dropna(subset=['low','high','effort_ratio'])
    d=d[d.effort_ratio>0];d=d[d.groupby(['forest','condition']).forest.transform('size')>=2]
    d=d.merge(a,on='species',validate='many_to_one')
    if joint:d=d.dropna(subset=X)
    d=d[d.groupby(['forest','condition']).forest.transform('size')>=2].reset_index(drop=True)
    d['tip']=d.tip.astype(int);d['genus']=d.species.str.split('_').str[0]
    assert np.allclose(d.low+d.high,d.records)
    n=np.minimum(cap,d.records);h=n*d.high/d.records+.5;l=n*d.low/d.records+.5
    d['y']=np.log(h/l/d.effort_ratio);d['v']=1/h+1/l
    return d
def support(d):
    return dict(rows=len(d),species=d.species.nunique(),forests=d.forest.nunique(),genera=d.genus.nunique(),repeat=int((d.groupby('species').forest.nunique()>=2).sum()))
def fit(tr,te,K,joint,active,scale=1,diagnose=False):
    n=len(tr);y=tr.y.to_numpy();v=tr.v.to_numpy();one=np.ones(n)
    if joint:
        u=tr.drop_duplicates('species')[X]
        mu=u.mean().to_numpy();sd=u.std(ddof=0).to_numpy()
        assert np.all(sd>1e-12)
    def kernels(a,b):
        P=K[np.ix_(a.tip.to_numpy(),b.tip.to_numpy())];S=(a.tip.to_numpy()[:,None]==b.tip.to_numpy()).astype(float);F=(a.forest.to_numpy()[:,None]==b.forest.to_numpy()).astype(float)
        R=np.sqrt(a[D].to_numpy()/100)@np.sqrt(b[D].to_numpy()/100).T
        if joint:
            T=np.exp(-cdist((a[X].to_numpy()-mu)/sd,(b[X].to_numpy()-mu)/sd,'sqeuclidean')/(2*len(X)));J=R*T
            global_cov=scale*(R+T+J)
        else:
            T=np.zeros_like(R);J=T;global_cov=scale*R
        return np.stack([P,S,F,S*F,P*F,R*F,T*F,J*F]),global_cov
    mats,glob=kernels(tr,tr);sel=mats[active];eye=np.eye(n)
    def obj(t,detail=False):
        C=glob+np.einsum('i,ijk->jk',t,sel);C[np.diag_indices(n)]+=v
        L=cho_factor(C,lower=True,check_finite=False);u=cho_solve(L,one,check_finite=False);cy=cho_solve(L,y,check_finite=False)
        xx=one@u;beta=one@cy/xx;al=cy-u*beta
        val=.5*(2*np.log(np.diag(L[0])).sum()+np.log(xx)+y@al)
        if detail:return val,L,u,xx,beta,al
        inv=cho_solve(L,eye,check_finite=False)
        grad=.5*np.einsum('ij,kij->k',inv-np.outer(u,u)/xx-np.outer(al,al),sel)
        return val,grad
    starts=[[1 if k==0 else .25 for k in active],[.2 if k==0 else .7 for k in active]]
    runs=[minimize(obj,a,jac=True,bounds=[(0,None)]*len(active),method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-7,'maxiter':2000}) for a in starts]
    kkt=[float(np.max(np.abs(np.where(r.x<1e-8,np.minimum(r.jac,0),r.jac)))) for r in runs];gap=abs(runs[0].fun-runs[1].fun)
    if gap>1e-5 or max(kkt)>1e-4:raise RuntimeError((active,gap,kkt,[str(r.message) for r in runs]))
    r=min(runs,key=lambda r:r.fun);val,L,u,xx,beta,al=obj(r.x,True)
    out=dict(active=active,t=r.x.tolist(),val=float(val),beta=float(beta),gap=float(gap),kkt=max(kkt),pred=[])
    if diagnose:
        assert active==BASE
        low=np.tril(L[0]);z=solve_triangular(low,one,lower=True);z/=np.linalg.norm(z);Q=eye-np.outer(z,z)
        ww=[]
        for a in mats[:8 if joint else 6]:
            b=solve_triangular(low,a,lower=True)
            b=solve_triangular(low,b.T,lower=True).T
            ww.append((Q@b@Q).ravel())
        w=np.array(ww);G=w@w.T;diag=np.diag(G);norm=np.sqrt(diag);assert np.all(norm>0)
        E=G/np.outer(norm,norm);ev=np.linalg.eigvalsh(E)
        frac=[]
        for k in range(5,len(w)):
            residual=w[k]-np.linalg.lstsq(w[:5].T,w[k],rcond=1e-12)[0]@w[:5]
            frac.append(float(residual@residual/diag[k]))
        out['diagnostic']={'normalized_eigenvalues':ev.tolist(),'residual_info_fraction':frac,'full_rank':bool(ev.min()>1e-9),'gate':bool(ev.min()>1e-9 and min(frac)>1e-6)}
    if len(te):
        cross,gg=kernels(te,tr);cross=gg+np.einsum('i,ijk->jk',r.x,cross[active])
        pr0,gg0=kernels(te,te);prior=np.diag(gg0)+sum(t*np.diag(k) for t,k in zip(r.x,pr0[active]))
        mean=beta+cross@al;pv=prior-(cross*cho_solve(L,cross.T,check_finite=False).T).sum(1)+(1-cross@u)**2/xx
        assert pv.min()>-1e-8
        p=expit(mean[:,None]+np.log(te.effort_ratio.to_numpy())[:,None]+np.sqrt(2*np.maximum(pv,0))[:,None]*GH)@W
        p=np.clip(p,1e-12,1-1e-12);obs=te.high.to_numpy()/te.records.to_numpy()
        q=te[['forest','condition','species','genus']].copy();q['y']=obs;q['p']=p;q['ce']=-obs*np.log(p)-(1-obs)*np.log1p(-p);q['mae']=np.abs(obs-p);q['latent_mean']=mean;q['latent_var']=pv
        out['pred']=q.to_dict('records')
    return out
def run_models(tr,te,K,joint,scale=1,diag=False):
    models=MODELS if joint else {k:MODELS[k] for k in ('N','R')}
    out={}
    for k,a in models.items():
        out[k]=fit(tr,te,K,joint,a,scale,diag and k=='N')
        if diag and k=='N' and not out[k]['diagnostic']['gate']:break
    return out
def succinct(r):return {k:{a:b for a,b in v.items() if a!='pred'} for k,v in r.items()}
def aggregate(folds,allrows,joint):
    p=[]
    for gen,models in folds.items():
        for model,r in models.items():
            p.extend(dict(model=model,**x) for x in r['pred'])
    q=pd.DataFrame(p)
    if not len(q):return {'gate':False,'reason':'no scored rows'}
    names=list(MODELS) if joint else ['N','R']
    assert not q.duplicated(['forest','condition','species','model']).any()
    assert (q.groupby(['forest','condition','species']).model.nunique()==len(names)).all()
    unique=q[q.model=='N'];site=q.groupby(['forest','species','model'])[['ce','mae']].mean().groupby(['forest','model']).mean().unstack('model')
    out=dict(rows=len(unique),taxa=unique.species.nunique(),genera=unique.genus.nunique(),forests=len(site),coverage=len(unique)/allrows,means={metric:{k:float(site[metric][k].mean()) for k in names} for metric in ('ce','mae')},contrasts={},by_forest=[])
    out['support_gate']=bool(out['forests']>=6 and out['genera']>=10 and out['coverage']>=.8)
    for a,b in [('N','R')]+([('T','RT'),('R','RT'),('RT','RTX'),('N','RTX'),('N','T')] if joint else []):
        ce=site.ce[a]-site.ce[b];mae=site.mae[a]-site.mae[b]
        loo=[float(ce.drop(f).mean()) for f in ce.index]
        out['contrasts'][a+'_'+b]=dict(ce_gain=float(ce.mean()),mae_gain=float(mae.mean()),wins=int((ce>1e-6).sum()),losses=int((ce< -1e-6).sum()),ties=int((ce.abs()<=1e-6).sum()),loo_min=min(loo),loo_max=max(loo),gate=bool(out['support_gate'] and ce.mean()>1e-6 and (ce>1e-6).sum()>len(ce)/2 and mae.mean()>=-1e-6 and min(loo)>1e-6))
    for f,r in site.iterrows():out['by_forest'].append(dict(forest=f,**{metric:{k:float(r[(metric,k)]) for k in names} for metric in ('ce','mae')}))
    return out
def main():
    raw,a,K=read();configs=[('capture_diet','capture',False,(175,55,16,38)),('capture_joint','capture',True,(144,36,14,24)),('acoustic_diet','acoustic',False,(72,42,9,19))]
    ds={name:panel(raw,a,meth,joint) for name,meth,joint,_ in configs}
    for name,_,_,want in configs:
        s=support(ds[name]);assert tuple(s[k] for k in ('rows','species','forests','genera'))==want,(name,s)
    print('SUPPORT',json.dumps({k:support(v) for k,v in ds.items()}),flush=True)
    result={}
    for name,meth,joint,_ in configs:
        d=ds[name];full=run_models(d,d.iloc[0:0],K,joint,diag=True)
        print('FULL',name,json.dumps(succinct(full)),flush=True)
        if not full['N']['diagnostic']['gate']:
            result[name]={'support':support(d),'full':full,'stop':'kernel identifiability'};continue
        folds={};fail=[]
        for genus in sorted(d.genus.unique()):
            tr=d[d.genus!=genus];te=d[d.genus==genus]
            donor=tr.groupby('forest').species.nunique();te=te[te.forest.isin(donor[donor>=2].index)]
            if not len(te):continue
            try:folds[genus]=run_models(tr,te,K,joint)
            except Exception as ex:fail.append({'genus':genus,'error':str(ex)})
        if fail:
            print('FAILURES',name,json.dumps(fail),flush=True)
            result[name]={'support':support(d),'full':full,'folds':folds,'failures':fail,'stop':'incomplete folds'};continue
        summary=aggregate(folds,len(d),joint);print('SUMMARY',name,json.dumps(summary),flush=True)
        sens={}
        for tag,minimum,cap,scale in [('min10',10,30,1),('cap100',5,100,1),('prior025',5,30,.25),('prior4',5,30,4)]:
            h=panel(raw,a,meth,joint,minimum,cap)
            try:sens[tag]={'support':support(h),'models':succinct(run_models(h,h.iloc[0:0],K,joint,scale,True))}
            except Exception as ex:sens[tag]={'support':support(h),'stop':str(ex)}
        print('SENSITIVITY',name,json.dumps(sens),flush=True)
        result[name]={'support':support(d),'full':full,'folds':folds,'summary':summary,'sensitivity':sens}
    (HERE/'PCC5_RESULT.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    (HERE/'PCC5_SUMMARY.json').write_text(json.dumps({k:{a:b for a,b in v.items() if a!='folds'} for k,v in result.items()},indent=2,allow_nan=False)+'\n')
    print('COMPLETE',flush=True)
if __name__=='__main__':
    with threadpool_limits(limits=1):main()
