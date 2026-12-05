"""E7: observation-information prioritization under fixed share, no ecological fitting."""
import sys,json,hashlib,zipfile,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent; out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
oldzip=Path(sys.argv[1]);e6zip=Path(sys.argv[2])
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def gitsha(p):
    b=Path(p).read_bytes();return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
pins={'JDF29_RESULT_20261205.json':'b55265000636c27c0385b86e3c3805ff57fc660c',
      'JDF29_FD_ERROR_DONOR_20261205.json':'95e393645d67c1deb226c4e28de0ed1904e97ed0',
      'JDF29_FD_ERROR_EXTERNAL_20261205.json':'b2f9d40b57cf042a6579db3934657faf8997d1b3',
      'JDF29_FUNCTIONAL_LEVERAGE_RESULT_20261205.json':'ad0fef448b74d4468a021be42281363b7cb47a1d'}
for f,s in pins.items():assert gitsha(here/f)==s
assert sha(oldzip)=='78896221559adf436113d6ccf9484eaf1e19e4b9c44ffb6b0b46b2ae052b92e4'
assert sha(e6zip)=='2019f3d05328752985d0bce2f1d7b54744e889c570d23383926d9bc78cf06972'
fit=json.loads((here/'JDF29_RESULT_20261205.json').read_text())
donor=json.loads((here/'JDF29_FD_ERROR_DONOR_20261205.json').read_text())['donor']
external=json.loads((here/'JDF29_FD_ERROR_EXTERNAL_20261205.json').read_text())['external']
names=np.array(fit['full']['species']);assert len(names)==29 and names.tolist()==sorted(names)
z=np.array([fit['full']['scaled'][s] for s in names])
Xall=[z[:,3:5],z[:,1:2]]
domains=['skeletal','acoustic'];policies=['U','X','L','C'];budgets=[1,3,5]
audit={'mass_closure':0.,'box_violation':0.,'support_feasibility':0.,'nested_width_violation':0.,
       'observed_containment_violation':0.,'replay_old_fd':0.,'replay_e6_width':0.,
       'lp_checks':0,'lp_error':0.,'centroid_derivative_sum':0.,'complement_inverse_error':0.,
       'selected_duplicates':0,'selected_unsupported':0,'support_evaluations':0,'singleton_checks':0}
def err(k,v):audit[k]=max(audit[k],float(np.max(np.abs(v))))
def pos(k,v):audit[k]=max(audit[k],float(max(0.,np.max(v))))
def qtl(v):return np.quantile(v,[0,.1,.5,.9,1]).tolist()
def mom(U,q,w,X):
    assert U.shape==q.shape
    err('mass_closure',U.sum(1)-1);err('mass_closure',(U*q).sum(1)-w)
    xc=X[None,:,:]-(U@X)[:,None,:]
    V=(U*np.sum(xc*xc,axis=2)).sum(1);assert np.min(V)>1e-12
    K=w*(1-w)*V
    m=np.einsum('ns,nsd->nd',U*q,xc)
    B=(m*m).sum(1)/K
    a=U*q*(1-q);A=a.sum(1);assert (A>0).all()
    xa=np.einsum('ns,nsd->nd',a,xc)/A[:,None]
    d=a[:,:,None]*(xc-xa[:,None,:])
    err('centroid_derivative_sum',d.sum(1))
    return {'xc':xc,'K':K,'B':B,'V':V,'d':d/np.sqrt(K)[:,None,None],
            'disp':U[:,:,None]*xc/np.sqrt(K)[:,None,None]}
def selections(U,mm):
    N,S=U.shape;ok=U>0;assert (ok.sum(1)>=5).all()
    v=np.concatenate([x['d'] for x in mm],axis=2)
    d=np.concatenate([x['disp'] for x in mm],axis=2)
    scores={'U':U,'X':np.linalg.norm(d,axis=2),'L':np.linalg.norm(v,axis=2)}
    orders={k:np.argsort(-np.where(ok,a,-np.inf),axis=1,kind='stable')[:,:5] for k,a in scores.items()}
    vv=v/np.maximum(np.linalg.norm(v,axis=2).max(1),1e-15)[:,None,None]
    inv=np.broadcast_to(np.eye(3),(N,3,3)).copy()
    mat=inv.copy();available=ok.copy();inds=np.arange(N);sel=[]
    for step in range(5):
        V=np.einsum('nij,nsj->nsi',inv,vv)
        score=np.einsum('nsi,nsi->ns',V,vv)
        i=np.argmax(np.where(available,score,-np.inf),axis=1)
        chosen=vv[inds,i];iv=V[inds,i];den=1.+np.einsum('ni,ni->n',chosen,iv)
        inv-=iv[:,:,None]*iv[:,None,:]/den[:,None,None]
        mat+=chosen[:,:,None]*chosen[:,None,:]
        available[inds,i]=False;sel.append(i)
        err('complement_inverse_error',mat@inv-np.eye(3))
    orders['C']=np.column_stack(sel)
    for o in orders.values():
        assert o.shape==(N,5)
        audit['selected_duplicates']+=int(np.sum(np.diff(np.sort(o,axis=1),axis=1)==0))
        audit['selected_unsupported']+=int((~ok[inds[:,None],o]).sum())
    return orders
def dirs(X):
    if X.shape[1]==1:return np.array([[1.],[-1.]])
    a=2*np.pi*np.arange(64)/64;return np.column_stack([np.cos(a),np.sin(a)])
class Bounds:
    def __init__(self,U,w,X,m):
        self.U,self.w,self.X,self.K=U,w,X,m['K']
        self.v=dirs(X);self.proj=X@self.v.T
        self.order=np.argsort(-self.proj,axis=0,kind='stable').T
        self.center=(U@X)@self.v.T
    def envelope(self,lq,hq,check=False):
        U,w,X,K=self.U,self.w,self.X,self.K
        lo=U*lq;hi=U*hq
        assert lo.shape==U.shape and hi.shape==U.shape
        pos('support_feasibility',np.maximum(lo.sum(1)-w,w-hi.sum(1)))
        pos('box_violation',np.maximum(-lo,hi-U))
        assert np.all(lo<=hi+1e-13) and np.all(lo.sum(1)<=w+1e-10) and np.all(hi.sum(1)>=w-1e-10)
        R=w-lo.sum(1);cap=hi-lo
        smin=np.full(len(U),np.inf);smax=np.full(len(U),-np.inf)
        # Exact singleton cases: sum constraint pins remaining free coordinate(s).
        single=(R<1e-12)|((cap.sum(1)-R)<1e-12)|((cap>1e-12).sum(1)<=1)
        # Directional support = base lower assignment + sorted bounded fill.
        for j,order in enumerate(self.order):
            c=cap[:,order]
            cum=np.cumsum(c,axis=1)-c
            g=np.minimum(np.maximum(R[:,None]-cum,0.),c)
            # Mass check for every direction; nonnegativity and cap verified.
            err('mass_closure',g.sum(1)-R)
            pos('box_violation',np.maximum(-g,g-c))
            proj=self.proj[:,j]
            s=lo@proj+g@proj[order]-w*self.center[:,j]
            smin=np.minimum(smin,s);smax=np.maximum(smax,s)
            audit['support_evaluations']+=len(U)
            if check and j in {0,1,7,23,47,63}:
                for i in [0]:
                    lp=linprog(-proj,A_eq=np.ones((1,len(X))),b_eq=[w],bounds=list(zip(lo[i],hi[i])),method='highs')
                    assert lp.success
                    err('lp_error',-lp.fun-w*self.center[i,j]-s[i]);audit['lp_checks']+=1
            if j==0 and single.any():
                t=lo[single].copy();t[:,order]+=g[single]
                mm=t@X-w*(U[single]@X);exact=(mm*mm).sum(1)/K[single]
                audit['singleton_checks']+=int(single.sum())
        factor=1. if X.shape[1]==1 else np.cos(np.pi/64)
        lower=np.minimum(1.,np.maximum(0.,-smin)**2/K)
        upper=np.minimum(1.,np.maximum(0.,smax/factor)**2/K)
        if single.any():lower[single]=exact;upper[single]=exact
        assert np.all(lower<=upper+1e-10)
        return np.column_stack([lower,upper])
def evaluate(U,q,w,Xs,eps,mode,qo=None,check=False):
    mm=[mom(U,q,w,X) for X in Xs]
    oo=selections(U,mm);bb=[Bounds(U,w,X,m) for X,m in zip(Xs,mm)]
    if mode=='reveal':
        assert qo is not None
        err('mass_closure',(U*qo).sum(1)-w)
        l=np.zeros_like(q);h=np.ones_like(q)
        target=[mom(U,qo,w,X)['B'] for X in Xs]
    else:
        l=np.maximum(0,q-eps);h=np.minimum(1,q+eps)
        target=[m['B'] for m in mm]
    base=np.stack([b.envelope(l,h,check) for b in bb],axis=1) # n, domain, lower/upper
    width=base[:,:,1]-base[:,:,0];assert (width>1e-12).all()
    for j,y in enumerate(target):
        pos('observed_containment_violation',np.maximum(base[:,j,0]-y,y-base[:,j,1]))
    N=len(U);inds=np.arange(N)[:,None];results={};ranges={}
    for policy,o in oo.items():
        last=base.copy()
        for k in budgets:
            x=l.copy();y=h.copy();ii=o[:,:k]
            if mode=='reveal':
                x[inds,ii]=qo[inds,ii];y[inds,ii]=qo[inds,ii]
            else:
                x[inds,ii]=np.maximum(0,q[inds,ii]-.2*eps)
                y[inds,ii]=np.minimum(1,q[inds,ii]+.2*eps)
            B=np.stack([b.envelope(x,y,check and k==3 and policy in ('U','L')) for b in bb],axis=1)
            pos('nested_width_violation',np.maximum(last[:,:,0]-B[:,:,0],B[:,:,1]-last[:,:,1]))
            for j,t in enumerate(target):
                pos('observed_containment_violation',np.maximum(B[:,j,0]-t,t-B[:,j,1]))
            reduction=1-(B[:,:,1]-B[:,:,0])/width
            assert np.min(reduction)>-1e-9 and np.max(reduction)<=1+1e-9
            reduction=np.clip(reduction,0,1)
            results[(policy,k)]=np.column_stack([reduction,reduction.mean(1)])
            ranges[(policy,k)]=B
            last=B
    return base,oo,results,ranges
# Independent analytic scalar example: two equally weighted taxa, w=.5.
# With one exact reveal q=(.8,.2), the other is pinned; B=.36 (for any nonconstant scalar traits).
u=np.array([[.5,.5]]);q=np.array([[.8,.2]]);x=np.array([[-1.],[1.]])
b=Bounds(u,.5,x,mom(u,q,.5,x));bb=b.envelope(np.array([[.8,0.]]),np.array([[.8,1.]]),True)
assert np.max(abs(bb-.36))<1e-12
# Existing held and external panels, selection frozen before exact-q reveal.
panels=[]
for kind,source in [('donor',donor),('external',external)]:
    for case in source:
        if case.get('n',len(case.get('models',{}).get('J',{}).get('rows',[])))<5 or not case.get('models',{}).get('J'):continue
        for model in ['J','A']:
            r=case['models'][model];rows=r['rows'];sp=[x['s'] for x in rows];ix=[names.tolist().index(s) for s in sp]
            assert sp==sorted(sp)
            U=np.array([[x['U'] for x in rows]]);q=np.array([[x['q_predicted'] for x in rows]])
            qo=np.array([[x['q_observed'] for x in rows]]);w=r['w'];Xs=[X[ix] for X in Xall]
            for j,d in enumerate(domains):
                err('replay_old_fd',[mom(U,q,w,Xs[j])['B'][0]-r['domains'][d]['predicted'],
                                     mom(U,qo,w,Xs[j])['B'][0]-r['domains'][d]['observed']])
            for mode in ['reveal','nominal']:
                B,O,R,H=evaluate(U,q,w,Xs,.10,mode,qo,check=(mode=='reveal'))
                panels.append({'kind':kind,'scenario':case.get('scenario','external'),'forest':case['forest'],
                               'condition':case.get('condition','pooled'),'cutoff':case.get('cutoff'),
                               'recapture':case.get('recapture'),'exclude':case.get('exclude'),
                               'n':len(sp),'w':w,'model':model,'mode':mode,
                               'base_bounds':B[0].tolist(),'orders':{k:[sp[i] for i in a[0]] for k,a in O.items()},
                               'results':{f'{k}_{b}':{'reduction':R[k,b][0].tolist(),'bounds':H[k,b][0].tolist()} for k,b in R}})
def panel_summary(rows):
    if not rows:return {}
    forests=sorted({r['forest'] for r in rows})
    def fmean(v):return np.mean([np.mean([v[i] for i,r in enumerate(rows) if r['forest']==f],axis=0) for f in forests],axis=0)
    ans={'contexts':len(rows),'forests':len(forests),'budgets':{}}
    for k in budgets:
        a={p:np.array([r['results'][f'{p}_{k}']['reduction'] for r in rows]) for p in policies}
        contrasts={}
        for p in ['X','L','C']:
            for b in ['U','X']:
                if p==b:continue
                d=a[p][:,2]-a[b][:,2]
                loo=[np.mean([np.mean([d[i] for i,r in enumerate(rows) if r['forest']==g]) for g in forests if g!=f]) for f in forests] if len(forests)>1 else []
                contrasts[p+'-'+b]={'forest_equal_gain':float(fmean(d)), 'wins':int((d>1e-10).sum()),
                                    'losses':int((d< -1e-10).sum()),'median_gain':float(np.median(d)),
                                    'delete_one_forest_range':[float(min(loo)),float(max(loo))] if loo else None}
        ans['budgets'][str(k)]={'forest_equal_reduction':{p:fmean(v).tolist() for p,v in a.items()},
                                'median_reduction':{p:np.median(v,axis=0).tolist() for p,v in a.items()},
                                'contrasts':contrasts}
    return ans
ps={}
for model in ['J','A']:
    for sc in ['primary','count10','voucher2']:
        for mode in ['reveal','nominal']:
            ps[f'{sc}_{model}_{mode}']=panel_summary([r for r in panels if r['kind']=='donor' and r['scenario']==sc and r['model']==model and r['mode']==mode])
ext=[r for r in panels if r['kind']=='external' and r['forest']=='Guaribas' and r['cutoff']==5 and not r['exclude']]
(out/'panels.json').write_text(json.dumps({'panels':panels,'summary':ps},indent=2,allow_nan=False))
print('JDF29_DESIGN_PANEL '+json.dumps({'summary':ps,'external_primary':ext,'audit':audit},allow_nan=False),flush=True)

# Map: use exact earlier files and fixed original q.
def members(Z):
    m={Path(x).name:x for x in Z.namelist() if not x.endswith('/')}
    assert len(m)==sum(not x.endswith('/') for x in Z.namelist())
    return m
with zipfile.ZipFile(oldzip) as Z:
    assert Z.testzip() is None;m=members(Z)
    cells=pd.read_csv(Z.open(m['cells.csv.gz']),compression='gzip')
    saved={w:dict(np.load(Z.open(m[f'allocations_{w}.npz']))) for w in [.25,.5,.75]}
with zipfile.ZipFile(e6zip) as Z:
    assert Z.testzip() is None;m=members(Z)
    prev=pd.read_csv(Z.open(m['cell_sensitivity.csv.gz']),compression='gzip')
assert len(cells)==17007 and len(prev)==204084 and not cells.duplicated(['row','col']).any()
U=saved[.5]['horizontal'];N=len(cells);assert U.shape==(N,29) and (U>0).any(0).sum()==28
parent,inv,cnt=np.unique(cells[['parent_row','parent_col']].values,axis=0,return_inverse=True,return_counts=True)
M=len(parent);assert M==481
assert np.isfinite(U).all() and (U>=0).all()
for w,a in saved.items():
    assert a['names'].tolist()==names.tolist() and np.array_equal(a['row'],cells.row) and np.array_equal(a['col'],cells.col) and np.array_equal(a['horizontal'],U)
def pm(x):return np.bincount(inv,weights=x,minlength=M)/cnt
def compare(a,b):
    d=a-b;D=pm(d)
    return {'parent_equal_mean_gain':float(D.mean()),'native_median_gain':float(np.median(d)),
            'native_wins':int((d>1e-10).sum()),'native_losses':int((d< -1e-10).sum()),
            'parent_mean_wins':int((D>1e-10).sum()),'parent_mean_losses':int((D< -1e-10).sum())}
def reduction_summary(a):
    return {'native_median':np.median(a,axis=0).tolist(),'parent_equal_mean':[float(pm(a[:,j]).mean()) for j in range(3)],
            'joint_quantile':qtl(a[:,2])}
scenarios=[(w,m,.10) for w in [.25,.5,.75] for m in ['J','A']]+[(.5,'J',e) for e in [.05,.20]]
ms={};stable={p:np.ones(N,dtype=bool) for p in ['X','L','C']};stableX={p:np.ones(N,dtype=bool) for p in ['L','C']};frames=[]
for w,model,eps in scenarios:
    key=f'{w}_{model}_{eps}';q=saved[w][model]
    print('MAP_DESIGN_START',key,flush=True)
    base,orders,R,ranges=evaluate(U,q,w,Xall,eps,'nominal')
    for j,d in enumerate(domains):
        old=prev[(prev.model==model)&(prev.share==w)&(prev.domain==d)].reset_index(drop=True)
        assert len(old)==N and np.array_equal(old.row,cells.row) and np.array_equal(old.col,cells.col)
        err('replay_old_fd',mom(U,q,w,Xall[j])['B']-old.baseline_pct.values/100)
        # Same directional formula as E6; initial maps have no singleton.
        for i,col in enumerate(['lower','upper']):
            err('replay_e6_width',base[:,j,i]-old[f'{col}_{eps}_pct'].values/100)
    out_arrays={'row':cells.row.values,'col':cells.col.values,'species':names,
                'base_bounds':base}
    for p,o in orders.items():out_arrays[p+'_order']=o.astype(np.int8)
    s={'base_width_pp_median':(100*np.median(base[:,:,1]-base[:,:,0],axis=0)).tolist(),'budgets':{}}
    for k in budgets:
        s['budgets'][str(k)]={'policies':{p:reduction_summary(R[p,k]) for p in policies},'contrasts':{},
                             'selection_overlap_vs_U':{p:float(np.mean([len(set(x)&set(y))/k for x,y in zip(orders[p][:,:k],orders['U'][:,:k])])) for p in ['X','L','C']}}
        for p in ['X','L','C']:
            for b in ['U','X']:
                if p==b:continue
                d=R[p,k]-R[b,k]
                c=compare(R[p,k][:,2],R[b,k][:,2])
                c['both_domain_win_cells']=int(((d[:,0]>1e-10)&(d[:,1]>1e-10)).sum())
                c['tradeoff_cells']=int(((d[:,0]*d[:,1]<0)&(abs(d[:,0])>1e-10)&(abs(d[:,1])>1e-10)).sum())
                s['budgets'][str(k)]['contrasts'][p+'-'+b]=c
        for p in policies:
            out_arrays[f'{p}_{k}_reduction']=R[p,k]
            out_arrays[f'{p}_{k}_bounds']=ranges[p,k]
    if eps==.1:
        for p in stable:stable[p]&=R[p,3][:,2]>R['U',3][:,2]+1e-10
        for p in stableX:stableX[p]&=R[p,3][:,2]>R['X',3][:,2]+1e-10
    if w==.5 and model=='J' and eps==.1:
        for p in policies:
            frame=cells[['row','col','parent_row','parent_col']].copy();frame['policy']=p
            for k in budgets:
                for j,d in enumerate(['skeletal','acoustic','joint']):frame[f'{d}_{k}']=R[p,k][:,j]
                for i in range(k):frame[f'priority_{i+1}']=names[orders[p][:,i]]
            frames.append(frame)
        # Map displayed as modeled information-width reduction, not observed functional diversity.
        fig,axs=plt.subplots(2,3,figsize=(13,8),constrained_layout=True)
        for j,d in enumerate(domains):
            for k,p in enumerate(['U','L','C']):
                ax=axs[j,k];v=100*R[p,3][:,j]
                sc=ax.scatter(cells.lon,cells.lat,c=v,s=2,cmap='viridis',vmin=0,vmax=100,linewidths=0)
                ax.set_title(f'{d}: {p}, 3 taxa');ax.set_aspect('equal');ax.set_xlabel('longitude');ax.set_ylabel('latitude')
                fig.colorbar(sc,ax=ax,label='envelope width reduction (%)')
        fig.suptitle('Conditional precision planning: J, upper share .50, selected tolerance .02 vs .10')
        fig.savefig(out/'monitoring_design.png',dpi=160);plt.close(fig)
    np.savez_compressed(out/f'design_{key}.npz',**out_arrays)
    ms[key]=s
    print('MAP_DESIGN_DONE',key,flush=True)
pd.concat(frames,ignore_index=True).to_csv(out/'primary_design.csv.gz',index=False)
for k in ['mass_closure','box_violation','support_feasibility','nested_width_violation','observed_containment_violation','replay_old_fd','replay_e6_width','lp_error','centroid_derivative_sum','complement_inverse_error']:
    assert audit[k]<1e-8,(k,audit[k])
assert audit['selected_duplicates']==audit['selected_unsupported']==0 and audit['lp_checks']>=100
summary={'status':'conditional_information_design_not_field_cost_or_calibrated_interval','upstream_gate':fit['gate'],
         'cells':N,'parents':M,'panel_summary':ps,'external_primary':ext,'map_summary':ms,
         'stable_eps_0.1_k3_wins_over_U':{p:int(v.sum()) for p,v in stable.items()},
         'stable_eps_0.1_k3_wins_over_X':{p:int(v.sum()) for p,v in stableX.items()},
         'audit':audit}
(out/'result.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
print('JDF29_DESIGN_MAP '+json.dumps({k:v for k,v in summary.items() if k not in ['panel_summary','external_primary']},allow_nan=False),flush=True)
