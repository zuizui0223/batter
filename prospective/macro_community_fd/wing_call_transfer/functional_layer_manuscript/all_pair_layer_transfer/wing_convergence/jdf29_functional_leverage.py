"""JDF29-E6: fixed-share conditional allocation sensitivity; no model fitting."""
from pathlib import Path
import sys,json,hashlib,zipfile,math,itertools
import numpy as np
import pandas as pd
from scipy.special import expit,logit
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
archive=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def gitsha(p):
    b=Path(p).read_bytes()
    return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
pins={'JDF29_RESULT_20261205.json':'b55265000636c27c0385b86e3c3805ff57fc660c',
      'JDF29_FD_ERROR_DONOR_20261205.json':'95e393645d67c1deb226c4e28de0ed1904e97ed0',
      'JDF29_FD_ERROR_EXTERNAL_20261205.json':'b2f9d40b57cf042a6579db3934657faf8997d1b3',
      'JDF29_MAP_RESULT_20261205.json':'41c8e8c5e89fb460b592bed7b88e46fc5fa62ddf'}
for f,s in pins.items():assert gitsha(HERE/f)==s
assert sha(archive)=='78896221559adf436113d6ccf9484eaf1e19e4b9c44ffb6b0b46b2ae052b92e4'
fit=json.loads((HERE/'JDF29_RESULT_20261205.json').read_text())
donor=json.loads((HERE/'JDF29_FD_ERROR_DONOR_20261205.json').read_text())['donor']
external=json.loads((HERE/'JDF29_FD_ERROR_EXTERNAL_20261205.json').read_text())['external']
names=fit['full']['species'];assert len(names)==29 and names==sorted(names)
Z=np.array([fit['full']['scaled'][s] for s in names])
traits={'skeletal':Z[:,3:5],'acoustic':Z[:,1:2]}
shares=[.25,.5,.75];epsilons=[.05,.10,.20];models=['J','A']
audit={'allocation_closure':0.,'support_mass_closure':0.,'support_box_violation':0.,
       'baseline_containment_violation':0.,'witness_bound_violation':0.,'replay_fd_error':0.,
       'derivative_error':0.,'centroid_derivative_error':0.,'derivative_sum_error':0.,
       'eligible_observed_bound_violation':0.,'greedy_lp_checks':0,'greedy_lp_error':0.,
       'monotonic_envelope_violation':0.,'witness_points':0,'panel_evaluations':0}
def update(k,x):audit[k]=max(audit[k],float(np.max(np.abs(x))))
def positive_violation(k,x):audit[k]=max(audit[k],float(max(0.,np.max(x))))
def qtl(v):
    v=np.asarray(v,dtype=float);v=v[np.isfinite(v)]
    return np.quantile(v,[0,.1,.5,.9,1]).tolist() if len(v) else None
def rho(a,b):
    return float(spearmanr(a,b).statistic) if len(a)>1 and np.ptp(a)>1e-14 and np.ptp(b)>1e-14 else None
def moments(U,q,w,X):
    U=np.atleast_2d(U);q=np.atleast_2d(q);X=np.asarray(X)
    assert U.shape==q.shape and U.shape[1]==len(X)
    update('allocation_closure',U.sum(1)-1);update('allocation_closure',(U*q).sum(1)-w)
    xc=X[None,:,:]-(U@X)[:,None,:]
    V=(U*np.sum(xc*xc,axis=2)).sum(1)
    assert (V>1e-12).all() and 0<w<1
    k=w*(1-w)*V
    m=np.einsum('ns,nsd->nd',U*q,xc)
    B=np.sum(m*m,axis=1)/k
    return xc,k,m,B
def calibrate(U,e,w):
    U,e=np.broadcast_arrays(np.atleast_2d(U),np.atleast_2d(e))
    lo=logit(w)-e.max(1)-1.;hi=logit(w)-e.min(1)+1.
    for _ in range(60):
        mid=(lo+hi)/2
        v=(U*expit(e+mid[:,None])).sum(1)
        lo=np.where(v<w,mid,lo);hi=np.where(v<w,hi,mid)
    q=expit(e+((lo+hi)/2)[:,None])
    update('allocation_closure',(U*q).sum(1)-w)
    return q
def leverage(U,q,w,X,mom=None):
    xc,k,m,B=mom or moments(U,q,w,X)
    a=U*q*(1-q);S=a.sum(1)
    assert (S>0).all()
    xa=np.einsum('ns,nsd->nd',a,xc)/S[:,None]
    d=a[:,:,None]*(xc-xa[:,None,:])
    update('derivative_sum_error',d.sum(1))
    L=np.linalg.norm(d,axis=2)/np.sqrt(k)[:,None]
    G=2*np.einsum('nd,nsd->ns',m,d)/k[:,None]
    disp=U*np.linalg.norm(xc,axis=2)
    return L,G,disp,d
def directions(d):
    if d==1:return np.array([[1.],[-1.]])
    assert d==2
    phi=np.arange(64)*2*np.pi/64
    return np.column_stack([np.cos(phi),np.sin(phi)])
def greedy(l,h,order):
    # t starts at lower bounds; fill capacities in decreasing directional score order.
    L=l[:,order];cap=(h-l)[:,order];R=-l.sum(1)
    prior=np.cumsum(cap,axis=1)-cap
    g=np.minimum(np.maximum(R[:,None]-prior,0.),cap)
    t=np.empty_like(l);t[:,order]=L+g
    update('support_mass_closure',t.sum(1))
    positive_violation('support_box_violation',np.maximum(l-t,t-h))
    return t
def envelope(U,q,w,X,epsilon,mom=None,lpcheck=False):
    xc,k,m,B=mom or moments(U,q,w,X)
    l=-U*np.minimum(epsilon,q);h=U*np.minimum(epsilon,1-q)
    d=X.shape[1];vv=directions(d)
    smin=np.full(len(U),np.inf);smax=np.full(len(U),-np.inf)
    witness=B.copy()
    for j,v in enumerate(vv):
        proj=X@v;order=np.argsort(-proj,kind='stable')
        t=greedy(l,h,order)
        mm=m+t@X
        ss=mm@v
        smin=np.minimum(smin,ss);smax=np.maximum(smax,ss)
        witness=np.maximum(witness,np.sum(mm*mm,axis=1)/k)
        audit['witness_points']+=len(U)
        if lpcheck:
            # Independent scipy LP on the one observed-panel row, including true box and equality.
            from scipy.optimize import linprog
            if j in {0,1,7,23,47,63}:
                lp=linprog(-proj,A_eq=np.ones((1,len(proj))),b_eq=[0.],
                           bounds=list(zip(l[0],h[0])),method='highs')
                assert lp.success
                update('greedy_lp_error',(-lp.fun)-float(t[0]@proj))
                audit['greedy_lp_checks']+=1
    low=np.maximum(0.,-smin)**2/k
    factor=1. if d==1 else np.cos(np.pi/64)
    high=np.minimum(1.,np.maximum(0.,smax/factor)**2/k)
    positive_violation('baseline_containment_violation',np.maximum(low-B,B-high))
    positive_violation('witness_bound_violation',witness-high)
    assert (low<=high+1e-10).all()
    return {'lower':low,'upper':high,'width':high-low,'up':high-B,'down':B-low,
            'witness':witness,'upper_witness_gap':high-witness}
def rank_scores(v,y):
    assert len(v)==len(y)
    top=int(np.argmax(v));target=int(np.argmax(y))
    if y.sum()<1e-20:return {'top_hit':None,'rho':None,'top_abs_share':None}
    return {'top_hit':int(top==target),'rho':rho(v,y),'top_abs_share':float(y[top]/y.sum())}
def panel_one(case,model,domain,kind):
    r=case['models'][model]
    rows=r['rows'];sp=[x['s'] for x in rows];assert sp==sorted(sp) and len(sp)==len(set(sp))
    ix=[names.index(s) for s in sp];X=traits[domain][ix]
    U=np.array([[x['U'] for x in rows]]);q=np.array([[x['q_predicted'] for x in rows]])
    qo=np.array([[x['q_observed'] for x in rows]]);w=r['w']
    eta=np.array([[x['eta'] for x in rows]])
    mom=moments(U,q,w,X);B=float(mom[-1][0]);Bo=float(moments(U,qo,w,X)[-1][0])
    old=r['domains'][domain]
    update('replay_fd_error',[B-old['predicted'],Bo-old['observed']])
    update('replay_fd_error',calibrate(U,eta,w)-q)
    L,G,disp,der=leverage(U,q,w,X,mom);actual=np.abs(old['attribution'])
    val={'abundance':U[0],'trait_displacement':disp[0],'L':L[0],'abs_G':np.abs(G[0])}
    finite=[];step=1e-4
    for i in range(len(rows)):
        e=eta.copy();e[0,i]+=step;plus=moments(U,calibrate(U,e,w),w,X)
        e=eta.copy();e[0,i]-=step;minus=moments(U,calibrate(U,e,w),w,X)
        update('derivative_error',(plus[-1]-minus[-1])/(2*step)-G[0,i])
        update('centroid_derivative_error',(plus[-2]-minus[-2])/(2*step)-der[0,i])
        e=eta.copy();e[0,i]+=1;Bp=float(moments(U,calibrate(U,e,w),w,X)[-1][0])
        e=eta.copy();e[0,i]-=1;Bm=float(moments(U,calibrate(U,e,w),w,X)[-1][0])
        finite.append(max(abs(Bp-B),abs(Bm-B)))
    val['finite_logit_1']=np.array(finite)
    mx=float(np.max(abs(q-qo)));actual_covered=[]
    bounds={};last=None
    for ep in epsilons:
        v=envelope(U,q,w,X,ep,mom,lpcheck=True)
        lo,hi=float(v['lower'][0]),float(v['upper'][0]);inc=lo-1e-10<=Bo<=hi+1e-10
        eligible=mx<=ep+1e-10
        if eligible and not inc:positive_violation('eligible_observed_bound_violation',[lo-Bo,Bo-hi])
        if last:
            positive_violation('monotonic_envelope_violation',[lo-last[0],last[1]-hi])
        last=lo,hi
        bounds[str(ep)]={k:float(x[0]) for k,x in v.items()}
        bounds[str(ep)].update(includes_observed=bool(inc),actual_allocation_within_box=bool(eligible))
        if inc:actual_covered.append(ep)
    rankings={k:rank_scores(v,actual) for k,v in val.items()}
    top={k:sp[int(np.argmax(v))] for k,v in val.items()}
    audit['panel_evaluations']+=1
    return {'kind':kind,'scenario':case.get('scenario','external'),'forest':case['forest'],
            'condition':case.get('condition','pooled'),'cutoff':case.get('cutoff'),
            'recapture':case.get('recapture'),'exclude':case.get('exclude'),
            'model':model,'domain':domain,'species':sp,'n':len(sp),'N':r['N'],'w':w,'observed':Bo,'predicted':B,
            'max_abs_allocation_error':mx,'min_grid_epsilon_covering_FD':min(actual_covered) if actual_covered else None,
            'bounds':bounds,'rankings':rankings,'top_species':top,
            'actual_top_species':sp[int(np.argmax(actual))],'observed_attribution':list(old['attribution']),
            'species_metrics':{k:v.tolist() for k,v in val.items()}}
panels=[]
for kind,source in [('donor',donor),('external',external)]:
    for case in source:
        if not case.get('models',{}).get('J'):continue
        for model in models:
            for domain in traits:panels.append(panel_one(case,model,domain,kind))
def grouped_summary(rows):
    if not rows:return {'contexts':0,'forests':0}
    ans={'contexts':len(rows),'forests':len({r['forest'] for r in rows}),'max_abs_allocation_error':qtl([r['max_abs_allocation_error'] for r in rows]),'ranks':{},'bounds':{}}
    def forestmean(v):
        by={}
        for r,x in zip(rows,v):
            if x is not None:by.setdefault(r['forest'],[]).append(x)
        return float(np.mean([np.mean(a) for a in by.values()])) if by else None
    for key in rows[0]['rankings']:
        v=[r['rankings'][key] for r in rows]
        ans['ranks'][key]={'hit':sum(x['top_hit']==1 for x in v),'n':sum(x['top_hit'] is not None for x in v),
                           'forest_equal_mean_rho':forestmean([x['rho'] for x in v]),
                           'forest_equal_top_attribution_share':forestmean([x['top_abs_share'] for x in v])}
    for ep in epsilons:
        x=[r['bounds'][str(ep)] for r in rows]
        ans['bounds'][str(ep)]={'observed_FD_inside':sum(a['includes_observed'] for a in x),
                                'actual_allocation_inside':sum(a['actual_allocation_within_box'] for a in x),
                                'both_inside':sum(a['includes_observed'] and a['actual_allocation_within_box'] for a in x),
                                'forest_equal_width_pp':100*forestmean([a['width'] for a in x])}
    return ans
ps={}
for sc in ['primary','count10','voucher2']:
    for model in models:
        for domain in traits:
            rows=[r for r in panels if r['kind']=='donor' and r['scenario']==sc and r['n']>=5 and r['model']==model and r['domain']==domain]
            ps[f'{sc}_{model}_{domain}']=grouped_summary(rows)
ex=[r for r in panels if r['kind']=='external' and r['forest']=='Guaribas' and r['cutoff']==5 and not r['exclude']]
(out/'panels.json').write_text(json.dumps({'panels':panels,'summary':ps},indent=2,allow_nan=False))
# Print only the primary and fixed sensitivities, before the larger mapping calculation.
print('JDF29_LEVERAGE_PANEL '+json.dumps({'audit':audit,'summary':ps,'external_primary':ex},allow_nan=False),flush=True)

# Archived scenario atlas. Never infer map data from observed field pool weights.
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    mem={Path(x).name:x for x in z.namelist() if not x.endswith('/')}
    assert len(mem)==sum(not x.endswith('/') for x in z.namelist())
    cells=pd.read_csv(z.open(mem['cells.csv.gz']),compression='gzip')
    saved={w:dict(np.load(z.open(mem[f'allocations_{w}.npz']))) for w in shares}
assert len(cells)==17007 and not cells.duplicated(['row','col']).any()
U=saved[.5]['horizontal'];N=len(cells);assert U.shape==(17007,29)
assert np.isfinite(U).all() and (U>=0).all() and (U>0).any(0).sum()==28
parents,inv,cnt=np.unique(cells[['parent_row','parent_col']].values,axis=0,return_inverse=True,return_counts=True)
M=len(parents);assert M==481
first=np.array([np.flatnonzero(inv==j)[0] for j in range(M)])
assert np.max(abs(U-U[first][inv]))<1e-12
for w,s in saved.items():
    assert s['names'].tolist()==names and np.array_equal(s['row'],cells.row) and np.array_equal(s['col'],cells.col)
    assert np.array_equal(s['horizontal'],U)
    for model in models:assert np.isfinite(s[model]).all() and (s[model]>=0).all() and (s[model]<=1).all()
def parentmean(x):return np.bincount(inv,weights=x,minlength=M)/cnt
def weighted_mean(x):return float(parentmean(x).mean())
def top_set(x):return set(np.flatnonzero(x>=np.quantile(x,.8)).tolist())
def jacc(a,b):return len(a&b)/len(a|b) if a|b else None
def hist(i):
    n=np.bincount(i,minlength=len(names))
    return {s:int(a) for s,a in sorted(zip(names,n),key=lambda x:(-x[1],x[0])) if a}
maprows=[];maps={};jointmaps={}
for w in shares:
    for model in models:
        q=saved[w][model];domtop=np.argmax(U,axis=1)
        dd={}
        for domain,X in traits.items():
            mom=moments(U,q,w,X);B=mom[-1]
            old=cells[f'{domain}_{model}_{w}_beta_pct'].values/100
            update('replay_fd_error',B-old)
            L,G,disp,_=leverage(U,q,w,X,mom)
            topL=np.argmax(L,axis=1);topG=np.argmax(abs(G),axis=1)
            maxL=L.max(1);maxG=abs(G).max(1)
            assert (L.sum(1)>0).all()
            conc=maxL/L.sum(1)
            frame=cells[['row','col','parent_row','parent_col']].copy()
            frame['model']=model;frame['share']=w;frame['domain']=domain
            frame['baseline_pct']=100*B
            frame['top_L']=np.array(names)[topL];frame['top_G']=np.array(names)[topG];frame['dominant']=np.array(names)[domtop]
            frame['max_L']=maxL;frame['max_abs_G']=maxG;frame['L_concentration']=conc
            ms={'baseline_pct':qtl(100*B),'max_L':qtl(maxL),'concentration':qtl(conc),
                'top_L_species_counts':hist(topL),'top_G_species_counts':hist(topG),
                'top_L_not_dominant_native':int((topL!=domtop).sum()),
                'top_L_not_dominant_parent_equal_fraction':weighted_mean((topL!=domtop).astype(float)),
                'top_G_not_dominant_native':int((topG!=domtop).sum()),
                'top_L_G_same_native':int((topL==topG).sum()),'tolerances':{}}
            last=None
            for ep in epsilons:
                print('MAP',w,model,domain,ep,flush=True)
                E=envelope(U,q,w,X,ep,mom)
                if last:
                    positive_violation('monotonic_envelope_violation',E['lower']-last['lower'])
                    positive_violation('monotonic_envelope_violation',last['upper']-E['upper'])
                last=E
                ms['tolerances'][str(ep)]={**{k+'_pct_quantile':qtl(100*x) for k,x in E.items()},
                                          'parent_equal_mean_width_pp':100*weighted_mean(E['width']),
                                          'parent_mean_width_pp_quantile':qtl(100*parentmean(E['width'])),
                                          'zero_allowed_cells':int((E['lower']<1e-12).sum())}
                for k,x in E.items():frame[f'{k}_{ep}_pct']=100*x
                dd.setdefault(ep,{})[domain]={'width':E['width'],'L':topL}
            maps[f'{w}_{model}_{domain}']=ms;maprows.append(frame)
        for ep,v in dd.items():
            x,y=v['skeletal']['width'],v['acoustic']['width'];X,Y=parentmean(x),parentmean(y)
            jointmaps[f'{w}_{model}_{ep}']={'native_width_rho':rho(x,y),'parent_mean_width_rho':rho(X,Y),
                'native_top_quintile_jaccard':jacc(top_set(x),top_set(y)),
                'parent_top_quintile_jaccard':jacc(top_set(X),top_set(Y)),
                'same_top_L_species_cells':int((v['skeletal']['L']==v['acoustic']['L']).sum())}
mapsdf=pd.concat(maprows,ignore_index=True)
mapsdf.to_csv(out/'cell_sensitivity.csv.gz',index=False)
# Geographical panels are a sensitivity visualization, not observed FD.
fig,axs=plt.subplots(2,3,figsize=(12,8),constrained_layout=True)
for i,domain in enumerate(traits):
    s=mapsdf[(mapsdf.model=='J')&(mapsdf.share==.5)&(mapsdf.domain==domain)].reset_index(drop=True)
    assert np.array_equal(s.row,cells.row) and np.array_equal(s.col,cells.col)
    for j,(k,title) in enumerate([('baseline_pct','fitted fraction'),('width_0.1_pct','sensitivity width'),('L_concentration','top leverage concentration')]):
        ax=axs[i,j];sc=ax.scatter(cells.lon,cells.lat,c=s[k],s=2,cmap='viridis',linewidths=0)
        ax.set_title(f'{domain}: {title}');ax.set_aspect('equal');ax.set_xlabel('longitude');ax.set_ylabel('latitude')
        fig.colorbar(sc,ax=ax,label='fraction' if k=='L_concentration' else '% / pp')
fig.suptitle('Conditional allocation sensitivity, J, upper share .50, |allocation error| <= .10')
fig.savefig(out/'sensitivity_map.png',dpi=180);plt.close(fig)
for k in ['allocation_closure','support_mass_closure','support_box_violation','baseline_containment_violation',
          'witness_bound_violation','replay_fd_error','derivative_error','centroid_derivative_error',
          'derivative_sum_error','eligible_observed_bound_violation','greedy_lp_error','monotonic_envelope_violation']:
    assert audit[k]<1e-7,(k,audit[k])
summary={'status':'conditional_sensitivity_only','upstream_gate':fit['gate'],'map_cells':N,'parents':M,'map_rows':len(mapsdf),
         'source_zip_sha256':sha(archive),'panel_summary':ps,'external_primary':ex,
         'map_summary':maps,'cross_domain':jointmaps,'audit':audit}
(out/'result.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
brief={'status':summary['status'],'map_cells':N,'parents':M,'map_rows':len(mapsdf),'audit':audit,
       'map_summary':{k:{'baseline_pct':v['baseline_pct'],'max_L':v['max_L'],'concentration':v['concentration'],
                         'top_L_species_counts':dict(list(v['top_L_species_counts'].items())[:8]),
                         'top_L_not_dominant_native':v['top_L_not_dominant_native'],
                         'top_L_not_dominant_parent_equal_fraction':v['top_L_not_dominant_parent_equal_fraction'],
                         'tolerances':{e:{'width_pct_quantile':x['width_pct_quantile'],'parent_equal_mean_width_pp':x['parent_equal_mean_width_pp'],'upper_witness_gap_pct_quantile':x['upper_witness_gap_pct_quantile'],'zero_allowed_cells':x['zero_allowed_cells']} for e,x in v['tolerances'].items()}} for k,v in maps.items()},
       'cross_domain':jointmaps}
print('JDF29_LEVERAGE_MAP '+json.dumps(brief,allow_nan=False),flush=True)
