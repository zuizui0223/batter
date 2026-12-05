"""JDF29 scenario-only layer FD mapping; no operational SDM update."""
from pathlib import Path
import json,sys,hashlib
import numpy as np
import pandas as pd
from scipy.spatial import Delaunay
from scipy.special import expit
from scipy.stats import spearmanr
from netCDF4 import Dataset
from itertools import combinations

here=Path(__file__).resolve().parent
out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def gitsha(p):
    b=Path(p).read_bytes()
    return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
base=here.parent/'bat_layer_sdm.nc'
env=Path(sys.argv[1])
assert gitsha(base)=='c12bda019154a175907be581927563987136111b'
assert gitsha(env)=='97d0133b82bccb891dcffe4468f83765b949e7d3'
data=json.loads((here/'JDF29_INPUT_20261205.json').read_text())
res=json.loads((here/'JDF29_RESULT_20261205.json').read_text())
models=res['models']
t=pd.DataFrame(data['traits']).set_index('species')
sites=pd.DataFrame(data['sites']).set_index('forest')
rows=pd.DataFrame(data['rows'])
names=list(t.index)
K=np.array([[data['K_triangle'][max(i,j)][min(i,j)] for j in range(len(t))] for i in range(len(t))])
L=np.linalg.cholesky(K)
raw=np.log(np.column_stack([t.FL,t.PF,t.AR,t.LD3/t.FL,t.LD5/t.FL]))
assert np.max(np.abs(L-np.array(res['full']['L'])))<1e-10
h=sites.canopy.values;p=sites.profile.values
hs=(h.mean(),h.std());ps=(p.mean(),p.std())
scaled=(raw-raw.mean(0))/raw.std(0)
assert np.max(np.abs(scaled-np.array([res['full']['scaled'][s] for s in names])))<1e-10
def design(h,p,m):
    h=(h-hs[0])/hs[1];p=(p-ps[0])/ps[1]
    fl,pf,ar,d3,d5=scaled.T
    x=np.column_stack([L,fl,pf,pf*h])
    if m in ('W','A'):x=np.column_stack([x,ar,ar*h])
    if m in ('D','J'):x=np.column_stack([x,d3,d5,d3*h,d5*h])
    if m in ('A','J'):x=np.column_stack([x,pf*p])
    return x
# Refit independently using augmented least squares; same complete panel weights.
ys=[];weights=[];xs={m:[] for m in models}
for f,df in rows.groupby('forest'):
    for c,g in df.groupby('condition'):
        pairs=list(combinations(sorted(g.species),2))
        if not pairs:continue
        yy=np.log((g.set_index('species').high+.5)/(g.set_index('species').low+.5))
        a=np.array([names.index(i) for i,j in pairs]);b=np.array([names.index(j) for i,j in pairs])
        weights.extend([1/(df.condition.nunique()*len(pairs))]*len(pairs))
        ys.extend([yy[i]-yy[j] for i,j in pairs])
        for m in models:
            x=design(sites.loc[f,'canopy'],sites.loc[f,'profile'],m)
            xs[m].extend(x[a]-x[b])
assert len(ys)==550 and abs(sum(weights)-10)<1e-10
coef={};diff={}
for m in models:
    A=np.array(xs[m]);w=np.sqrt(weights)
    b=np.linalg.lstsq(np.vstack([A*w[:,None],np.eye(A.shape[1])]),np.r_[np.array(ys)*w,np.zeros(A.shape[1])],rcond=None)[0]
    diff[m]=float(np.max(abs(b-np.array(res['full']['coef'][m]))))
    assert diff[m]<1e-9
    coef[m]=b

cells=pd.read_csv(env)
assert not cells.duplicated(['row','col']).any()
hull=Delaunay(sites[['canopy','profile']].values)
inside=hull.find_simplex(cells[['canopy','profile']].values,tol=1e-10)>=0
cells=cells.loc[inside].copy().reset_index(drop=True)
with Dataset(base) as ds:
    atlasnames=list(ds['species'][:])
    assert len(set(atlasnames))==len(atlasnames) and set(names)<=set(atlasnames)
    r=cells.parent_row.to_numpy(dtype=int);c=cells.parent_col.to_numpy(dtype=int)
    vals=ds['horizontal_suitability'][:][[atlasnames.index(s) for s in names]]
    assert r.min()>=0 and c.min()>=0 and r.max()<vals.shape[1] and c.max()<vals.shape[2]
    v=np.ma.filled(vals[:,r,c],np.nan).T.astype(float)
    # Verify cell center -> inherited parent and canopy identity, no resampling.
    xx=np.asarray(ds['x'][:]);yy=np.asarray(ds['y'][:])
    assert np.array_equal(np.floor((cells.x-xx[0])/(xx[1]-xx[0])+.5).astype(int),c)
    assert np.array_equal(np.floor((cells.y-yy[0])/(yy[1]-yy[0])+.5).astype(int),r)
    ch=np.ma.filled(ds['woody_canopy_height'][:],np.nan)[r,c]
    assert np.allclose(ch,cells.canopy,rtol=0,atol=1e-5)
valid=np.isfinite(v)&(v>0)
keep=valid.sum(1)>=5
cells=cells.loc[keep].reset_index(drop=True)
v=np.where(valid,v,0)[keep]
assert len(cells)>0
u=v/v.sum(1,keepdims=True)
assert np.max(abs(u.sum(1)-1))<1e-12
# Fixed all-29 trait standardization; all scenarios use identical horizontal weights.
domains={'skeletal':scaled[:,3:5],'acoustic':scaled[:,1:2],'AR':scaled[:,2:3]}
N=len(cells)
eta={}
for m in models:
    base_eta=design(hs[0],ps[0],m)@coef[m]
    h_eta=design(hs[0]+hs[1],ps[0],m)@coef[m]-base_eta
    p_eta=design(hs[0],ps[0]+ps[1],m)@coef[m]-base_eta
    eta[m]=base_eta[None,:]+((cells.canopy.values-hs[0])/hs[1])[:,None]*h_eta[None,:]+((cells.profile.values-ps[0])/ps[1])[:,None]*p_eta[None,:]
    for i in np.linspace(0,N-1,min(N,19),dtype=int):
        assert np.max(abs(eta[m][i]-design(cells.canopy[i],cells.profile[i],m)@coef[m]))<1e-10
eta['Z']=np.zeros_like(eta['P'])
summary={'status':'conditional_scenario_only','primary_model_gate':res['gate'],'n_source_cells':int(len(inside)),'n_hull_cells':int(inside.sum()),'n_cells':N,'n_parents':int(cells[['parent_row','parent_col']].drop_duplicates().shape[0]),'n_mapped_species':int((v>0).any(0).sum()),'unmapped_species':[s for s,k in zip(names,(v>0).any(0)) if not k],'richness_range':[int((v>0).sum(1).min()),int((v>0).sum(1).max())],'full_independent_coef_max_difference':diff,'scenarios':{},'max_closure':0.,'max_variance_identity':0.}
cells['n_species']=(v>0).sum(1)
outrows=[]
for w in [.25,.5,.75]:
    q={}
    for m,e in eta.items():
        lo=np.full(N,-80.);hi=np.full(N,80.)
        for k in range(60):
            mid=(lo+hi)/2
            f=(u*expit(e+mid[:,None])).sum(1)
            lo=np.where(f<w,mid,lo);hi=np.where(f<w,hi,mid)
        q[m]=expit(e+((lo+hi)/2)[:,None])
        summary['max_closure']=max(summary['max_closure'],float(abs((u*q[m]).sum(1)-w).max()))
    for domain,X in domains.items():
        d=X.shape[1]
        def rao(W):
            mu=W@X
            return 2*((W@(X*X)).sum(1)-(mu*mu).sum(1))/d
        gamma=rao(u)
        if not (gamma>1e-12).all():raise ValueError('unsupported zero gamma')
        scores={}
        for m,qq in q.items():
            uu=u*qq/w;ll=u*(1-qq)/(1-w)
            upper=rao(uu);lower=rao(ll)
            beta=2*w*(1-w)*((uu@X-ll@X)**2).sum(1)/d
            summary['max_variance_identity']=max(summary['max_variance_identity'],float(abs(gamma-w*upper-(1-w)*lower-beta).max()))
            b=100*beta/gamma
            scores[m]=b
            # Preserve two components and mean contrast for reconstructing FD.
            for i in range(N):
                outrows.append((int(cells.row[i]),int(cells.col[i]),w,domain,m,float(gamma[i]),float(upper[i]),float(lower[i]),float(b[i]),float(100*(upper[i]-lower[i])/gamma[i])))
        def quant(x):return [float(a) for a in np.quantile(x,[0,.1,.5,.9,1])]
        def hotspot(x):
            x=np.round(x,12);return set(np.flatnonzero(x>=np.quantile(x,.8)).tolist()) if np.ptp(x)>0 else set()
        def compare(a,b):
            x,y=scores[a],scores[b];A,B=hotspot(x),hotspot(y)
            return {'difference_pp_quantiles':quant(y-x),'abs_difference_pp_quantiles':quant(abs(y-x)),'rank_spearman':float(spearmanr(x,y).statistic),'top_quintile_jaccard':len(A&B)/len(A|B) if A|B else None,'hotspot_sizes':[len(A),len(B)],'n_higher':int((y>x+1e-10).sum())}
        summary['scenarios'][str(w)+'_'+domain]={'beta_fraction_percent':{m:quant(b) for m,b in scores.items()},'A_to_J':compare('A','J'),'W_to_D':compare('W','D'),'D_to_J':compare('D','J'),'A_to_W':compare('A','W')}
        for m,b in scores.items():cells[f'{domain}_{m}_{w}_beta_pct']=b
        if domain=='skeletal':cell_d=scores
        if domain=='acoustic':
            summary['scenarios'][str(w)+'_cross_domain']={m:{'rho_skeletal_vs_acoustic':float(spearmanr(cell_d[m],scores[m]).statistic),'median_skeletal_minus_acoustic_pp':float(np.median(cell_d[m]-scores[m]))} for m in models}
    # Save species weights and relative q for exact readback (one row per cell).
    np.savez_compressed(out/f'allocations_{w}.npz',names=np.array(names),row=cells.row.values,col=cells.col.values,horizontal=u,**q)
assert summary['max_closure']<1e-10 and summary['max_variance_identity']<1e-9
pd.DataFrame(outrows,columns=['row','col','share','domain','model','gamma','upper_rao','lower_rao','between_percent','alpha_contrast_percent']).to_csv(out/'fd_long.csv.gz',index=False)
cells.to_csv(out/'cells.csv.gz',index=False)
# Independent pairwise distance verification for fixed evenly spaced cells.
err=0.;checks=0
for w in [.25,.5,.75]:
    with np.load(out/f'allocations_{w}.npz') as a:
        for i in np.linspace(0,N-1,min(N,23),dtype=int):
            uu=a['horizontal'][i]
            for domain,X in domains.items():
                D=((X[:,None,:]-X[None,:,:])**2).mean(2);G=uu@D@uu
                for m in eta:
                    up=uu*a[m][i]/w;down=uu*(1-a[m][i])/(1-w)
                    B=100*(G-w*(up@D@up)-(1-w)*(down@D@down))/G
                    err=max(err,abs(B-cells.loc[i,f'{domain}_{m}_{w}_beta_pct']));checks+=1
summary['pairwise_checks']=checks;summary['pairwise_max_error_pp']=float(err)
assert err<1e-8
(out/'result.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
print('JDF29_MAP_RESULT',json.dumps(summary,allow_nan=False))
