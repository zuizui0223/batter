"""Scenario-weighted vertical functional diversity, not calibrated occupancy.
Input CSVs: profiles(cell,species,layer,q,a), traits(species,AR,WL,mass).
q is within-species probability mass over a complete common layer grid; a is
nonnegative horizontal scenario mass (constant across that species' layers).
All layers must be present, including zero-mass entries. One scenario per run.
Traits must be a frozen complete positive physical-trait roster; global log-z
scales are computed once from this roster, not cellwise. Distances are Euclidean.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist


def fd(q, a, d, t):
    q, a, d, t = map(lambda v: np.asarray(v, dtype=float), (q,a,d,t))
    n, h = q.shape
    if a.shape != (n,) or d.shape != (n,n) or t.shape[0] != n:
        raise ValueError('incompatible dimensions')
    if not all(np.isfinite(v).all() for v in (q,a,d,t)):
        raise ValueError('nonfinite input')
    if (q < 0).any() or (a < 0).any() or (d < 0).any() or a.sum() <= 0:
        raise ValueError('invalid mass or distance')
    if not np.allclose(q.sum(axis=1),1,atol=1e-7,rtol=0):
        raise ValueError('q rows must sum to one')
    if not np.allclose(d,d.T) or not np.allclose(np.diag(d),0):
        raise ValueError('invalid distance matrix')
    q = q / q.sum(axis=1,keepdims=True)
    a = a / a.sum()
    joint = a[:,None] * q
    w = joint.sum(axis=0)
    p = np.divide(joint,w[None,:],out=np.zeros_like(joint),where=w[None,:]>0)
    k = p.T @ d @ p
    within = np.diag(k).copy()
    gamma = float(a @ d @ a)
    alpha = float(w @ within)
    beta = gamma-alpha
    cross = k - (within[:,None]+within[None,:])/2
    active = w>0
    reconstructed = float(w @ cross @ w)
    if abs(beta-reconstructed)>1e-9 or beta < -1e-9 or (cross[np.ix_(active,active)] < -1e-9).any():
        raise ValueError('decomposition failed; use Euclidean trait distance')
    cwm = p.T @ t
    effective = np.divide(1,(p*p).sum(axis=0),out=np.full(h,np.nan),where=active)
    within[~active] = np.nan
    cwm[~active] = np.nan
    cross[~active,:] = np.nan; cross[:,~active] = np.nan
    return dict(gamma=gamma,alpha=alpha,beta=max(0.,beta),beta_fraction=max(0.,beta)/gamma if gamma>1e-12 else np.nan,
                w=w,within=within,cwm=cwm,effective=effective,cross=cross)


def run(profiles, traits, out):
    t = pd.read_csv(traits, dtype={'species':str}).set_index('species')
    cols = ['AR','WL','mass']
    if not t.index.is_unique or t.index.isna().any(): raise ValueError('trait species not unique')
    x = t[cols].to_numpy(float)
    if not np.isfinite(x).all() or (x<=0).any(): raise ValueError('nonpositive or incomplete trait roster')
    x = np.log(x); sd=x.std(axis=0)
    if (sd<=0).any(): raise ValueError('constant trait axis')
    z=(x-x.mean(axis=0))/sd; t_z=pd.DataFrame(z,index=t.index,columns=cols)
    p=pd.read_csv(profiles,dtype={'cell':str,'species':str,'layer':str})
    if p[['cell','species','layer']].isna().any().any() or p.duplicated(['cell','species','layer']).any(): raise ValueError('missing or duplicate keys')
    if not set(p.species).issubset(t.index): raise ValueError('species missing from frozen trait roster')
    if not np.isfinite(p[['q','a']].to_numpy(float)).all() or (p[['q','a']]<0).any().any(): raise ValueError('invalid masses')
    layers=sorted(p.layer.unique()); summary=[]; height=[]; pairs=[]
    for cell,g in p.groupby('cell',sort=True):
        q=g.pivot(index='species',columns='layer',values='q').reindex(columns=layers)
        a=g.pivot(index='species',columns='layer',values='a').reindex(index=q.index,columns=layers)
        av=a.to_numpy(float)
        if not np.isfinite(av).all() or not np.allclose(av,av[:,[0]],atol=1e-12,rtol=0): raise ValueError(f'{cell}: incomplete layers or inconsistent a')
        active=av[:,0]>0
        qv=q.to_numpy(float)[active]; av=av[active,0]; tv=t_z.loc[q.index[active]].to_numpy(float)
        if not len(av): raise ValueError(f'{cell}: zero total weight')
        d=cdist(tv,tv); res=fd(qv,av,d,tv)
        null=fd(np.full_like(qv,1/len(layers)),av,d,tv)
        if null['beta']>1e-9 or abs(null['gamma']-res['gamma'])>1e-9: raise ValueError('uniform profile control failed')
        summary.append(dict(cell=cell,n_species=len(av),**{k:res[k] for k in ['gamma','alpha','beta','beta_fraction']},uniform_beta=null['beta']))
        for j,l in enumerate(layers):
            height.append(dict(cell=cell,layer=l,mass=res['w'][j],rao_q=res['within'][j],effective_species=res['effective'][j],**{'CWM_logz_'+col:res['cwm'][j,i] for i,col in enumerate(cols)}))
            for k in range(j+1,len(layers)):
                pairs.append(dict(cell=cell,layer_a=l,layer_b=layers[k],functional_separation=res['cross'][j,k]))
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(summary).to_csv(out/'cells.csv',index=False)
    pd.DataFrame(height).to_csv(out/'layers.csv',index=False)
    pd.DataFrame(pairs,columns=['cell','layer_a','layer_b','functional_separation']).to_csv(out/'layer_pairs.csv',index=False)
    pd.DataFrame({'trait':cols,'log_mean':x.mean(axis=0),'log_sd':sd}).to_csv(out/'trait_scaling.csv',index=False)


def self_test():
    t=np.array([[0.],[1.]]);d=cdist(t,t);a=np.ones(2)
    u=fd(np.ones((2,2))/2,a,d,t)
    s=fd(np.eye(2),a,d,t)
    assert np.isclose(u['gamma'],.5) and np.isclose(u['alpha'],.5) and u['beta']<1e-12
    assert np.isclose(s['gamma'],.5) and np.isclose(s['alpha'],0) and np.isclose(s['beta'],.5)
    same=fd(np.eye(2),a,np.zeros((2,2)),np.zeros((2,1)))
    assert same['beta']==0 and np.isnan(same['beta_fraction'])
    empty=fd(np.array([[1.,0.],[1.,0.]]),a,d,t)
    assert np.isnan(empty['within'][1]) and np.isclose(empty['beta'],0)
    rng=np.random.default_rng(20261204)
    for _ in range(200):
        n,h=8,5; t=rng.normal(size=(n,3));d=cdist(t,t);q=rng.dirichlet(np.ones(h),size=n);a=rng.random(n)
        r=fd(q,a,d,t); p=rng.permutation(n); v=fd(q[p],a[p],d[np.ix_(p,p)],t[p]);
        assert all(np.isclose(r[k],v[k]) for k in ['gamma','alpha','beta'])
        # independent direct sum
        aa=a/a.sum();joint=aa[:,None]*q; w=joint.sum(axis=0)
        alpha=sum(sum(joint[i,k]*joint[j,k]*d[i,j]/w[k] for i in range(n) for j in range(n)) for k in range(h))
        gamma=sum(aa[i]*aa[j]*d[i,j] for i in range(n) for j in range(n))
        assert np.isclose(alpha,r['alpha']) and np.isclose(gamma,r['gamma'])
    print('PASS: 4 analytic cases + 200 randomized decomposition and invariance checks')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--profiles');ap.add_argument('--traits');ap.add_argument('--out');ap.add_argument('--self-test',action='store_true');args=ap.parse_args()
    if args.self_test: self_test()
    else:
        if not all([args.profiles,args.traits,args.out]): ap.error('profiles, traits, out required')
        run(args.profiles,args.traits,args.out)
