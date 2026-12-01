"""Fixed 13-taxon mapped exposure to monitored-label slope diagnostic."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import solve

CONTRACT='f036421bc3f056ad91463e3daae2e55999d5e620'
PIN={
'v55b-regional-exposure.zip':'f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b',
'batamp-stage-b-cross-scale.zip':'2b1f48d279a1135d0ff69641fc8866a9db6c522488b59607e260a8715ff39e2c'}
MEM={'macro_fd_v55b_predictions.csv':'f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf','macro_fd_v55b_phylo.npz':'d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69'}
BLOBS={'point.csv':'5ba9e12591555f63b2c51b9846884125ed7609a9','source_cov.csv':'2c456de8183370eba3e32e2f64630788e72af263','spatial_cov.csv':'043375f2a07880c8bd97540b1a32afae07b0669c','source_draws.npz':'0e654a12c01641f67f5fa56ab84da7629d1c0f46','spatial_draws.npz':'b497e6ebbcd7869af253c12e3e1dd677e6feb1e5','support.json':'7e7ade17764e7fe83e7d406e776046dea931265d'}

def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def norm(s):return str(s).strip().lower().replace(' ','_')
def weights(g):
    _,inv,n=np.unique(g,return_inverse=True,return_counts=True)
    return 1/(len(n)*n[inv])
def wls_coeff(x,Y,w):
    X=np.c_[np.ones(len(x)),x]
    return solve(X.T@(w[:,None]*X),X.T@(w[:,None]*Y),assume_a='pos')
def kernels_predict(K,Kt,w):
    # Linear prediction operator from training outcomes to test outcomes.
    Q=K+np.diag(.1/w);H=np.ones((len(w),1));Ht=np.ones((len(Kt),1))
    A=solve(Q,H,assume_a='pos');Qi=solve(Q,np.eye(len(w)),assume_a='pos');B=solve(H.T@A,H.T@Qi,assume_a='pos');U=Qi-A@B
    L=Ht@B+Kt@U
    direct=np.c_[Kt,Ht]@solve(np.block([[Q,H],[H.T,np.zeros((1,1))]]),np.r_[np.eye(len(w)),np.zeros((1,len(w)))])
    assert np.allclose(L,direct,atol=1e-10) and np.allclose(L.sum(1),1,atol=1e-10)
    return L

def operators(x,K,g):
    n=len(x);out={m:np.zeros((n,n)) for m in ('N','B','P','linear')}
    for k in sorted(set(g)):
        tr=np.flatnonzero(g!=k);te=np.flatnonzero(g==k);w=weights(g[tr]);assert not set(g[tr])&set(g[te])
        mu=w@x[tr];sd=np.sqrt(w@(x[tr]-mu)**2);assert sd>1e-12
        a=(x[tr]-mu)/sd;b=(x[te]-mu)/sd
        kb=K[np.ix_(tr,tr)];kt=K[np.ix_(te,tr)]
        out['N'][np.ix_(te,tr)]=w[None,:]
        out['B'][np.ix_(te,tr)]=kernels_predict(kb,kt,w)
        out['P'][np.ix_(te,tr)]=kernels_predict(kb+np.outer(a,a),kt+np.outer(b,a),w)
        out['linear'][np.ix_(te,tr)]=np.c_[np.ones(len(te)),b]@wls_coeff(a,np.eye(len(tr)),w)
    assert all(np.allclose(L.sum(1),1,atol=1e-10) for L in out.values())
    return out

def eval_all(Y,ops,g):
    w=weights(g);errors={k:(Y-L@Y)**2 for k,L in ops.items()}
    mse={k:w@v for k,v in errors.items()};assert np.all(mse['B']>0) and np.all(mse['N']>0)
    return {'mse':mse,'gain_P_B':100*(1-mse['P']/mse['B']),'gain_P_N':100*(1-mse['P']/mse['N']),'errors':errors}

def weighted_slope(x,Y,g):
    w=weights(g);coef=wls_coeff(x,Y,w);return coef[1]*.1

def main():
    a=argparse.ArgumentParser();a.add_argument('--input-dir',type=Path,required=True);a.add_argument('--out',type=Path,required=True);args=a.parse_args();p=args.input_dir
    def archive(n):
        b=(p/n).read_bytes();assert sha(b)==PIN[n];z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;return z
    with archive('v55b-regional-exposure.zip') as z:
        raw={n:z.read(n) for n in MEM};assert all(sha(b)==MEM[n] for n,b in raw.items())
    d=pd.read_csv(io.BytesIO(raw['macro_fd_v55b_predictions.csv'])).query("design=='primary24' and cohort=='full' and region=='North_America'").copy();assert len(d)==31 and d.species.is_unique
    with np.load(io.BytesIO(raw['macro_fd_v55b_phylo.npz']),allow_pickle=False) as z:Kfull=pd.DataFrame(z['cov'],index=z['names'],columns=z['names'])
    with archive('batamp-stage-b-cross-scale.zip') as z:
        raw={n:z.read(n) for n in BLOBS};assert all(blob(b)==BLOBS[n] for n,b in raw.items())
    point=pd.read_csv(io.BytesIO(raw['point.csv']));assert len(point)==19 and point.species.is_unique
    names0=point.species.tolist();point.species=point.species.map(norm)
    support=json.loads(raw['support.json']);assert support['retained']['species']==19 and support['retained']['pairs']==7635 and support['native_axis']=='relative lower-half PAVD fraction, raw change 0.1'
    d=d.merge(point[['species','slope']],on='species',validate='one_to_one').sort_values('species').reset_index(drop=True)
    assert len(d)==13 and d.genus.nunique()==7 and d.genus.eq('myotis').sum()==7
    names=d.species.tolist();g=d.genus.to_numpy();x=d.bottom_half_PAVD.to_numpy(float);y=d.slope.to_numpy(float);K=Kfull.loc[names,names].to_numpy()
    assert np.isfinite(x).all() and np.isfinite(y).all() and np.allclose(np.diag(K),1) and np.linalg.eigvalsh(K).min()>0
    op=operators(x,K,g);r=eval_all(y,op,g);r_shift=eval_all(y+5,op,g);assert all(np.isclose(r['mse'][k],r_shift['mse'][k],atol=1e-10) for k in op)
    w=weights(g);corr=(w@((x-w@x)*(y-w@y)))/np.sqrt((w@(x-w@x)**2)*(w@(y-w@y)**2))
    by={}
    for k in sorted(set(g)):
        q=g==k;m={j:float(v[q].mean()) for j,v in r['errors'].items()};by[k]={'n':int(q.sum()),'mse':m,'gain_P_B':100*(1-m['P']/m['B'])}
    loo={}
    for k in sorted(set(g)):
        q=g!=k;rr=eval_all(y[q],operators(x[q],K[np.ix_(q,q)],g[q]),g[q]);loo[k]=float(rr['gain_P_B'])
    boot={}
    for kind,n in [('spatial',978),('source',971)]:
        with np.load(io.BytesIO(raw[kind+'_draws.npz']),allow_pickle=False) as z:
            assert z['species'].tolist()==names0;draws=z['draws']
        assert draws.shape==(n,19) and np.isfinite(draws).all() and support[kind]['connected_draws']==support[kind]['converged']==n
        c=pd.read_csv(io.BytesIO(raw[kind+'_cov.csv']),index_col=0);assert c.index.tolist()==c.columns.tolist()==names0
        delta=float(np.max(np.abs(c.to_numpy()-np.cov(draws,rowvar=False,ddof=1))));assert delta<1e-10
        ix=[point.species.tolist().index(s) for s in names];Y=draws[:,ix].T
        rr=eval_all(Y,op,g);sl=weighted_slope(x,Y,g)
        boot[kind]={'n':n,'covariance_replay_max_abs':delta,'gain_P_B_q025_50_975':np.quantile(rr['gain_P_B'],[.025,.5,.975]).tolist(),'weighted_slope_q025_50_975':np.quantile(sl,[.025,.5,.975]).tolist(),'fraction_positive_gain':float(np.mean(rr['gain_P_B']>0))}
    slope=float(weighted_slope(x,y[:,None],g)[0]);gates={'P_B_ge5':bool(r['gain_P_B']>=5),'both_conditional_lower_positive':all(v['gain_P_B_q025_50_975'][0]>0 for v in boot.values()),'P_beats_N':bool(r['gain_P_N']>0),'five_genera_positive':sum(v['gain_P_B']>0 for v in by.values())>=5,'all_delete_genus_positive':all(v>0 for v in loo.values()),'weighted_slope_positive':slope>0}
    out={'status':'COMPLETE','contract':CONTRACT,'scope':'Retrospective cross-scale diagnostic; mapped forest exposure and relative recorded-label slope, not occupancy or actual flight height','source_zip_sha256':PIN,'v55_members':MEM,'batamp_blobs':BLOBS,'support':{'species':len(d),'genera':len(set(g)),'myotis':7,'v55_na_species':31,'batamp_species':19},'point':{'mse':{k:float(v) for k,v in r['mse'].items()},'gain_P_B':float(r['gain_P_B']),'gain_P_N':float(r['gain_P_N']),'weighted_slope_per_0p1':slope,'weighted_correlation':float(corr),'positive_genera':sum(v['gain_P_B']>0 for v in by.values()),'genus_scores':by,'delete_one_genus_gains':loo},'conditional_bootstrap':boot,'gates':gates,'pass':all(gates.values()),'predictions':[{'species':s,'genus':str(g[i]),'mapped_PAVD_delta':float(x[i]),'monitored_slope':float(y[i]),**{k:float((L@y)[i]) for k,L in op.items()}} for i,s in enumerate(names)]}
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in out.items() if k in ('support','point','conditional_bootstrap','gates','pass')},indent=2))
if __name__=='__main__':main()
