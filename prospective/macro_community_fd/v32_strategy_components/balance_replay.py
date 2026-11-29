"""Verify scores from coarse community maps, and separate the two leading categories into sum and difference."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist

def block_weights(block):
    _, row, size=np.unique(block,return_inverse=True,return_counts=True)
    return 1/(len(size)*size[row])

def project(x):
    sorted_value=np.sort(x,axis=1)[:,::-1]
    thresholds=(sorted_value.cumsum(1)-1)/np.arange(1,1+x.shape[1])
    end=np.sum(sorted_value>thresholds,axis=1)-1
    return np.maximum(x-thresholds[np.arange(len(x)),end,None],0)

def predict_analog(climate,composition,region,block,target):
    donors=(~target) & ~np.isin(block,block[target])
    groups=[np.flatnonzero(donors & (region==r)) for r in np.unique(region[donors])]
    q=np.zeros_like(composition[target])
    mu=np.mean([block_weights(block[g])@climate[g] for g in groups],axis=0)
    sd=np.sqrt(np.mean([block_weights(block[g])@(climate[g]-mu)**2 for g in groups],axis=0))
    x=(climate-mu)/np.where(sd>1e-12,sd,1)
    for g in groups:
        ds=cdist(x[target],x[g],"sqeuclidean")
        near=np.argsort(ds,axis=1,kind="stable")[:,:64]
        d2=np.take_along_axis(ds,near,axis=1)
        ids=g[near]; w=np.exp(-d2/(2*np.maximum(d2[:,-1:],1e-12)))
        for row,bs in enumerate(block[ids]):
            _,inverse,count=np.unique(bs,return_inverse=True,return_counts=True)
            w[row]/=count[inverse]
        w/=w.sum(axis=1,keepdims=True)
        q+=np.einsum("ij,ijk->ik",w,composition[ids])/len(groups)
    return q

def run(file,archives,tag):
    inp=np.load(file); rc,reg,X,Y,scale=[inp[k] for k in ("rc","reg","X","Y_raw","scale")]
    labels=inp["labels"].tolist(); ix=labels.index("dphy_invertebrate_A"); iy=labels.index("dphy_plant_Ar")
    result={}
    for grain,old in archives.items():
        blockrc=rc//int(grain)
        block=np.unique(blockrc,axis=0,return_inverse=True)[1]
        mats=[]
        for name in np.unique(reg):
            tar=reg==name
            b=block[tar]
            keys=sorted(set(map(tuple,blockrc[tar])),key=lambda k:hashlib.sha256(repr(k).encode()).hexdigest())
            fold_bykey={k:i%5 for i,k in enumerate(keys)}
            fold=np.asarray([fold_bykey[tuple(row)] for row in blockrc[tar]])
            C=predict_analog(X,Y,reg,block,tar)
            T=np.zeros_like(C); A=np.zeros_like(C)
            for test in range(5):
                cal=fold==(test+1)%5
                te=fold==test
                wc=block_weights(b[cal])
                T[te]=wc@Y[tar][cal]
                A[te]=project(C[te]+T[te]-wc@C[cal])
            errors=np.array([(Y[tar]-T)/scale,(Y[tar]-A)/scale])
            s=np.einsum("i,mij,mik->mjk",block_weights(b),errors,errors)
            assert np.allclose(np.diagonal(s,axis1=1,axis2=2),np.array(old["T_A_by_region"][name])[:,:12],atol=1e-10,rtol=0)
            mats.append(s)
        s=np.mean(mats,axis=0)
        u=np.zeros(12);u[ix]=1/np.sqrt(2);u[iy]=-u[ix]
        v=np.abs(u)
        score=lambda axis:np.einsum('i,mij,j->m',axis,s,axis)
        D=score(u); S=score(v)
        L=np.trace(s,axis1=1,axis2=2)
        d0,d1=D; n=L[0]-L[1]
        rest=np.array([j for j in range(12) if j not in (ix,iy)])
        diag=np.diagonal(s,axis1=1,axis2=2)
        toth,aoth=diag[:,rest].sum(axis=1)
        result[grain]={"difference_T_A":D.tolist(),"sum_T_A":S.tolist(),
                       "difference_contribution_to_net_gain":float((d0-d1)/n),
                       "sum_contribution_to_net_gain":float((S[0]-S[1])/n),
                       "difference_share_of_baseline_error":float(d0/L[0]),
                       "difference_error_reduction":float(1-d1/d0),
                       "remaining_ten_relative_error_reduction":float(1-aoth/toth)}
    return result

if __name__=="__main__":
    pars=argparse.ArgumentParser();pars.add_argument("directory",type=Path);p=pars.parse_args().directory
    a=json.loads((p/"component_scores.json").read_text())
    result={cohort:run(p/(cohort+"_cells.npz"),rec["grains"],cohort) for cohort,rec in a["cohorts"].items()}
    (p/"two_category_contrast.json").write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result,indent=2))
