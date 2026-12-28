from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize,minimize_scalar
from scipy.special import expit
from threadpoolctl import threadpool_limits
from protocol_test import Sample,inputs,OUT


def species_effects(g):
    panel,panel_names=pd.factorize(g.d.forest+"@"+g.d.condition,sort=True)
    sp,names=pd.factorize(g.d.species,sort=True)
    n=g.n; y=g.d.high.to_numpy(float);offset=np.log(g.e);size=len(names)
    def objective(theta,final=False):
        fixed=theta[panel]+offset;s2=np.exp(2*theta[-1]);u=np.zeros(size)
        for _ in range(130):
            eta=fixed+u[sp];p=expit(eta);grad=np.bincount(sp,weights=y-n*p)-u/s2
            hess=np.bincount(sp,weights=n*p*(1-p))+1/s2
            if np.abs(grad).max()<1e-8:break
            u+=np.clip(grad/hess,-1,1)
        else:raise RuntimeError("Species modes failed to converge")
        if final:return u
        ll=y@eta-n@np.logaddexp(0,eta)-.5*(u@u)/s2-.5*np.log(hess*s2).sum()
        return -ll
    opt=minimize(objective,np.zeros(len(panel_names)+1),method="L-BFGS-B",
                 bounds=[(-15,15)]*len(panel_names)+[(-5,4)],options={"ftol":1e-12,"maxiter":500})
    if not opt.success:raise RuntimeError(opt.message)
    return list(names),objective(opt.x,True),np.exp(opt.x[-1]),opt.fun


def fit_trait(y,B,length):
    one=np.ones(len(y))
    def loss(k):
        cov=(B*(length**k))@B.T
        L=cho_factor(cov,lower=True)
        ic=cho_solve(L,one);mu=ic@y/ic.sum();r=y-mu
        variance=(r@cho_solve(L,r))/len(y)
        return .5*(len(y)*np.log(variance)+2*np.log(np.diag(L[0])).sum())
    grid=np.linspace(0,3,31);ls=np.array([loss(k) for k in grid]);best=ls.argmin()
    result=minimize_scalar(loss,bounds=(grid[max(best-1,0)],grid[min(30,best+1)]),method="bounded")
    fit=min([(grid[best],ls[best]),(result.x,result.fun),(0,ls[0]),(3,ls[-1])],key=lambda a:a[1])
    return fit[0],ls[0]-fit[1],ls[10]-fit[1]


if __name__=="__main__":
    a=ArgumentParser();a.add_argument("repo",type=Path);args=a.parse_args()
    data,tree,_=inputs(args.repo);paths=np.load(OUT/"tree_paths.npz");out=[]; effects=[]
    with threadpool_limits(limits=2):
        for method,cut in [("capture",5),("capture",10),("acoustic",5)]:
            samp=Sample(data,tree,method,cut)
            names,u,sd,nll=species_effects(samp); ids=[list(tree["names"]).index(s) for s in names]
            effects.extend((method,cut,s,z,sd) for s,z in zip(names,u))
            for j,ident in enumerate(tree["draw_indices"]):
                k,d0,d1=fit_trait(u,paths["edge"+str(j)][ids].astype(float),paths["length"+str(j)])
                out.append((method,cut,int(ident),len(u),sd,k,d0,d1))
    d=pd.DataFrame(out,columns="method cut tree species random_effect_sd kappa loglik_gain_over_0 loglik_gain_over_1".split())
    d.to_csv(OUT/"pagel_kappa.csv",index=False)
    pd.DataFrame(effects,columns="method cut species conditional_mode sd".split()).to_csv(OUT/"species_effects.csv",index=False)
    print(d.groupby(["method","cut"]).kappa.agg(["min","median","max"]))
