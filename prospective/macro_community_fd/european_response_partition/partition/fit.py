"""Finite quadrature for species-level Gaussian working models in contrast space."""

from pathlib import Path
import argparse
import json
import hashlib

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import brentq
from scipy.special import logsumexp, ndtr, ndtri


ROOT = Path(__file__).resolve().parent.parent


def quantiles(values, weights, probabilities=(0.025, 0.50, 0.975)):
    order = np.argsort(values)
    return np.interp(probabilities, np.cumsum(weights[order]), values[order]).tolist()


def nodes(count):
    x, w = np.polynomial.legendre.leggauss(count)
    return (1+x)/2, w/2


def fit(y, S, x, trees, train, test, trait, pool, scale, counts=(42, 22), tau_bound=None):
    n = len(y)
    center = helmert(len(train)) @ np.eye(n)[train]
    yt = center @ y
    xz = (x - x[train].mean()) / x[train].std(ddof=1)
    xt = center @ xz
    st = center @ S @ center.T
    min_eig = np.linalg.eigvalsh(st).min()
    if min_eig <= 0:
        raise ValueError(f"Singular sampling covariance in estimable space: {min_eig}")
    d = np.eye(n)[test] - np.eye(n)[train].mean(axis=0)
    tprob, tw = nodes(counts[0])
    # Direct Gaussian integration on the half-normal scale resolves tail mass even
    # where likelihood dominates the tail of a narrow prior.
    if tau_bound is None:
        tau = scale * ndtri((1+tprob)/2)
    else:
        tau = tau_bound*scale*tprob
        tw = tau_bound*tw*np.sqrt(2/np.pi)*np.exp(-0.5*(tau/scale)**2)
    lams, lw = nodes(counts[1]) if pool else (np.array([0.]), np.array([1.]))
    treelist = trees if pool else [np.eye(n)]
    cb = scale**-2
    grid, logs, means, variances, predictions, traces = [], [], [], [], [], []
    for tree in treelist:
        K = (1-lams[:,None,None])*np.eye(n) + lams[:,None,None]*tree
        Q = center @ K @ center.T
        V = st + tau[None,:,None,None]**2 * Q[:,None,:,:]
        sign, logdet = np.linalg.slogdet(V)
        if np.min(sign) <= 0:
            raise ValueError("Invalid marginal covariance")
        Vi = np.linalg.inv(V)
        invy = Vi @ yt
        invx = Vi @ xt
        xy = invy @ xt
        denom = invx @ xt + cb
        mu = xy / denom if trait else np.zeros_like(xy)
        vb = 1/denom if trait else np.zeros_like(xy)
        logw = -0.5*(logdet + invy @ yt - mu*xy)
        if trait:
            logw -= 0.5*np.log(denom / cb)
        logw += np.log(lw[:,None]*tw[None,:]/len(treelist))
        means.append(mu.ravel())
        variances.append(vb.ravel())
        logs.append(logw.ravel())
        grid.append(np.array(np.broadcast_arrays(lams[:,None],tau[None,:])).reshape(2,-1))
        traces.append(np.full(mu.size,np.trace(center @ tree @ center.T)/len(yt)))
        if len(test):
            residual = invy - invx*mu[:,:,None]
            cross = d @ K @ center.T
            pred = np.einsum("lij,ltj->lti",cross,residual)*tau[None,:,None]**2
            if trait:
                pred += mu[:,:,None]*(d@xz)
            predictions.append(pred.reshape(-1,len(test)))
    logw = np.concatenate(logs)
    w = np.exp(logw - logsumexp(logw))
    if len(test):
        pred = w @ np.concatenate(predictions)
        return pred, d @ y
    mu = np.concatenate(means)
    var = np.concatenate(variances)
    lam, tv = np.hstack(grid)
    ans = {"beta_mean":float(w @ mu), "tau_mean":float(w @ tv),
           "tau_q":quantiles(tv,w), "lambda_mean":float(w @ lam) if pool else None,
           "lambda_q":quantiles(lam,w) if pool else None}
    if trait:
        sd = np.sqrt(var)
        ans["beta_q"] = [float(brentq(lambda v: w@ndtr((v-mu)/sd)-p,
                                     (mu-16*sd).min(),(mu+16*sd).max()))
                         for p in (.025,.5,.975)]
        ans["prob_beta_positive"] = float(w@ndtr(mu/sd))
        # A reproducible mixture sample yields full intervals for the nonlinear shares.
        # A shared draw index carries beta/tau/lambda/tree posterior dependence.
        rng = np.random.default_rng(2026112904)
        idx = rng.choice(len(w),size=250000,p=w)
        beta_draw = rng.normal(mu[idx],sd[idx])
        attributed = np.column_stack([beta_draw**2,
                         tv[idx]**2*lam[idx]*np.concatenate(traces)[idx],
                         tv[idx]**2*(1-lam[idx])])
        shares = attributed / attributed.sum(axis=1,keepdims=True)
        ans["finite_roster_latent_shares"] = {
            name:np.quantile(shares[:,j],[.025,.5,.975]).tolist()
            for j,name in enumerate(["AR","structured_residual","independent_residual"])
        }
        ans["finite_roster_latent_share_means"] = dict(zip(
            ["AR","structured_residual","independent_residual"], shares.mean(axis=0).tolist()))
    return ans


def read_inputs(args):
    point = pd.read_csv(args.point)
    point = point.loc[point.axis.str.lower()=="r50"].copy()
    point["species_key"] = point.species_key.astype(str)
    if len(point)!=14 or point.species.duplicated().any():
        raise ValueError("Expected one R50 row for each of the 14 taxa")
    traits = pd.read_csv(args.traits)
    traits["species_key"] = traits.species_key.astype(str)
    point = point.merge(traits[["species_key","species","AR"]],on=["species_key","species"],
                        validate="one_to_one",how="left")
    if not np.all(np.isfinite(point.AR)) or np.any(point.AR<=0):
        raise ValueError("Missing or invalid exact aspect ratio")
    keys = ["r50:"+k for k in point.species_key]
    cframe = pd.read_csv(args.cov,index_col=0).loc[keys,keys]
    S = cframe.to_numpy()
    if np.max(abs(S-S.T))>1e-10:
        raise ValueError("Covariance is asymmetric")
    names = point.species.tolist()
    genera = np.array([s.split()[0] for s in names])
    if args.trees:
        d = np.load(args.trees,allow_pickle=False)
        order = [list(d["species"].astype(str)).index(s) for s in names]
        trees = d["matrices"][:,order,:][:,:,order]
        source = "Brownian"
    else:
        trees = np.array([np.equal.outer(genera,genera).astype(float)])
        source = "genus_proxy"
    if any(np.max(abs(T-T.T))>1e-9 or np.max(abs(T.diagonal()-1))>1e-7
           or np.linalg.eigvalsh(T).min() < -1e-8 for T in trees):
        raise ValueError("Invalid input correlation matrix")
    return point.estimate.to_numpy(), S, np.log(point.AR.to_numpy()), genera, names, trees, source


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--point",type=Path,default=ROOT/"eu/results/point.csv")
    parser.add_argument("--cov",type=Path,default=ROOT/"eu/results/spatial_covariance.csv")
    parser.add_argument("--traits",type=Path,default=ROOT/"traits/traits.csv")
    parser.add_argument("--trees",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    y,S,x,genera,names,trees,source=read_inputs(args)
    n=len(y)
    if abs(y.mean())>1e-7:
        raise ValueError("Native first-stage sum-zero centering required")
    fitinfo=[]
    scores=[]
    ss=np.arange(n)
    for scale in [.05,.10,.20]:
        for trait,pool in [(False,False),(True,False),(False,True),(True,True)]:
            model=("AR" if trait else "null")+"+"+(source if pool else "IID")
            out=fit(y,S,x,trees,ss,[],trait,pool,scale)
            out.update(prior_scale=scale,model=model)
            fitinfo.append(out)
            if scale!=.1:
                continue
            for g in np.unique(genera):
                test=ss[genera==g]
                train=ss[genera!=g]
                pred,obs=fit(y,S,x,trees,train,test,trait,pool,scale)
                scores.extend(dict(model=model,genus=g,species=names[t],observed=o,predicted=p,
                                   squared_error=float((o-p)**2))
                              for t,o,p in zip(test,obs,pred))
    df=pd.DataFrame(scores)
    bygenus=df.groupby(["model","genus"]).squared_error.mean().unstack().T
    mainmodel=next(j for j in fitinfo if j["prior_scale"]==.1 and j["model"]=="AR+"+source)
    fine=fit(y,S,x,trees,ss,[],True,True,.1,counts=(63,33))
    delta={field:abs(fine[field]-mainmodel[field]) for field in ("beta_mean","lambda_mean","tau_mean")}
    if max(delta.values())>0.002:
        raise ValueError(f"Quadrature check exceeds 0.002: {delta}")
    hfiles=[args.point,args.cov,args.traits]+([args.trees] if args.trees else [])
    summary={"model":"exploratory one archive; full marginal bootstrap covariance of centered R50 slopes",
             "names":names,"n_species":n,"n_genera":len(set(genera)),"n_trees":len(trees) if args.trees else 0,
             "structure":source, "input_sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in hfiles},
             "quantities":"posterior quantiles 2.5%, 50%, 97.5%; tau and beta per +0.1 R50, beta per SD log AR",
             "fits":fitinfo,"genus_equal_MSE":bygenus.mean().to_dict(),
             "quadrature_absolute_difference":delta}
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/"model.json").write_text(json.dumps(summary,indent=2))
    df.to_csv(args.out/"cv_species.csv",index=False)
    bygenus.to_csv(args.out/"cv_genus.csv")
    print(json.dumps({"model":mainmodel,"genus_equal_MSE":summary["genus_equal_MSE"],
                      "quadrature_check":delta}))


if __name__=="__main__":
    main()
