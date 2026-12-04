"""Forecast two-layer overlap and its change, retaining forest and sampling uncertainty."""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path
import sys
import zlib

import numpy as np
import pandas as pd
from scipy.special import expit, ndtri
from scipy.stats import binom, qmc
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from structure_sdm import training
from validate_profiles import EXTERNAL, MODELS, make_predictor, sample

CONTROL = "traits_canopy_profile"
CALL = "call_interaction"
WING = "wing_interaction"
ACTIVE = ["BM",CONTROL,CALL,WING]
KEYS = ["cutoff","target","holdout","s1","s2","c1","c2","a","b","model"]


def write(frame,name):
    comp = {"method":"gzip","mtime":0} if name.endswith(".gz") else None
    frame.to_csv(OUT/name,index=False,float_format="%.12g",lineterminator="\n",compression=comp)


def equal_effort(high,total,ratio):
    return high/(high+ratio*(total-high))


def score(draws,observed,direction):
    draws = np.asarray(draws)
    order = np.sort(draws)
    n = len(order)
    coef = (2*np.arange(1,n+1)-n-1)/n**2
    crps = np.abs(draws-observed).mean()-order@coef
    mean = draws.mean()
    low,high = np.quantile(order,[.05,.95],method="inverted_cdf")
    prob = np.full(3,np.nan)
    brier = np.nan
    if direction:
        tol = 1e-12
        signs = (draws>tol).astype(int)-(draws< -tol).astype(int)
        prob = np.bincount(signs+1,minlength=3)/n
        outcome = int(observed>tol)-int(observed< -tol)
        brier = ((prob-np.eye(3)[outcome+1])**2).sum()
    return (mean,crps,abs(mean-observed),low,high,float(low-1e-12<=observed<=high+1e-12),*prob,brier)


def group_samples(obs,latent,uniform):
    n = obs.records.to_numpy(dtype=int)
    ratio = obs.effort_ratio.to_numpy()
    assert np.all(ratio>0) and np.isfinite(ratio).all()
    p = expit(latent+np.log(ratio))
    simulated = binom.ppf(uniform,n,p)
    q = equal_effort(simulated,n,ratio)
    measured = equal_effort(obs.high.to_numpy(),n,ratio)
    return (q,p,measured,n,obs.high.to_numpy(),ratio)


def evaluate(train, held_sites, groups, target, cutoff, split, power, seed, fits):
    chosen = set.intersection(*[set(g.species) for g in groups])
    if len(chosen)<2:
        return []
    # Reuse latent rows when a forest has observations from two logging conditions.
    units = [g[g.species.isin(chosen)].sort_values(["condition","species"]) for g in groups]
    frame = pd.concat(units,ignore_index=True).drop_duplicates(["forest","species"]).reset_index(drop=True)
    raw = pd.concat(units,ignore_index=True)
    raw["row"] = np.arange(len(raw))
    key = pd.MultiIndex.from_frame(frame[["forest","species"]])
    latent_index = key.get_indexer(pd.MultiIndex.from_frame(raw[["forest","species"]]))
    assert (latent_index>=0).all() and set(frame.forest).isdisjoint(train.forest)
    token = "|".join([str(cutoff),split,*held_sites])
    stream = (seed+zlib.crc32(token.encode())) % 2**32
    sobol = qmc.Sobol(d=len(frame)+len(raw),scramble=True,seed=stream).random_base2(power)
    normals = ndtri(np.clip(sobol[:,:len(frame)],1e-15,1-1e-15))
    uniforms = sobol[:,len(frame):]
    condition_sets = [list(raw[raw.forest==s].groupby("condition")) for s in held_sites]
    results = []
    for model,fit in fits.items():
        mu,cov = fit(frame,joint_forests=True)
        try:
            factor = np.linalg.cholesky(cov)
        except np.linalg.LinAlgError:
            # Zero fitted forest-by-species variance can give identical latent contrasts.
            eig,vec = np.linalg.eigh(cov)
            if eig.min() < -1e-9:
                raise
            factor = vec*np.sqrt(np.maximum(eig,0))
        latent = mu+normals@factor.T
        qlat = expit(latent[:,latent_index])
        qs,obs_p,observed,n,h,ratio = group_samples(raw,latent[:,latent_index],uniforms)
        for units_by_condition in product(*condition_sets):
            indexed = [g.set_index("species").row for _,g in units_by_condition]
            shared = sorted(set.intersection(*[set(x.index) for x in indexed]))
            conditions = [c for c,_ in units_by_condition]
            for a,b in combinations(shared,2):
                offsets = [(table.at[a],table.at[b]) for table in indexed]
                draws,truths,latent_d = [],[],[]
                sq_observed = sq_model = np.nan
                for i,j in offsets:
                    draws.append(1-np.abs(qs[:,i]-qs[:,j]))
                    truths.append(1-abs(observed[i]-observed[j]))
                    latent_d.append(1-np.abs(qlat[:,i]-qlat[:,j]))
                if target=="level":
                    i,j = offsets[0]
                    sq_observed = h[i]*(h[i]-1)/(n[i]*(n[i]-1))+h[j]*(h[j]-1)/(n[j]*(n[j]-1))-2*h[i]*h[j]/(n[i]*n[j])
                    sq_model = np.mean((obs_p[:,i]-obs_p[:,j])**2)
                    actual,latent_values,predictive = truths[0],latent_d[0],draws[0]
                else:
                    actual = truths[1]-truths[0]
                    latent_values = latent_d[1]-latent_d[0]
                    predictive = draws[1]-draws[0]
                stats = score(predictive,actual,target=="change")
                results.append((cutoff,target,split,held_sites[0],held_sites[-1],conditions[0],conditions[-1],
                                a,b,model,actual,latent_values.mean(),*stats,sq_observed,sq_model,
                                all(abs(ratio[i]-1)<1e-10 for i,j in offsets)))
    return results


def run(power,seed,cutoffs,models,estimate_variance=False):
    field,k = training()
    results = []
    variances = []
    for cutoff in cutoffs:
        panel = sample(field,cutoff)
        forests = sorted(panel.forest.unique())
        for split in ["individual","five_together"]:
            tests = forests if split=="individual" else sorted(set(forests)&EXTERNAL)
            cache = {}
            for size,target in [(1,"level"),(2,"change")]:
                for held in combinations(tests,size):
                    excluded = held if split=="individual" else tuple(sorted(EXTERNAL))
                    train = panel[~panel.forest.isin(excluded)]
                    if excluded not in cache:
                        fitters = {}
                        for m in models:
                            base,use_profile,traits = MODELS[m]
                            label = m+"_fitted" if estimate_variance else m
                            fitters[label] = make_predictor(train,k,base,profile_column="profile" if use_profile else None,
                                                            profile_traits=traits,fit_forest_species=estimate_variance)
                            if estimate_variance:
                                variances.append((cutoff,split,"|".join(excluded),train.forest.nunique(),label,
                                                  fitters[label].forest_species_variance))
                        cache[excluded] = fitters
                    groups = [panel[panel.forest==s] for s in held]
                    results.extend(evaluate(train,held,groups,target,cutoff,split,power,seed,cache[excluded]))
                print(cutoff,split,target,len(results),flush=True)
    cols = KEYS+("observed latent_mean pred_mean crps abs_error low90 high90 covered90 p_decrease "
                 "p_tie p_increase direction_brier squared_observed squared_pred equal_net_effort").split()
    if estimate_variance:
        write(pd.DataFrame(variances,columns="cutoff holdout excluded training_forests model variance".split()),
              "fitted_variances.csv")
    return pd.DataFrame(results,columns=cols)


if __name__=="__main__":
    ap = ArgumentParser()
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--precision",action="store_true")
    mode.add_argument("--calibrate",action="store_true")
    args = ap.parse_args()
    with threadpool_limits(limits=1):
        if args.calibrate:
            out = run(11,104,[5,10],["BM",CONTROL,CALL],estimate_variance=True)
            write(out,"fitted_predictions.csv.gz")
        elif args.precision:
            out = run(12,9301,[5],["BM",CONTROL,CALL])
            write(out,"precision_predictions.csv.gz")
        else:
            out = run(11,104,[5,10],ACTIVE)
            write(out,"predictions.csv.gz")
