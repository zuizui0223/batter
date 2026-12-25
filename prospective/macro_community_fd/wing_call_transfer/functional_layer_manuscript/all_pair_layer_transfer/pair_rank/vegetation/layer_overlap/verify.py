"""Independently check discrete observation scores, exact conditional nulls and the NetCDF."""
from math import comb,log

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.integrate import quad
from scipy.special import expit, logsumexp, roots_hermitenorm
from scipy.stats import binom,norm
from threadpoolctl import threadpool_limits

from overlap import CALL, EXTERNAL, OUT, equal_effort, make_predictor, training
from projection import field_moments


def exact_scores(panel,k):
    d = pd.read_csv(OUT/"predictions.csv.gz").query("cutoff==5 and model==@CALL and target=='level'")
    records = panel.set_index(["forest","condition","species"])
    small = [r for r in d.itertuples() if max(records.loc[r.s1,r.c1,r.a].records,records.loc[r.s1,r.c1,r.b].records)<=35]
    indices = np.linspace(0,len(small)-1,15,dtype=int)
    z,w = roots_hermitenorm(32)
    zz = np.stack(np.meshgrid(z,z,indexing="ij"),axis=-1).reshape(-1,2)
    ww = np.outer(w,w).ravel()/(2*np.pi)
    errors = []
    for idx in indices:
        r = small[idx]
        train = panel[~panel.forest.isin(EXTERNAL if r.holdout=="five_together" else {r.s1})]
        obs = panel[(panel.forest==r.s1)&(panel.condition==r.c1)&panel.species.isin([r.a,r.b])].sort_values("species")
        fit = make_predictor(train,k,"canopy_traits",profile_column="profile",profile_traits=["log_PF"])
        mu,cov = fit(obs,joint=True)
        zsample = mu+zz@np.linalg.cholesky(cov).T
        p = expit(zsample+np.log(obs.effort_ratio.to_numpy()))
        counts = [np.arange(int(total)+1) for total in obs.records]
        masses = [binom.pmf(x[:,None],len(x)-1,p[:,j]) for j,x in enumerate(counts)]
        joint = (masses[0]*ww)@masses[1].T
        assert abs(joint.sum()-1)<1e-10
        q = [equal_effort(x,len(x)-1,float(obs.effort_ratio.iat[j])) for j,x in enumerate(counts)]
        support = 1-np.abs(q[0][:,None]-q[1][None,:])
        order = np.argsort(support,axis=None)
        values = support.ravel()[order]
        weight = joint.ravel()[order]
        mean = weight@values
        # Integrate the squared CDF error on every interval between possible observations.
        breaks = np.unique(np.r_[0,values,r.observed,1])
        mid = (breaks[1:]+breaks[:-1])/2
        cdf = np.r_[0.,weight.cumsum()][np.searchsorted(values,mid,side="right")]
        crps = np.diff(breaks)@((cdf-(mid>=r.observed))**2)
        errors.append((abs(mean-r.pred_mean),abs(crps-r.crps)))
    err = np.max(errors,axis=0)
    assert np.max(err)<.018
    return err


def exact_stable(panel):
    count = panel.set_index(["forest","condition","species"])
    table = pd.read_csv(OUT/"stable_tables.csv.gz").query("informative")
    error = 0.
    for r in table.sample(24,random_state=104).itertuples():
        obs = [count.loc[s,c,t] for s,c in [(r.s1,r.c1),(r.s2,r.c2)] for t in [r.a,r.b]]
        n = np.array([int(v.records) for v in obs])
        h = np.array([int(v.high) for v in obs])
        effort = np.array([v.effort_ratio for v in obs])
        signs = np.sign([h[0]*n[1]-h[1]*n[0],h[2]*n[3]-h[3]*n[2]])
        offsets,quantities = [],[]
        for b1 in range(n[1]+1):
            cell = np.array([h[0]+h[1]-b1,b1,h[2]-h[1]+b1,h[1]+h[3]-b1])
            if any(cell<0) or any(cell>n):
                continue
            sign = np.sign([cell[0]*n[1]-cell[1]*n[0],cell[2]*n[3]-cell[3]*n[2]])
            if not np.array_equal(signs,sign):
                continue
            q = equal_effort(cell,n,effort)
            quantities.append(abs(abs(q[0]-q[1])-abs(q[2]-q[3])))
            offsets.append(sum(log(comb(a,b)) for a,b in zip(n,cell)))
        mean = np.exp(offsets-logsumexp(offsets))@quantities
        error = max(error,abs(r.expected-mean))
    assert error<1e-10
    return error


def verify_map(panel,k):
    metadata = pd.read_csv(OUT/"map_pairs.csv")
    rng = np.random.default_rng(104)
    errs = []
    with Dataset(OUT/"two_layer_overlap.nc") as ds, Dataset(OUT.parent/"structure_layer_sdm.nc") as parent:
        names = list(parent["species"][:])
        mask = np.ma.getmaskarray(parent["median_upper_fraction"][:])
        mus,var,coeff,design = field_moments(panel,k,parent,names)
        z,w = roots_hermitenorm(48)
        w = w/np.sqrt(2*np.pi)
        assert list(ds["a"][:])==list(metadata.a) and list(ds["b"][:])==list(metadata.b)
        for row in metadata.itertuples():
            i,j = names.index(row.a),names.index(row.b)
            values = ds["expected_overlap"][row.Index]
            assert np.array_equal(np.ma.getmaskarray(values),mask[i]|mask[j])
            assert values.count()==row.cells
            if not row.cells:
                continue
            assert max(abs(values.min()-row.minimum),abs(values.mean()-row.mean),abs(values.max()-row.maximum))<=.000051
            if row.Index%15:
                continue
            c = rng.choice(np.flatnonzero(~(mask[i]|mask[j])))
            cov = design[c]@coeff[:,i,j]
            diff = mus[i,c]-mus[j,c]
            sd = np.sqrt(var[i,c]+var[j,c]-2*cov)
            slope = (cov-var[j,c])/sd
            deviation = np.sqrt(var[j,c]-slope**2)
            # Condition on the normal logit difference and integrate |logistic(Y+d)-logistic(Y)|.
            def integrand(t):
                y = mus[j,c]+slope*t+deviation*z
                return (w@abs(expit(y+diff+sd*t)-expit(y)))*norm.pdf(t)
            integral = quad(integrand,-10,10,points=np.clip([-diff/sd],-10,10),epsabs=1e-11)[0]
            errs.append(abs(values[c]-(1-integral)))
    assert max(errs)<.0003
    return len(errs),max(errs)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        panel,k = training()
        print("15 predictive count tables, max mean / CRPS deviation:",exact_scores(panel,k))
        print("24 exact conditional tables, max deviation:",exact_stable(panel))
        print("All map masks and summaries checked; independent integral cells, max difference:",verify_map(panel,k))
