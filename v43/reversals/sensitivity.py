"""Conditional sensitivity analysis with fitted common panel shifts.

Adapted from reversal_noise/run.py and tests.csv in zuizui0223/batter
at 6c8e369fec2685f20cb091090a26bf2937d165bf. Reproduce the original
all-pairs reference means before scoring the discordance subset in noise.py.
Panel and species coefficients are fitted once. Rho denotes within-cell
correlation BEFORE conditioning the beta-binomial on species upper totals.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import brentq,minimize
from scipy.stats import binom,betabinom
from noise import Rebuild,records,grouped,BASE,OUT

B, SEED = 4999, 5321
# Previous 4,999-draw all_rate means, NOT the present conditional estimands.
CHECK = {0.:12.909312, .05:16.799403, .1:19.466788, .2:23.259587}


def archive(x):
    data = BASE.parents[1] / "v42/data/pair_decisions_v09.csv"
    raw = pd.read_csv(data)
    # Preserve original row order for fitting and breaking ties of n in sampling.
    d = raw[raw.binomial_archive_key.eq(1)].merge(
        x[["panel","sp","name"]].reset_index(),left_on=["panel_id","taxon_key"],
        right_on=["panel","sp"],sort=False,validate="1:1")
    assert len(d)==len(x)==174 and d.name.nunique()==49
    ids = d["index"].to_numpy()
    np.testing.assert_array_equal(d.count_total,x.n.to_numpy()[ids])
    np.testing.assert_array_equal(d.upper_count,x.U.to_numpy()[ids])
    np.testing.assert_allclose(d.effort_ratio,x.r.to_numpy()[ids],rtol=1e-12)
    return d


def fit(d):
    n=d.count_total.to_numpy(int)
    y=d.upper_count.to_numpy(int)
    off=np.log(d.effort_ratio.to_numpy())
    X=pd.get_dummies(d[["name","panel_id"]]).to_numpy(dtype=float)

    def loss(b):
        eta=X@b+off
        return (n@np.logaddexp(0,eta)-y@eta+.005*(b@b),
                X.T@(n*expit(eta)-y)+.01*b)

    opt=minimize(loss,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",
                 options={"ftol":1e-13,"maxiter":3000})
    if not opt.success:
        raise ArithmeticError(opt.message)
    return off+X@opt.x


def resample(d,eta,rho):
    """Condition independent cell draws on each species' observed upper total."""
    n=d.count_total.to_numpy(int)
    y=d.upper_count.to_numpy(int)
    rng=np.random.default_rng(SEED)
    out=np.zeros((B,len(n)),int)
    for rows in d.groupby("name").indices.values():
        ix=rows[np.argsort(n[rows],kind="stable")]
        total=y[ix].sum()
        if len(ix)==1 or total==0 or total==n[ix].sum():
            out[:,ix]=y[ix]
            continue
        shift=brentq(lambda a:n[ix]@expit(eta[ix]+a)-total,-60,60)
        mu=expit(eta[ix]+shift)
        masses=[]
        for j,m in zip(ix,mu):
            grid=np.arange(n[j]+1)
            if rho==0:
                masses.append(binom.pmf(grid,n[j],m))
            else:
                c=1/rho-1
                masses.append(betabinom.pmf(grid,n[j],m*c,(1-m)*c))
        # The jth tail is the unconditioned distribution of the sum from j onward.
        tail=[None]*len(ix)
        tail[-1]=masses[-1]
        for k in range(len(ix)-2,-1,-1):
            tail[k]=np.convolve(masses[k],tail[k+1])
        remaining=np.full(B,total)
        for k,j in enumerate(ix[:-1]):
            for s in np.unique(remaining):
                mask=np.flatnonzero(remaining==s)
                choices=np.arange(max(0,s-len(tail[k+1])+1),min(n[j],s)+1)
                cdf=np.cumsum(masses[k][choices]*tail[k+1][s-choices])
                assert cdf[-1]>0 and np.isfinite(cdf[-1])
                out[mask,j]=choices[np.searchsorted(cdf,rng.random(len(mask))*cdf[-1])]
            remaining-=out[:,j]
        out[:,ix[-1]]=remaining
        assert np.all(out[:,ix].sum(axis=1)==total)
    assert np.all((out>=0)&(out<=n))
    return out[:,np.argsort(d["index"].to_numpy())]


def old_rate(rebuild,u):
    """Previous all-pair reversal rate with zero forest votes omitted."""
    i,j=rebuild.i,rebuild.j
    signs=np.sign(u[:,i]*rebuild.n[j]-u[:,j]*rebuild.n[i])
    vote=grouped(signs,rebuild.rows)
    pos=grouped(vote>0,rebuild.ix)
    neg=grouped(vote<0,rebuild.ix)
    m=pos+neg
    return (200*pos*neg/np.maximum(m*(m-1),1)).sum(axis=1)/(m>=2).sum(axis=1)


def main():
    x=records()
    d=archive(x)
    eta=fit(d)
    rebuild=Rebuild(x)
    obs=x.U.to_numpy()[None,:]
    observed=rebuild.stats(obs,True,True).iloc[0]
    np.testing.assert_allclose(old_rate(rebuild,obs),26.300871,atol=1e-6)
    if (OUT/"noise.csv").exists():
        base=pd.read_csv(OUT/"noise.csv").query("model=='fixed_odds'").set_index("stat")
        np.testing.assert_allclose(observed,base.observed.loc[observed.index],atol=1e-8)
    out=[]
    for rho,target in CHECK.items():
        u=resample(d,eta,rho)
        expected=np.concatenate([old_rate(rebuild,t) for t in np.array_split(u,40)]).mean()
        print(f"rho={rho}, previous all-pairs reversal check {expected:.8f} vs {target:.8f}",flush=True)
        np.testing.assert_allclose(expected,target,atol=1e-6,rtol=0)
        z=pd.concat([rebuild.stats(t,True) for t in np.array_split(u,40)],ignore_index=True)
        assert len(z)==B and np.isfinite(z.to_numpy()).all()
        assert z.opposed.eq(z.reverse+z.retained+z.equal).all()
        for key,value in observed.items():
            v=z[key]
            lower=(1+(v<=value+1e-9).sum())/(B+1)
            upper=(1+(v>=value-1e-9).sum())/(B+1)
            out.append(dict(rho=rho,stat=key,draws=B,observed=value,expected=v.mean(),
                            q025=v.quantile(.025),q975=v.quantile(.975),lower=lower,upper=upper,
                            two_sided=min(1.,2*min(lower,upper))))
    results=pd.DataFrame(out)
    print(results.query("stat=='weighted_score'").round(5).to_string(index=False))
    results.to_csv(OUT/"dispersion.csv",index=False,float_format="%.12g",lineterminator="\n")


if __name__=="__main__":
    main()
