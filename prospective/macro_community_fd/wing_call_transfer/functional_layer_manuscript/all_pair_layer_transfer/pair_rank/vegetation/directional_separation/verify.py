"""Independent integer enumeration, numerical integration, and geographic scoring checks."""
from math import comb, log, sqrt, pi
import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from separation import HERE, KEY, VEGETATION, inputs, table


def enumerate_cells(counts):
    a,b,c,d = counts
    na,nb,nc,nd = [int(r.records) for r in counts]
    h,j,btotal = int(a.high+b.high),int(c.high+d.high),int(b.high+d.high)
    out = []
    for b1 in range(nb+1):
        a1,b2 = h-b1,btotal-b1
        a2 = j-b2
        if not (0<=a1<=na and 0<=b2<=nd and 0<=a2<=nc):
            continue
        def fraction(x,r):
            return x/(x+(r.records-x)*r.effort_ratio)
        gap1 = fraction(b1,b)-fraction(a1,a)
        gap2 = fraction(b2,d)-fraction(a2,c)
        nways = comb(na,a1)*comb(nb,b1)*comb(nc,a2)*comb(nd,b2)
        out.append((b2,log(nways),int(np.sign(b1*na-a1*nb)),int(np.sign(b2*nc-a2*nd)),abs(gap2)-abs(gap1)))
    return np.array(sorted(out))


def main():
    panel,_ = inputs()
    idx = panel.set_index(["forest","condition","species"])
    obs = pd.read_csv(HERE/"observations.csv.gz").query("cutoff==5")
    pred = pd.read_csv(HERE/"forecast_scores.csv.gz").query("roster=='full' and cutoff==5 and split=='two' and endpoint=='stable' and model=='call'")
    cases = obs.merge(pred,on=KEY,validate="one_to_one")
    assert len(cases)==len(pred)==len(obs)
    raw = pd.read_csv(VEGETATION/"paired_forests/predictions.csv.gz").query("setting=='primary' and holdout=='two_forests' and model=='call_interaction'")
    cases = cases.merge(raw[KEY+["change_log_odds","sd"]],on=KEY,validate="one_to_one")
    assert len(cases)==len(obs)
    sampled = pd.concat([cases.sample(13,random_state=104),cases.nlargest(1,"z"),cases.nsmallest(1,"z")]).drop_duplicates(KEY)
    checked = []
    for r in sampled.itertuples():
        counts = [idx.loc[s,c,sp] for s,c in [(r.s1,r.c1),(r.s2,r.c2)] for sp in [r.a,r.b]]
        x,base,s1,s2,delta = enumerate_cells(counts).T
        keep = (s1==r.sign)&(s2==r.sign)
        obsidx = np.flatnonzero(x==counts[-1].high).item()
        assert keep[obsidx]
        neutral = softmax(base[keep])
        assert np.isclose(neutral@delta[keep],r.null,atol=1e-11) and np.isclose(delta[obsidx],r.observed,atol=1e-11)
        def integrand(z):
            return np.exp(-z*z/2)/sqrt(2*pi)*softmax(base+x*(r.change_log_odds+r.sd*z))
        probs,error = quad_vec(integrand,-11,11,epsabs=2e-11,epsrel=2e-11)
        assert error < 1e-8 and abs(probs.sum()-1)<1e-10
        p = probs[keep]/probs[keep].sum()
        y = delta[keep]
        absolute = p@np.abs(y-r.observed)
        crps = absolute-p@np.abs(y[:,None]-y[None,:])@p/2
        assert abs(crps-r.crps)<2e-9
        signs = (y>1e-12).astype(int)-(y< -1e-12).astype(int)
        if np.unique(signs).size>1:
            observed_sign = int(delta[obsidx]>1e-12)-int(delta[obsidx]< -1e-12)
            brier = sum((p[signs==k].sum()-int(observed_sign==k))**2 for k in [-1,0,1])
            assert abs(brier-r.brier)<2e-9
        else:
            assert pd.isna(r.brier)
        a,b,c,d = counts
        for label,rows,mult in [("species",[b,a,d,c],1),("forests",[c,d,a,b],-1)]:
            t,dy,mask,rank = table(rows)
            error_delta = abs(dy[t.observation]-mult*r.observed)
            assert error_delta<1e-10 and mask[t.observation] and rank==(-r.sign if label=="species" else r.sign)
            assert np.isclose(softmax(t.log_coef[mask])@dy[mask],mult*r.null,atol=1e-11)
        checked.append(abs(crps-r.crps))
    stats = pd.read_csv(HERE/"regional_summary.csv")
    assert set(stats.combinations_per_target)=={1,20,56}
    print(f"{len(cases)} eligible tables matched archived model moments; independent exact enumeration and adaptive integration on {len(checked)} tables; max CRPS difference {max(checked):.3g}.")
    print("Species and forest swaps preserved or reversed the measured changes as expected.")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
