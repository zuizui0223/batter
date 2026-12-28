"""Check the double-contrast covariance, exact conditional table, symmetry and score exports."""
from math import comb, log
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from paired_change import CALL, CONTROL, EXTERNAL, MatchedTable, OUT, normal_grid, training


def check_model(row,panel,kernel):
    held = EXTERNAL if row.holdout=="five_together" else {row.s1,row.s2}
    train = panel[~panel.forest.isin(held)]
    if row.model=="BM":
        return max(abs(row.change_log_odds),abs(row.sd-np.sqrt(2.)))
    traits = ["log_AR","log_PF"]
    obs = train.drop_duplicates("species")[traits]
    mu,scale = obs.mean(),obs.std(ddof=0).replace(0,1.)
    t = ((train[traits]-mu)/scale).to_numpy()
    env = train.drop_duplicates("forest").profile
    u = ((train.profile-env.mean())/env.std(ddof=0)).to_numpy()
    z = ((train.canopy-25)/5).to_numpy()
    tip = train.tip.to_numpy()
    sites = np.equal.outer(train.forest.to_numpy(),train.forest.to_numpy())
    q = kernel[np.ix_(tip,tip)]
    v = 9+1.5*q+sites+.5*(sites & np.equal.outer(tip,tip))+np.diag(train.v)
    v += .25*((1+q)*(np.outer(u,u)+np.outer(z,z)) + (t@t.T)*(1+np.outer(z,z)))
    first = panel[panel.forest==row.s1].drop_duplicates("species").set_index("species")
    second = panel[panel.forest==row.s2].iloc[0]
    a,b = first.loc[row.a],first.loc[row.b]
    dz = (second.canopy-a.canopy)/5
    du = (second.profile-a.profile)/env.std(ddof=0)
    i,j = int(a.tip),int(b.tip)
    diff = ((b[traits].astype(float)-a[traits].astype(float))/scale).to_numpy()
    cross = .25*((kernel[j,tip]-kernel[i,tip])*(dz*z+du*u) + (t@diff)*dz*z)
    prior = 2+.25*(2*(1-kernel[i,j])*(dz**2+du**2)+(diff@diff)*dz**2)
    if row.model!=CONTROL:
        f = 1 if row.model==CALL else 0
        xu = t[:,f]*u
        v += .25*np.outer(xu,xu)
        cross += .25*diff[f]*du*xu
        prior += .25*(diff[f]*du)**2
    beta = np.linalg.solve(v,cross)
    return max(abs(train.y@beta-row.change_log_odds),abs(np.sqrt(prior-cross@beta)-row.sd))


def check_table(row,field):
    g = [field.loc[(s,c,x)] for s,c in [(row.s1,row.c1),(row.s2,row.c2)] for x in [row.a,row.b]]
    counts = [SimpleNamespace(records=int(r.records),high=int(r.high)) for r in g]
    a,b,c,d = counts
    h1,h2,total = a.high+b.high,c.high+d.high,b.high+d.high
    points,offset,cats = [],[],[]
    for x in range(d.records+1):
        values = [h1-total+x,total-x,h2-x,x]
        if any(y<0 or y>t.records for y,t in zip(values,counts)):
            continue
        points.append(x)
        offset.append(sum(log(comb(t.records,y)) for y,t in zip(values,counts)))
        first = np.sign(values[1]*a.records-values[0]*b.records)
        last = np.sign(values[3]*c.records-values[2]*d.records)
        cats.append(last if first*last==-1 else 0)
    points,offset,cats = map(np.array,(points,offset,cats))
    def prob(z):
        eta = offset+points*(row.change_log_odds+row.sd*z)
        p = np.exp(eta-logsumexp(eta))
        return np.r_[p[points==d.high],np.bincount(cats+1,weights=p,minlength=3)]*np.exp(-.5*z*z)/np.sqrt(2*np.pi)
    mass = quad_vec(prob,-9,9,epsabs=1e-13,epsrel=1e-13)[0]
    saved = [row.p_a_takes_upper,row.p_no_strict_switch,row.p_b_takes_upper]
    err = max(abs(-np.log(mass[0])-row.log_loss),max(abs(mass[1:]-saved)))
    nodes,weights = normal_grid()
    for rev in [[c,d,a,b],[b,a,d,c]]:
        table = MatchedTable(rev)
        loss,_,*p = table.score(-row.change_log_odds,row.sd,nodes,weights)
        err = max(err,abs(loss-row.log_loss),max(abs(np.array(p)-saved[::-1])))
    return err


def main():
    panel,k = training()
    field = panel.set_index(["forest","condition","species"])
    d = pd.read_csv(OUT/"predictions.csv.gz")
    assert not d.duplicated(["setting","holdout","s1","s2","c1","c2","a","b","model"]).any()
    p = d[["p_a_takes_upper","p_no_strict_switch","p_b_takes_upper"]].to_numpy()
    assert (p>=0).all() and np.allclose(p.sum(axis=1),1,atol=2e-11,rtol=0)
    obs = np.eye(3)[d.reversal_direction+1]
    assert np.allclose(((p-obs)**2).sum(axis=1)[d.can_reverse],d.loc[d.can_reverse,"reversal_brier"])
    assert d.loc[~d.can_reverse,"reversal_brier"].isna().all()
    g = d.query("setting=='primary' and model in ['call_interaction','traits_canopy_profile','wing_interaction','BM']")
    cases = pd.concat([g.groupby(["holdout","model"]).sample(3,random_state=104),
                       g.nlargest(2,"feasible_tables"),g.nlargest(2,"log_loss")]).drop_duplicates()
    e = max(check_model(row,panel,k) for row in cases.itertuples())
    f = max(check_table(row,field) for row in cases.itertuples())
    assert e<1e-8 and f<1e-8
    # Build forest weights as explicit coefficients, independently of hierarchical group means.
    s = pd.read_csv(OUT/"scores.csv").query("setting=='primary' and group=='all' and weight=='forest' and model=='call_interaction' and baseline=='BM'")
    for r in s.itertuples():
        v = g[(g.holdout==r.holdout)&(g.model==CALL)].dropna(subset=[r.metric]).copy()
        pairs = v[["s1","s2","a","b"]].drop_duplicates()
        size = pairs.groupby(["s1","s2"]).size()
        n_tables = v.groupby(["s1","s2","a","b"]).size()
        edges = pairs[["s1","s2"]].drop_duplicates()
        degree = pd.concat([edges.s1,edges.s2]).value_counts()
        score = 0.
        for t in v.itertuples():
            weight = (1/degree[t.s1]+1/degree[t.s2])/len(degree)/size[t.s1,t.s2]/n_tables[t.s1,t.s2,t.a,t.b]
            score += weight*getattr(t,r.metric)
        assert abs(score-r.model_loss)<2e-10
    print(f"{len(cases)} independent cases; maximum errors for mean/SD {e:.2g}, integrated probability/log loss {f:.2g}; forest-weighted scores verified")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
