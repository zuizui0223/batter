"""Direct uniform samples from fixed-margin presence matrices within two diet groups."""
from pathlib import Path
from bisect import bisect_right
from itertools import combinations
from functools import lru_cache
from operator import itemgetter
from random import Random
import argparse
import hashlib
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def edges(k, cs):
    # For each possible next row, return the residual column margin and
    # the permutation that recovers the order of the labelled species.
    choices = []
    for ii in combinations([i for i,v in enumerate(cs) if v], k):
        rem = list(cs)
        for i in ii:
            rem[i] -= 1
        j = tuple(sorted(range(len(cs)), key=rem.__getitem__, reverse=True))
        choices.append((ii, tuple(rem[l] for l in j), j))
    return choices


@lru_cache(None)
def count(rs, cs):
    # Exact number of completions, with row/column labels retained.
    # Sorting residual column sums shortens the memoization table only.
    if not rs:
        return int(sum(cs) == 0)
    if cs[0] > len(rs) or rs[0] > len(cs):
        return 0
    return sum(count(rs[1:], nxt) for _, nxt, _ in edges(rs[0], cs))


@lru_cache(None)
def build(rs, cs):
    if not rs:
        return None
    total, cumulative, arcs = 0, [], []
    for ii, nxt, jj in edges(rs[0], cs):
        m = count(rs[1:], nxt)
        if m:
            arcs.append((total, itemgetter(*ii), itemgetter(*jj), build(rs[1:], nxt)))
            total += m
            cumulative.append(total)
    assert total == count(rs, cs) and total > 0
    return cumulative, arcs


def unrank(root, order, rank, rows):
    node = root
    for i, k in enumerate(rows):
        cumulative, arcs = node
        offset, chosen, permute, node = arcs[bisect_right(cumulative, rank)]
        idx = chosen(order)
        if k == 1:
            yield idx
        else:
            yield sum(idx)
        order = permute(order)
        rank -= offset
    assert rank == 0 and node is None


def test_small():
    rows = (2,1,1)
    cols = (2,1,1)
    root = build(rows,cols)
    got = {tuple(unrank(root,(1,2,4),j,rows)) for j in range(count(rows,cols))}
    ref = set()
    for a in [3,5,6]:
        for b in [1,2,4]:
            for c in [1,2,4]:
                if tuple(sum((z >> i)&1 for z in [a,b,c]) for i in range(3))==cols:
                    ref.add((a,b,c))
    assert got == ref and len(ref)==5


def save(df, name):
    df.to_csv(HERE/(name+'.csv'), index=False, float_format='%.13g')


def load(folder):
    for filename,sha in [('capture.csv','c763dce892007eba1d33fab75d8339c3b82d636635928adb50475f3c65897552'),
                         ('digits.csv','1acced0dbcafd2a7fb9f7821f7829f4dcde5c97478551ade286030a32e49564d')]:
        assert hashlib.sha256((folder/filename).read_bytes()).hexdigest() == sha
    a = pd.read_csv(folder/'capture.csv').query('use').copy()
    d = pd.read_csv(folder/'digits.csv').query("source_flag=='ok'")
    x = a.merge(d,on='sp',validate='many_to_one')
    assert len(x)==139 and x.sp.nunique()==40 and len(a)==238
    assert not x.duplicated(['sp','panel']).any()
    assert x.groupby('sp')[['fruit','plant']].nunique(dropna=False).max().max()==1
    x = x[x.groupby('sp').forest.transform('nunique')>=2].dropna(subset=['fruit','plant']).copy()
    assert not ((x.fruit>=50)&(x.plant<=.2)).any()
    x['guild'] = np.select([x.fruit>=50,x.plant<=.2],['fruit','animal'],default='other')
    x = x[x.guild!='other'].copy()
    x['y'] = x.U/(x.U+x.r*x.L)
    x['d'] = np.log(x.LD3/x.LD5)
    t = x.groupby(['guild','sp','forest'],as_index=False).agg(
            panels=('panel','size'),d=('d','first'),y=('y','mean'),
            plant=('plant','first'),fruit=('fruit','first'))
    t['q'] = t.groupby('sp').y.transform('mean')
    t['frequency'] = t.groupby('sp').forest.transform('size')
    save(t,'species_forests')
    return t


def tables(g, t, N, seed):
    M = pd.crosstab(t.forest,t.sp)
    assert M.to_numpy().max()==1
    M = M.loc[M.sum(axis=1).sort_values(ascending=False,kind='stable').index,
              M.sum(axis=0).sort_values(ascending=False,kind='stable').index]
    X = t.drop_duplicates('sp').set_index('sp').loc[M.columns,['d','q']].to_numpy()
    rs = tuple(map(int,M.sum(axis=1)))
    cs = tuple(map(int,M.sum(axis=0)))
    bits = tuple(1<<i for i in range(len(cs)))
    total = count(rs,cs)
    root = build(rs,cs)
    codes = M.to_numpy() @ np.array(bits)
    # All row sets with adequate size get their exact expectation by
    # conditioning on the selected set and counting all other rows.
    scores = np.full((1<<len(cs),2), np.nan)
    out, expected, observed = [], [], []
    for j,k in enumerate(rs):
        if k<2:
            continue
        rem = rs[:j]+rs[j+1:]
        sums, denom, feasible = np.zeros(2), 0, 0
        for ii, nxt, _ in edges(k,cs):
            m = count(rem,nxt)
            if m:
                code = sum(bits[i] for i in ii)
                u = X[list(ii)]
                dist = np.abs(u[:,None,:]-u[None,:,:]).sum(axis=(0,1))/(k*(k-1))
                scores[code] = dist
                sums += dist*m
                denom += m
                feasible += 1
        assert denom==total
        obs = scores[codes[j]]
        expected.append(sums / total)
        observed.append(obs)
        for z,axis in enumerate(['d','q']):
            out.append(dict(guild=g,forest=M.index[j],axis=axis,n=k,available_sets=feasible,
                            observed=obs[z],exact_mean=sums[z]/total,difference=obs[z]-sums[z]/total))
    n = len(expected)
    random = Random(seed)
    ind = np.empty((N,len(rs)),dtype=np.uint16)
    for i in range(N):
        ind[i,:] = tuple(unrank(root,bits,random.randrange(total),rs))
    # Every single draw preserves row and column sums.
    rowcounts = np.array([v.bit_count() for v in range(1<<len(cs))])
    assert (rowcounts[ind] == np.asarray(rs)).all()
    for i,b in enumerate(bits):
        assert (((ind & b)!=0).sum(axis=1)==cs[i]).all()
    sim = scores[ind[:,:n]]
    assert np.isfinite(sim).all()
    print(g,'species',len(cs),'rows',len(rs),'scored',n,'total',total,'seed',seed,flush=True)
    metadata = dict(guild=g,seed=seed,n_species=len(cs),n_forests=len(rs),forests_scored=n,
                    incidences=sum(rs),all_matrices=total,draws=N,
                    draws_unique=np.unique(ind,axis=0).shape[0])
    return dict(names=M.index[:n].tolist(),x=np.array(observed),mu=np.array(expected),
                sim=sim,detail=out,metadata=metadata)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path,help='folder containing capture.csv and digits.csv')
    p.add_argument('--samples',type=int,default=99999)
    opts = p.parse_args()
    N = opts.samples
    test_small()
    t = load(opts.data)
    groups = {g:tables(g,t[t.guild==g],N,seed) for g,seed in [('fruit',661903),('animal',661907)]}
    save(pd.DataFrame([x['metadata'] for x in groups.values()]),'matrices')
    rows = pd.DataFrame(sum([x['detail'] for x in groups.values()],[]))
    save(rows,'per_forest')
    names = sorted(set(sum([x['names'] for x in groups.values()],[])))
    both = {'names':names}
    for key in ['x','mu','sim']:
        both[key] = np.stack([
            np.mean([x[key][...,x['names'].index(f),:] for x in groups.values() if f in x['names']],axis=0)
            for f in names],axis=-2)
    results = []
    influence = []
    for g,x in [('pooled',both)]+list(groups.items()):
        delta = x['x'] - x['mu']
        for j,name in enumerate(x['names']):
            leave = np.delete(delta,j,axis=0).mean(axis=0)
            influence.append(dict(group=g,forest=name,d_excess=delta[j,0],q_excess=delta[j,1],
                                  both_above=int((delta[j] > 1e-12).all()),
                                  d_rest_mean=leave[0],q_rest_mean=leave[1]))
        obs, mu, sim = x['x'].mean(axis=0), x['mu'].mean(axis=0), x['sim'].mean(axis=1)
        for i,axis in enumerate(['d','q']):
            a, b, s = obs[i], mu[i], sim[:,i]
            se = s.std(ddof=1) / np.sqrt(N)
            hi = int((s>=a-1.e-12).sum())
            lo = int((s<=a+1.e-12).sum())
            p = (hi+1)/(N+1)
            results.append(dict(group=g,axis=axis,n_forests=len(x['names']),
                observed=a,exact_mean=b,difference=a-b,relative=a/b-1,sim_average=s.mean(),
                sim_mean_se=se,z_check=(s.mean()-b)/se,sd=s.std(ddof=1),ses=(a-b)/s.std(ddof=1),
                q025=np.quantile(s,.025),q975=np.quantile(s,.975),p_high=p,p_low=(lo+1)/(N+1),
                se_p_high=np.sqrt(p*(1-p)/N),n_sim=N))
    save(pd.DataFrame(influence),'influence')
    res = pd.DataFrame(results)
    res['p_both_high'] = res.groupby('group').p_high.transform('max')
    save(res,'summary')
    print(res.round(6).to_string(index=False))
    assert np.max(np.abs(res.z_check))<6
    print('PASS: 3x3 check, exact row denominators, all simulated margins, simulated means.')

if __name__=='__main__':
    main()
