"""Phylogenetic nulls for the fixed #199 panel. Run after run.py."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata, norm
from scipy.linalg import helmert, cho_factor, cho_solve
from scipy.optimize import minimize

D = Path(__file__).resolve().parent
ROOT = D.parents[1]
data = pd.read_csv(D / 'current.csv')
names = pd.Index(sorted(data.bat.unique()))
r = pd.read_csv(ROOT / 'database/tables/relatedness.csv.gz')
aliases = pd.read_csv(D.parent / 'within_guild_phylo_niche_v1/full_tree_aliases.csv')
rename = dict(zip(aliases.accepted_key, aliases.tree_key))
tips = pd.Index(sorted(set(r.species_a) | set(r.species_b)))
keys = [s if s in tips else rename[s] for s in names]
assert len(set(keys)) == len(names) == 93 and set(keys) <= set(tips)
pd.DataFrame({'bat': names, 'tree_key': keys}).to_csv(D/'phylo_tips.csv', index=False)
assert len(r) == len(tips)*(len(tips)-1)//2
i, j = tips.get_indexer(r.species_a), tips.get_indexer(r.species_b)
assert len(set(zip(np.minimum(i,j), np.maximum(i,j)))) == len(r) and (i != j).all()
K = np.eye(len(tips))
K[i,j] = K[j,i] = r.shared_history
# Match #134: repair the complete rounded matrix before extracting the study tips.
eig, U = np.linalg.eigh(K)
print('Aliases, minimum eigenvalue', sum(names != keys), eig.min())
K = (U * np.maximum(eig, 1e-6)) @ U.T
K /= np.sqrt(np.outer(K.diagonal(), K.diagonal()))
ix = tips.get_indexer(keys)
K = K[np.ix_(ix, ix)]
L = np.linalg.cholesky(K)
cols = ['ratio','lower_call','long_call','upper_share']
panels = []
for (c,f,m), p in data.groupby(['cluster','forest','method']):
    x = rankdata(p[cols], axis=0)
    x -= x.mean(0)
    x /= np.linalg.norm(x,axis=0)
    panels.append((c,m,names.get_indexer(p.bat),x))
assert len(panels) == 37
subsets = {
    'all': lambda c,m: True,
    'exclude_Bavarian_Nouragues': lambda c,m: c not in ('Bavarian','Nouragues'),
    'acoustic': lambda c,m: m == 'acoustic',
    'capture': lambda c,m: m == 'capture',
}
W = []
for label, include in subsets.items():
    groups = [c for c,m,_,_ in panels if include(c,m)]
    W.append([1/len(set(groups))/groups.count(c) if include(c,m) else 0
              for c,m,_,_ in panels])
W = np.array(W)
assert np.allclose(W.sum(1),1)
obs = W @ np.array([x[:,:3].T @ x[:,3] for _,_,_,x in panels])
# Independent check against the original within-group summary.
summary = pd.read_csv(D / 'summary.csv')
for row, method in [(0, 'all'), (2, 'acoustic'), (3, 'capture')]:
    ref = summary[(summary['sample']=='current') & (summary.method==method)]
    np.testing.assert_allclose(obs[row], ref.set_index('trait').loc[cols[:3], 'mean'],
                               rtol=0, atol=1e-12)
def contrasts(a):
    return np.concatenate([a, a[...,:1]-a[...,1:]], axis=-1)
observed = contrasts(obs)
def null(B, seed):
    rng = np.random.default_rng(seed)
    for start in range(0,B,1000):
        y = rng.standard_normal((min(1000,B-start), len(names))) @ L.T
        sims = []
        for _,_,ids,x in panels:
            # Continuous jointly Gaussian draws have no tied ranks.
            ranks = y[:,ids].argsort(1).argsort(1) - (len(ids)-1)/2
            ranks /= np.sqrt(len(ids)*(len(ids)**2-1)/12)
            sims.append(ranks @ x[:,:3])
        yield contrasts(W @ np.stack(sims,axis=1))

B = 99999
sims = np.concatenate(list(null(B, 199)))
upper = (1 + (sims >= observed-1e-12).sum(0))/(B+1)
two = (1 + (np.abs(sims) >= np.abs(observed)-1e-12).sum(0))/(B+1)
del sims

# Correlation contrasts are linear in the standardized response ranks.
# The common slope under equal trait associations is allowed to be nonzero.

tests = ['wing','low','long','wing-low','wing-long']
records = []
for s, label in enumerate(subsets):
    blocks, incidence, weights = [], [], []
    for w, (_, _, ids, x) in zip(W[s], panels):
        if not w:
            continue
        H = helmert(len(ids))
        blocks.append(H @ x * np.sqrt(len(ids)-1))
        incidence.append(H @ np.eye(len(names))[ids])
        weights.extend([w/(len(ids)-1)]*(len(ids)-1))
    X = np.vstack(blocks)
    Z = np.vstack(incidence)
    keep = np.any(Z != 0, axis=0)
    Z = Z[:,keep]
    C = K[np.ix_(keep,keep)]
    y = X[:,3]
    cov = np.array([np.eye(len(y)), Z @ Z.T, (Z @ C) @ Z.T])
    for t, test in enumerate(tests):
        direction = X[:,t] if t < 3 else X[:,0]-X[:,t-2]
        score = direction * weights
        assert np.isclose(score @ y, observed[s,t])
        nuisance = np.empty((len(y),0)) if t < 3 else (X[:,0]+X[:,t-2])[:,None]
        assert np.allclose(score @ nuisance, 0, atol=1e-12)

        def reml(v):
            V = np.tensordot(v,cov,axes=1)
            cf = cho_factor(V)
            P = cho_solve(cf,np.eye(len(y)))
            logdet = 2*np.log(np.diag(cf[0])).sum()
            if nuisance.size:
                a = P @ nuisance
                den = (nuisance.T @ a).item()
                P -= a @ a.T / den
                logdet += np.log(den)
            z = P @ y
            grad = np.einsum('ij,kij->k',P-np.outer(z,z),cov)
            return logdet+y@z, grad

        opt = minimize(reml, [0.5,0.25,0.25], method='L-BFGS-B', jac=True,
                       bounds=[(1e-6,None),(0,None),(0,None)],options={'ftol':1e-12})
        assert opt.success, opt.message
        se = np.sqrt(score @ np.tensordot(opt.x,cov,axes=1) @ score)
        z = observed[s,t]/se
        records.append([label, test, int(keep.sum()),len(blocks),observed[s,t],
                        se, *opt.x, 2*norm.sf(abs(z)), norm.sf(z),two[s,t], upper[s,t]])
out = pd.DataFrame(records,columns='subset test species panels estimate null_se residual_var species_var phylo_var equal_null_p2 equal_null_upper bm_global_p2 bm_global_upper'.split())
assert len(out) == 20 and np.isfinite(out.select_dtypes('number')).all().all()
assert out.equal_null_p2.between(0,1).all()
assert out.bm_global_p2.between(0,1).all()
out.to_csv(D/'phylo_tests.csv',index=False,float_format='%.10g')
print(out[out.test.isin(['wing','wing-low'])].round(5).to_string(index=False))
