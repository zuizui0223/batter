"""Does composition predict displacement from the layer expected for nearby species?
Run: python expected.py /path/to/input.zip  [or pass v13/frozen_inputs.zip.b64].
"""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
from pathlib import Path
import base64, io, sys, zipfile
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import expit

OUT = Path(__file__).resolve().parent
SOURCE = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT.parent.parent/'prospective/bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
buf = SOURCE.read_bytes()
if SOURCE.suffix == '.b64':
    buf = base64.b64decode(buf)
with zipfile.ZipFile(io.BytesIO(buf)) as z:
    raw = pd.read_csv(z.open('pair_decisions_v09.csv'))
pool = raw.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 "
                 "and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 "
                 "and count_total>=5 and joint_JDF==1 and digit_unflagged==1").copy()
cols = ['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t = pool[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
assert len(pool)==142 and len(t)==t.index.nunique()==29 and t.notna().all().all()
D = cdist(t/t.std(), t/t.std())
np.fill_diagonal(D, np.inf)
# v21 feature space, but proximity is to a single focal taxon. Do not replace
# missing neighbors by the nearest available species in each panel.
rank = D.argsort(axis=1,kind='stable').argsort(axis=1)
near = rank < 3
pool['id'] = t.index.get_indexer(pool.taxon_key)
strict = {'Pinkaiti','Catuaba','Tolima','PedrasGrandes'}
terms = ['near','remaining','near_minus_remaining']
sim, fits, deleted = [], [], []
def indicator(x):
    return pd.get_dummies(x,dtype=float).to_numpy()

def analyze(label, skip, limit=5, panel_fe=True, delete=False):
    b = pool[(pool.count_total>=limit) & ~pool.landscape_id.isin(skip)]
    b = b[b.groupby('id').landscape_id.transform('nunique')>=3].reset_index(drop=True)
    f = b.landscape_id.to_numpy()
    j = b.id.to_numpy()
    p = b.panel_id.to_numpy()
    u = b.upper_count.to_numpy()
    r = b.effort_ratio.to_numpy()
    n = b.count_total.to_numpy(dtype=int)
    assert np.array_equal(n,u+b.lower_count) and not b.duplicated(['id','panel_id']).any()
    # Other-forest preference estimator. Each training forest has equal weight.
    same = (j[:,None] == j)
    other = (f[:,None] != f)
    train = (same & other) / (same & ~other).sum(axis=1)
    train /= train.sum(axis=1,keepdims=True)
    assert np.allclose(train.sum(axis=1),1) and not train[~other].any()
    # Predictor weights only use totals of co-recorded, nonfocal species.
    context = (p[:,None] == p) & ~same
    e = b[context.sum(axis=1)>=2]
    e = e[e.groupby('id').landscape_id.transform('nunique')>=2]
    ix = e.index.to_numpy()
    W = context[ix]*n
    W = W / W.sum(axis=1,keepdims=True)
    N = W * near[j[ix,None],j]
    A = N.sum(axis=1)
    # Matrix coefficients of the other-forest signed layer predictions.
    M, R = N@train, (W-N)@train
    assert not (M+R)[~other[ix] | same[ix]].any()
    # Equal forest weights, equal panels per forest and equal rows per panel.
    w = 1/(e.groupby('landscape_id').panel_id.transform('nunique') *
           e.groupby('panel_id').id.transform('size')).to_numpy()
    unit = np.sqrt(w)
    Z = np.column_stack([indicator(e.id), A])
    if panel_fe:
        Z = np.column_stack([Z, indicator(e.panel_id)])
    Z = unit[:,None]*Z
    resid = unit[:,None]*(np.eye(len(ix)) - Z@np.linalg.pinv(Z))
    def calc(y, observed=False):
        # Re-estimate every expected pressure from the current simulation.
        X = (2*y-1)@M.T
        V = (2*y-1)@R.T
        Y = y[:,ix]*100
        x,v,h = X@resid, V@resid, Y@resid
        xx, vv, xv = (x*x).sum(1), (v*v).sum(1), (x*v).sum(1)
        xh, vh = (x*h).sum(1), (v*h).sum(1)
        det = xx*vv - xv*xv
        assert np.all(det>1e-10)
        # Report percentage points per 0.10 signed-pressure units.
        bn = .10*(xh*vv-vh*xv)/det
        br = .10*(vh*xx-xh*xv)/det
        if observed:
            # Direct scalar reconstruction and joint least squares check.
            for k,i in enumerate(ix):
                mu = []
                for a in np.flatnonzero(context[i]):
                    z = b[(b.id==j[a]) & (b.landscape_id!=f[i])]
                    est = pd.Series(y[0,z.index],index=z.index).groupby(z.landscape_id).mean().mean()
                    mu.append((near[j[i],j[a]],n[a],2*est-1))
                test = [sum(c*h for g,c,h in mu if g==g0)/sum(c for g,c,h in mu)
                        for g0 in (True,False)]
                assert np.allclose(test,[X[0,k],V[0,k]])
            direct = np.linalg.lstsq(np.column_stack([Z, X[0]*unit, V[0]*unit]),
                                     Y[0]*unit,rcond=None)[0][-2:]*.10
            assert np.allclose(direct,[bn[0],br[0]])
            if label=='main':
                q = e[['landscape_id','panel_id','taxon_key']].copy()
                q['upper_pct'],q['near_share'],q['near_signed'],q['remaining_signed'],q['weight'] = Y[0],A,X[0],V[0],w
                q.to_csv(OUT/'expected_rows.csv',index=False)
        return np.column_stack([bn,br,bn-br])
    def corrected(x):
        return x/(x+r*(n-x))
    obs = calc(corrected(u[None,:]),observed=not delete)[0]
    if label=='main' and not delete:
        # Keep observed totals, shares and vertical data. Shuffle entire trait
        # vectors globally. Conditional on total signed exposure, the near
        # coefficient is exactly beta_near minus beta_remaining.
        y = corrected(u)
        expected = train@(2*y-1)
        fixed = unit[:,None]*np.column_stack([indicator(e.id),indicator(e.panel_id),W@expected])
        Q = (np.eye(len(ix))-fixed@np.linalg.pinv(fixed))*unit
        yres = Q@(y[ix]*100)
        row,col = W.nonzero()
        weight = W[row,col]
        def contrast(order):
            z = weight*near[order[j[ix[row]]], order[j[col]]]
            a = Q@np.bincount(row,z,minlength=len(ix))
            x = Q@np.bincount(row,z*expected[col],minlength=len(ix))
            if a@a > 1e-12:
                x -= a*((a@x)/(a@a))
            return .1*(x@yres)/(x@x) if x@x>1e-12 else np.nan
        assert np.isclose(contrast(np.arange(len(t))),obs[-1])
        rng = np.random.default_rng(20261216)
        values = np.array([contrast(rng.permutation(len(t))) for _ in range(4999)])
        v = values[np.isfinite(values)]
        pd.DataFrame([[obs[-1],len(v),v.mean(),*np.quantile(v,[.025,.975]),
                       (1+(v<=obs[-1]).sum())/(1+len(v))]],
                     columns='near_minus_remaining valid mean q025 q975 lower_tail'.split()
                    ).to_csv(OUT/'expected_shuffle.csv',index=False)
    row = [label,len(e),e.id.nunique(),e.landscape_id.nunique(),e.panel_id.nunique(),
           (A>0).sum(),e[A>0].id.nunique(),e[A>0].landscape_id.nunique(),*obs]
    if delete:
        deleted.append(row)
        return
    fits.append(row)
    # v24 plug-in null. Fix eligible taxa, totals and effort. Reuse each
    # simulated row in all focal outcomes and predictions in a given draw.
    code = pd.factorize(j)[0]
    lo = np.full(code.max()+1,-22.)
    hi = -lo
    for _ in range(65):
        mid = (hi+lo)*.5
        pr = expit(mid[code]+np.log(r))
        up = np.bincount(code,n*pr-u)>0
        hi,lo = np.where(up,mid,hi),np.where(up,lo,mid)
    pr = np.clip(pr,1e-7,1-1e-7)
    for rho in (0,.144):
        rng = np.random.default_rng(20261216)
        records = []
        for _ in range(50):
            prob = rng.beta(pr*(1/rho-1),(1-pr)*(1/rho-1),size=(100,len(n))) if rho else pr
            records.append(calc(corrected(rng.binomial(n,prob,size=(100,len(n))))))
        all_draws = np.vstack(records)
        assert np.isfinite(all_draws).all()
        for k,key in enumerate(terms):
            vals = all_draws[:,k]
            sim.append([label,rho,key,obs[k],len(vals),vals.mean(),*np.quantile(vals,[.025,.975]),
                        (1+(vals<=obs[k]).sum())/(1+len(vals))])

analyze('main',strict)
analyze('n10',strict,limit=10)
analyze('noMadre',strict|{'Madre_Selva'})
analyze('all_v21',set())
analyze('no_panel_fe',strict,panel_fe=False)
for name in sorted(set(pool.landscape_id)-strict):
    analyze(name,strict|{name},delete=True)
hdr = 'case rows taxa forests panels positive_share_rows exposed_taxa exposed_forests'.split()+terms
for name,values,columns in [
    ('fits',fits,hdr), ('delete',deleted,['omitted_forest']+hdr[1:]),
    ('null',sim,'case rho term observed draws mean q025 q975 lower_tail'.split())]:
    data = pd.DataFrame(values,columns=columns)
    data.to_csv(OUT/f'expected_{name}.csv',index=False)
    print(data.round(4).to_string(index=False))
