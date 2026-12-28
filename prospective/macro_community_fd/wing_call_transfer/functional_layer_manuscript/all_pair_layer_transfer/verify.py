"""Independently recover conditional odds forecasts, forest weights, map totals and selected field counts."""
from pathlib import Path
from math import comb

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.linalg import cho_factor,cho_solve
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent


def main():
    p = pd.read_csv(HERE/"predictions.csv.gz")
    fields = pd.read_csv(HERE/"field_inventory.csv")
    assert not p.duplicated(["method","scenario","forest","condition","a","b"]).any()
    assert (p.a<p.b).all() and (p.upper_b<=p.n_b).all()
    ss = pd.read_csv(HERE/"summary.csv")
    with np.load(HERE/"node_ages.npz") as a:
        taxa = a["names"].tolist()
        ages = a["ages_ma"]
    bm = (1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    fits = pd.read_csv(HERE/"variance_fits.csv")
    max_gap=0.
    for r in fits.itertuples():
        minimum=10 if r.scenario=="ten_records" else 5
        f = fields[(fields.method==r.method)&fields.records.ge(minimum)&fields.tree_match & (fields.forest!=r.forest)]
        if r.scenario!="with_Pedras":
            f=f[f.forest!="PedrasGrandes"]
        f=f[f.groupby(["forest","condition"]).forest.transform("size")>=2]
        assert f.forest.nunique()==r.train_sites and f.species.nunique()==r.train_species
        obs=f.high.to_numpy()/f.records.to_numpy()
        n=np.minimum(30,f.records.to_numpy())
        hh=.5+obs*n
        ll=.5+(1-obs)*n
        y=np.log(hh/ll/f.effort_ratio)
        ix = np.array([taxa.index(s) for s in f.species])
        shared=(ix[:,None]==ix)
        site=(f.forest.to_numpy()[:,None]==f.forest.to_numpy())
        C=(r.bm_variance*bm[np.ix_(ix,ix)] + r.species_extra_variance*shared
           + r.forest_species_variance*(site & shared)+np.diag(1/hh+1/ll))
        L=cho_factor(C)
        X=pd.get_dummies(f.forest+" "+f.condition,dtype=float).to_numpy()
        ciX=cho_solve(L,X)
        b=np.linalg.solve(X.T@ciX, ciX.T@y)
        v=cho_solve(L,y-X@b)
        pred=(r.bm_variance*bm[:,ix]+r.species_extra_variance*(np.arange(len(taxa))[:,None]==ix))@v
        test=p[(p.forest==r.forest)&(p.method==r.method)&(p.scenario==r.scenario)]
        gap=pred[[taxa.index(s) for s in test.b]]-pred[[taxa.index(s) for s in test.a]]
        err=np.max(abs(gap-test["delta_"+r.model])); max_gap=max(max_gap,err)
        assert err<2e-7
    for t in p[(p.n_a+p.n_b<=90)].itertuples():
        x = np.arange(max(0,t.upper-t.n_a),min(t.n_b,t.upper)+1)
        logw=np.log([float(comb(t.n_b,int(v))*comb(t.n_a,int(t.upper-v))) for v in x])
        for m in ["BM","BM_tip","donor"]:
            d=getattr(t,"delta_"+m)
            if np.isfinite(d):
                gain=t.upper_b*d+logsumexp(logw)-logsumexp(logw+x*d)
                assert abs(gain-getattr(t,"gain_"+m))<2e-8
    for r in ss[ss.support=="all"].itertuples():
        g=p[(p.method==r.method)&(p.scenario==r.scenario)&p.informative]
        score=g.groupby(["forest","a","b"]).per_record_BM.mean().groupby(level="forest").mean().mean()
        assert abs(score-r.BM)<1e-10
    for f in ["Caparu","Mocoa"]:
        assert f in set(p.forest)
    v=pd.read_csv(HERE/"forest_variation_predictions.csv.gz")
    assert all(r.forest not in r.donor_sites_used.split("|") and len(r.donor_sites_used.split("|"))==r.donor_sites
               for r in v.itertuples())
    with Dataset(HERE/"bat_layer_sdm.nc") as ds:
        H=ds["horizontal_suitability"][:]
        layers=ds["relative_suitability"][:]
        sums=layers.sum(axis=2)
        assert np.array_equal(np.ma.getmaskarray(sums[:2]),np.broadcast_to(np.ma.getmaskarray(H),sums[:2].shape))
        assert np.array_equal(np.ma.getmaskarray(sums[2]),np.ma.getmaskarray(sums[3]))
        assert np.all(np.ma.getmaskarray(sums[2])|~np.ma.getmaskarray(H))
        err=float(np.ma.max(abs(sums-H)))
        assert err<2e-6 and layers.min()>=0 and layers.max()<=1
        support=pd.read_csv(HERE/"sdm_map_support.csv").set_index("species")
        assert all(H[i].count()==support.at[n,"cells"] for i,n in enumerate(ds["species"][:]))
        assert all(sums[3,i].count()==support.at[n,"trait_cells"] for i,n in enumerate(ds["species"][:]))
        heights=ds["upper_fraction_bounds"][:]
        assert np.ma.min(heights[:,:,1]-heights[:,:,0])>=0
    print(f"{len(p)} scored pair tables, {len(fits)} GLS cross-checks; max odds error {max_gap:.2g}; map sum error {err:.2g}")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
