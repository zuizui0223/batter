"""Reconstruct the primary contrast scores, held-pair forecasts and saved map invariants."""
import json

import numpy as np
import pandas as pd
from netCDF4 import Dataset

from analysis import HERE, SEEDS, SITES, phylogeny, roster


def main():
    score=pd.read_csv(HERE/"rank_null.csv")
    checks=0
    for diet in [100,50]:
        fields=roster(diet).set_index(["forest","species"])
        pairs=pd.read_csv(HERE/f"pair_inventory_{diet}.csv")
        fresh=[]
        for r in pairs.itertuples():
            a,b=fields.loc[(r.forest,r.a)],fields.loc[(r.forest,r.b)]
            def odds(s):
                n=s.high+s.low
                t=min(30,n)/n
                return ((s.high*t+.5)/(s.low*t+.5))/s.effort_ratio
            gap=np.log(odds(a)/odds(b))
            correct=(1+np.sign(gap)*np.sign(a.AR-b.AR))/2
            assert abs(gap-r.observed)<1e-6 and correct==r.agreement
            if r.forest not in SITES and not {r.a,r.b}&SEEDS:
                fresh.append((r.forest,r.a,r.b,correct))
            checks+=1
        actual=pd.DataFrame(fresh,columns=["f","a","b","rank"])
        s=score.query("diet==@diet and min_n==5 and ar_source=='AR' and comparison=='independent'").iloc[0]
        assert len(actual)==s.pair_forests and len(actual[["a","b"]].drop_duplicates())==s.pairs
        assert np.isclose(actual.groupby("f")["rank"].mean().mean(),s.accuracy)
    # Refit every strictly held primary pair using an explicit coefficient design and GLS.
    cv=pd.read_csv(HERE/"transfer_predictions.csv").query("diet==100 and min_n==5 and scorable and fold=='forest_and_pair'")
    K=phylogeny()
    data=roster().dropna(subset=["height"])
    err=0
    for r in cv.itertuples():
        tr=data[(data.forest!=r.forest)&(~data.species.isin([r.a,r.b]))]
        te=data[data.forest==r.forest].set_index("species").loc[[r.a,r.b]]
        N=1.5*K.loc[tr.species,tr.species].to_numpy()+np.diag(tr.noise)
        N+=np.asarray(pd.get_dummies(tr.forest),float)@np.asarray(pd.get_dummies(tr.forest),float).T
        for model in ["BM","wing","interaction"]:
            names=["intercept","z"]+([] if model=="BM" else ["x"])+(["xz"] if model=="interaction" else [])
            def basis(frame):
                return frame.assign(intercept=1.,xz=frame.x*frame.z)[names].to_numpy()
            X=basis(tr)
            F=basis(te)
            invx=np.linalg.solve(N,X)
            beta=np.linalg.solve(X.T@invx+np.diag([1/9]+[4]*(len(names)-1)),invx.T@tr.y)
            pred=F@beta+1.5*K.loc[te.index,tr.species].to_numpy()@np.linalg.solve(N,tr.y-X@beta)
            err=max(err,abs(pred[0]-pred[1]-getattr(r,model)))
    assert err<1e-8
    with Dataset(HERE/"plant_forest_layers.nc") as nc:
        s=nc["relative_suitability"][:]
        H=nc["horizontal_score"][:]
        assert np.all(np.ma.getmaskarray(s)==np.ma.getmaskarray(H)[None,None])
        mass=float(np.ma.max(abs(s.sum(1)-H[None])))
        assert mass<2e-6
        q=nc["upper_fraction_predictive_bounds"][:]
        upper=s[:,1]/H[None]
        assert np.ma.all(q[:,0]<=upper) and np.ma.all(upper<=q[:,1])
        support=pd.read_csv(HERE/"map_support.csv")
        assert np.array_equal(H.count(axis=0).ravel(),support.species_mapped)
        report=dict(observed_pair_site_comparisons_reconstructed=checks,strict_primary_forecast_refits=3*len(cv),
                    max_refit_discrepancy=err,netcdf_max_abs_layer_sum_error=mass,
                    species_cells=int(H.count()),cells=int((support.species_mapped>0).sum()))
    (HERE/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(report)


if __name__=="__main__":
    main()
