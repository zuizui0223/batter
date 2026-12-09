"""Independent invariants for aggregate scores, resource predictions and held-forest exclusion."""
import json
from itertools import product

import numpy as np
import pandas as pd

from reversals import HERE, MODELS, covariance, panel, opposite
from matched_forests import greater
from resource_model import evaluate


def main():
    rows = pd.read_csv(HERE/"forest_pair_predictions.csv").query("diet == 50 and min_n == 5")
    assert not rows.duplicated(["f","g","a","b"]).any()
    q = rows.dropna(subset=["reversal"])
    assert len(q)==156 and q.reversal.sum()==45 and len(rows)-len(q)==5
    summary = pd.read_csv(HERE/"reversal_summary.csv").query("diet==50 and min_n==5 and subset=='all'").iloc[0]
    assert np.isclose(q.groupby(["f","g"]).reversal.mean().mean(),summary.reversal_rate)
    scored = q[q.scorable]
    for model in MODELS:
        brier = ((scored[model]-scored.reversal)**2).groupby([scored.f,scored.g]).mean().mean()
        assert np.isclose(brier,summary[model+"_brier"])
    obs = panel(50,5).set_index(["forest","species"])
    for r in q.query("posterior>=.95 and reversal==1").itertuples():
        for cap,col in [(False,r.posterior),(True,r.posterior_capped)]:
            a,b = [greater(obs.loc[(site,r.a)],obs.loc[(site,r.b)],cap) for site in [r.f,r.g]]
            assert abs(col-(a+b-2*a*b))<.006
    for corr in [-.75,0,.75]:
        assert np.isclose(opposite(np.zeros(2),np.array([[1,corr],[corr,1]])),np.arccos(corr)/np.pi)

    catches=pd.read_csv(HERE/"salto_captures.csv").set_index("species")
    assert catches[["low","middle","high"]].sum().tolist()==[473,437,290]
    cells=pd.read_csv(HERE/"amana_matched_cells.csv")
    assert len(cells)==360 and len(cells[cells.high.isna()])==120
    assert cells.dropna(subset=["high"])[["low","high"]].sum().tolist()==[645,260]
    food=pd.read_csv(HERE/"salto_diet_genus.csv").set_index("species")
    assert food.all_interactions.sum()==324
    bounds=pd.read_csv(HERE/"resource_rank_bounds.csv")
    for r in bounds.itertuples():
        a,b=[food.loc[s] for s in [r.a,r.b]]
        signs=[]
        for u,l in product([.00001,.5,.99999],repeat=2):
            def ratio(w):
                return (w.cecropia*u+w.ficus*(1-u))/(w.vismia*l+w.piper*(1-l))
            signs.append(np.sign(ratio(a)-ratio(b)))
        expect="switch_possible" if min(signs)<0<max(signs) else "a_above" if min(signs)>0 else "b_above"
        assert expect==r.ranking
    assert json.loads((HERE/"resource_model_status.json").read_text())["scored_rows"]==0

    # A synthetic arithmetic test, never included as ecological evidence.
    sp=covariance().index[:4]
    c=pd.DataFrame([dict(forest=f"f{i}",species=k,low=7+j,high=2+i+j,effort_ratio=1.,AR=5+j*.3,
                         plant=100,height=12+3*i,log_resource_ratio=.1*i*j,diet_source="external")
                    for i in range(6) for j,k in enumerate(sp)])
    meta,pred=evaluate(c,covariance())
    assert meta["scored_rows"]>0 and pred.train_forests.eq(4).all()
    assert pred.filter(regex="_p$").apply(lambda s:s.between(0,1).all()).all()
    # A test forest supplying the diet weights cannot count as an independent target.
    withheld=c.copy()
    withheld["diet_source"]="f0"
    _,p=evaluate(withheld,covariance())
    assert len(p)>0
    assert not (p.get("f",pd.Series(dtype=str)).eq("f0")|p.get("g",pd.Series(dtype=str)).eq("f0")).any()
    print("Verified source totals, unobserved strata, held-forest scores, rank probabilities, diet bounds and eligibility.")


if __name__=="__main__":
    main()
