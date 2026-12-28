"""Compare the same dyads in two disjoint pairs of forests, fitted on the same seven forests."""
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from paired_change import CALL, CONTROL, EXTERNAL, MatchedTable, OUT, contrasts, make_predictor, normal_grid, training, write

SIDES = ["original","additional"]
MODELS = ["BM",CONTROL,CALL]


def moments(fits, frame, forests, dyads):
    names = sorted(set(dyads.a)|set(dyads.b))
    query = pd.concat([frame[frame.forest==s].drop_duplicates("species").set_index("species").loc[names]
                       for s in forests],ignore_index=True)
    lookup = {name:i for i,name in enumerate(names)}
    ids = [(lookup[a],lookup[b]) for a,b in dyads.itertuples(index=False)]
    return {m:dict(zip(dyads.itertuples(index=False,name=None),contrasts(fit,query,ids))) for m,fit in fits.items()}


def main():
    field,k = training()
    count = field.set_index(["forest","condition","species"])
    d = pd.read_csv(OUT/"predictions.csv.gz").query("setting=='primary' and holdout=='two_forests' and model=='BM'")
    cols = ["a","b","s1","s2","c1","c2"]
    original = d.loc[~d.s1.isin(EXTERNAL)&~d.s2.isin(EXTERNAL),cols]
    additional = d.loc[d.s1.isin(EXTERNAL)&d.s2.isin(EXTERNAL),cols]
    joined = original.merge(additional,on=["a","b"],suffixes=("_orig","_add"))
    keys = ["s1_orig","s2_orig","s1_add","s2_add"]
    nodes,weights = normal_grid()
    rows = []
    for quartet,g in joined.groupby(keys):
        train = field[~field.forest.isin(quartet)]
        assert len(set(quartet))==4 and train.forest.nunique()==7
        fits = {"BM":make_predictor(train,k,"BM"),
                CONTROL:make_predictor(train,k,"canopy_traits",profile_column="profile"),
                CALL:make_predictor(train,k,"canopy_traits",profile_column="profile",profile_traits=["log_PF"])}
        dyads = g[["a","b"]].drop_duplicates()
        outputs = [moments(fits,field,ss,dyads) for ss in (quartet[:2],quartet[2:])]
        for row in g.itertuples():
            tables = []
            for s1,s2,c1,c2 in [(row.s1_orig,row.s2_orig,row.c1_orig,row.c2_orig),(row.s1_add,row.s2_add,row.c1_add,row.c2_add)]:
                obs = [count.loc[(s,c,t)] for s,c in [(s1,c1),(s2,c2)] for t in [row.a,row.b]]
                tab = MatchedTable(obs)
                assert len(tab.x)>1
                tables.append(tab)
            for m in MODELS:
                for side,tab,mus in zip(SIDES,tables,outputs):
                    mean,sd = mus[m][row.a,row.b]
                    loss,brier,*_ = tab.score(mean,sd,nodes,weights)
                    rows.append((*quartet,row.a,row.b,row.c1_orig,row.c2_orig,row.c1_add,row.c2_add,side,m,loss,
                                 brier if all(t.can_reverse for t in tables) else np.nan))
    d = pd.DataFrame(rows,columns=keys+["a","b","c1_orig","c2_orig","c1_add","c2_add","side","model","log_loss","reversal_brier"])
    write(d,"quartet_predictions.csv.gz")
    by_combo = d.groupby(keys+["a","b","side","model"])[["log_loss","reversal_brier"]].mean().reset_index()
    scores = by_combo.groupby(["a","b","side","model"])[["log_loss","reversal_brier"]].mean().reset_index()
    write(scores,"quartet_dyads.csv")
    summary = []
    for metric in ["log_loss","reversal_brier"]:
        for m in ["BM",CONTROL]:
            pivot = scores.pivot(index=["a","b"],columns=["side","model"],values=metric).dropna()
            gains = [pivot[side,m]-pivot[side,CALL] for side in SIDES]
            for side,gain in zip(SIDES,gains):
                summary.append((metric,m,side,len(gain),pivot[side,m].mean(),pivot[side,CALL].mean(),
                                gain.mean(),(gain>1e-12).sum(),(gains[1]-gains[0]).mean()))
    write(pd.DataFrame(summary,columns=("metric baseline side dyads baseline_loss call_loss improvement "
                                        "improved_dyads gain_additional_minus_original").split()),"quartet_scores.csv")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
