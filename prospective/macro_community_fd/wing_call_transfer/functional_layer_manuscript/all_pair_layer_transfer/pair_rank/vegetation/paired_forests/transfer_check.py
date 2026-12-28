"""Separate changes of evaluation support from removal of more training forests."""
import pandas as pd

from paired_change import CALL, CONTROL, EXTERNAL, OUT, training, write
from summarize import contrasts, PAIR

KEYS = ["s1","s2","c1","c2","a","b","model"]


def direction(g):
    coef = -g.null_standardized_change*g.delta_log_frequency*g.delta_profile
    fp = g.assign(score=coef).groupby(PAIR).score.mean().groupby(["s1","s2"]).mean().reset_index()
    ends = pd.concat([fp.rename(columns={s:"forest"})[["forest","score"]] for s in ["s1","s2"]])
    return ends.groupby("forest").score.mean().mean()


def main():
    data = pd.read_csv(OUT/"predictions.csv.gz").query("setting=='primary'")
    full = data[data.holdout=="two_forests"]
    ext = data[data.holdout=="five_together"]
    same = full[full.s1.isin(EXTERNAL)&full.s2.isin(EXTERNAL)]
    for panel in [same,ext]:
        assert not panel.duplicated(KEYS).any()
    one,two = [v.set_index(KEYS).sort_index() for v in [same,ext]]
    assert one.index.equals(two.index)
    columns = ["can_reverse","reversal_direction","feasible_tables","null_standardized_change","delta_profile"]
    assert one[columns].equals(two[columns])
    scores,env,delete = [],[],[]
    for label,g in [("all_pairs_nine_train",full),("external_pairs_nine_train",same),("external_pairs_six_train",ext)]:
        _,sc,_,_ = contrasts(g,{"stage":label})
        scores.append(sc[(sc.weight=="forest")&(sc.model==CALL)])
        d = g[g.model==CALL]
        contrasts_env = d[["s1","s2","delta_profile"]].drop_duplicates().delta_profile.abs()
        contrasts_call = d[["a","b","delta_log_frequency"]].drop_duplicates().delta_log_frequency.abs()
        env.append((label,len(contrasts_env),len(contrasts_call),*contrasts_env.quantile([0,.5,1]),
                    *contrasts_call.quantile([0,.5,1]),direction(d)))
        for s in sorted(set(d.s1)|set(d.s2)):
            cut = d[(d.s1!=s)&(d.s2!=s)]
            delete.append((label,s,len(cut),direction(cut)))
    write(pd.concat(scores,ignore_index=True),"transfer_losses.csv")
    write(pd.DataFrame(env,columns=("stage forest_pairs dyads min_abs_profile median_abs_profile max_abs_profile "
                                    "min_abs_logfreq median_abs_logfreq max_abs_logfreq signed_stat").split()),"transfer_support.csv")
    write(pd.DataFrame(delete,columns="stage omitted_forest tables signed_stat".split()),"forest_influence.csv")
    field,_ = training()
    field = field.set_index(["forest","condition","species"])
    focal = full[(full.a=="artibeus_lituratus")&full.b.isin(["carollia_perspicillata","uroderma_bilobatum"])]
    focal = focal[focal.model==CALL].copy()
    for f in [1,2]:
        for name in ["a","b"]:
            idx = pd.MultiIndex.from_frame(focal[[f"s{f}",f"c{f}",name]])
            counts = field.reindex(idx)
            assert counts.records.notna().all()
            for col in ["high","records"]:
                focal[f"{name}{f}_{col}"] = counts[col].to_numpy(dtype=int)
    write(focal,"focal_dyads.csv")


if __name__=="__main__":
    main()
