"""Aggregate identical target tables across donor choices, then across forest endpoints."""
import numpy as np
import pandas as pd

from common import KEY, OUT, site_scores, write


def settings(frame):
    zero = frame[frame.number==0].set_index(KEY)
    one = frame[frame.number==1].copy()
    # Selection uses a static forest trait. Name order deterministically resolves exact ties.
    choices = one[["s1","s2","donors","profile_dist"]].drop_duplicates()
    def selected(opts):
        return opts.sort_values(["profile_dist","donors"]).drop_duplicates(["s1","s2"])
    def choose(data,opts):
        return data.merge(selected(opts),on=["s1","s2","donors","profile_dist"],validate="many_to_one")
    regular = [("zero",zero.reset_index()),("one",one),("two",frame[frame.number==2]),
               ("nearest",choose(one,choices))]
    donor_names = sorted(one.donors.unique())
    omit = []
    for donor in donor_names:
        limited = one[one.donors!=donor]
        omit += [(f"one_without_{donor}",limited),
                 (f"nearest_without_{donor}",choose(limited,choices[choices.donors!=donor]))]
    selected_keys = pd.MultiIndex.from_frame(selected(choices)[["s1","s2","donors"]])
    choices["selected"] = pd.MultiIndex.from_frame(choices[["s1","s2","donors"]]).isin(selected_keys)
    return regular+omit,choices


def summarize(draws):
    raw = pd.read_csv(OUT/f"held_{draws}.csv.gz")
    assert not raw.duplicated(KEY+["donors"]).any()
    for k,n in [(0,1),(1,6),(2,15)]:
        assert raw.loc[raw.number==k].groupby(KEY).size().eq(n).all()
    groups, choices = settings(raw)
    if draws==1024:
        write(choices,"selection.csv")
    summaries, locations, detail = [],[],[]
    for metric,suffix in [("crps",""),("brier","_brier")]:
        by_scope = {}
        for scope,g in groups:
            x = g.groupby(KEY)[["control"+suffix,"call"+suffix]].mean()
            x.columns = ["control","call"]
            by_scope[scope] = x
        for scope,x in by_scope.items():
            ref = by_scope["zero"]
            assert x.index.equals(ref.index)
            data = x.copy()
            data["interaction_gain"] = x.control-x.call
            data["call_gain_vs_zero"] = ref.call-x.call
            data["control_gain_vs_zero"] = ref.control-x.control
            data["change_in_interaction_gain"] = data.interaction_gain-(ref.control-ref.call)
            if scope.startswith("nearest"):
                compare = by_scope[scope.replace("nearest","one",1)]
            elif scope=="two":
                compare = by_scope["one"]
            else:
                compare = ref
            data["gain_vs_comparator"] = compare.call-x.call
            fields = list(data)
            data = data.reset_index()
            sites = site_scores(data,fields)
            counts = {f+"_wins":(sites[f]>1e-12).sum() for f in fields[2:]}
            summaries.append(dict(draws=draws,metric=metric,scope=scope,forests=len(sites),tables=len(data),
                                  dyads=len(data[["a","b"]].drop_duplicates()),**sites.mean().to_dict(),**counts))
            locations.append(sites.reset_index().assign(draws=draws,metric=metric,scope=scope))
            if metric=="crps" and scope in ["zero","one","two","nearest"]:
                detail.append(data.assign(draws=draws,scope=scope))
    return pd.DataFrame(summaries),pd.concat(locations,ignore_index=True),pd.concat(detail,ignore_index=True)


def main():
    results = [summarize(n) for n in [1024,2048]]
    for frame,name in zip(zip(*results),["local_summary.csv","local_forests.csv.gz","local_targets.csv.gz"]):
        write(pd.concat(frame,ignore_index=True),name)


if __name__=="__main__":
    main()
