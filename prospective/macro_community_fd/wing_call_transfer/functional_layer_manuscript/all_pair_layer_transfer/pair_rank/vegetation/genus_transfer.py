"""Score congeners with their full genus and focal forest(s) excluded from all fitting."""
import pandas as pd
from threadpoolctl import threadpool_limits

from followup import NEITHER, coverage
from profiles import OUT, write
from structure_sdm import training
from validate_profiles import aggregate, evaluate

MODELS = ["BM",NEITHER,"call_interaction"]
KEYS = ["holdout","forest","condition","a","b","model"]


def main():
    panel,kernel = training()
    panel = panel.assign(vegetation=panel.profile)
    genera = panel.species.str.split("_").str[0]
    counts = panel.assign(genus=genera).groupby(["forest","condition","genus"]).size()
    supported = sorted(set(counts[counts>=2].index.get_level_values("genus")))
    res = [evaluate(panel,kernel,"held_genus",True,models=MODELS,excluded_genus=g) for g in supported]
    novel = pd.concat([d for d in res if not d.empty],ignore_index=True).set_index(KEYS).sort_index()
    full = pd.read_csv(OUT/"full_trait_predictions.csv.gz").query("scenario=='all_traits'")
    same = full[full.a.str.split("_").str[0] == full.b.str.split("_").str[0]].set_index(KEYS).sort_index()
    same = same[same.index.get_level_values("model").isin(MODELS+["flat"])]
    assert same.index.is_unique and same.index.equals(novel.index)
    assert (same[["donor_forests","donor_sign","observed_sign"]]==novel[["donor_forests","donor_sign","observed_sign"]]).all().all()
    same = same.assign(scenario="forest_only")
    all_rows = pd.concat([novel,same]).reset_index()
    write(novel.reset_index(),"genus_predictions.csv.gz")
    sites,summary = aggregate(all_rows,[("call_interaction",NEITHER),("call_interaction","BM")])
    cov = coverage(all_rows)
    cov["genera"] = [all_rows[(all_rows.holdout==r.holdout)&(all_rows.scenario==r.scenario)].a.str.split("_").str[0].nunique()
                     for r in cov.itertuples()]
    write(cov,"genus_coverage.csv")
    write(sites,"genus_forests.csv")
    write(summary,"genus_contrasts.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
