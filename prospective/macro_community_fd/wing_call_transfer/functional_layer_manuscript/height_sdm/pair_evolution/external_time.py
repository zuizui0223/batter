"""Validate 3D pair forecasts against an independent forest's matched tower/night/hour records."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

HERE = Path(__file__).resolve().parent
WINDOWS = HERE.parents[2]/"foraging_transfer/lagged_activity/recording_checked/paired_windows.csv.gz"


def main():
    field = pd.read_csv(WINDOWS).query("landscape == 'Nouragues'")
    pairs = pd.read_csv(HERE/"map_pairs.csv")
    assert not field.duplicated(["station","date","hour","species"]).any()
    assert len(field[["station","date","hour"]].drop_duplicates()) == 124
    records = []
    for (station,night),part in field.groupby(["station","date"]):
        for layer in ["low","high"]:
            table = part.pivot(index="hour",columns="species",values=layer)
            assert table.notna().all().all()
            if len(table)<4:
                continue
            for a,b in combinations(sorted(table.columns),2):
                x,y = table[a],table[b]
                coverage = min(x.sum(),y.sum())
                if coverage>=5:
                    records.append(dict(station=station,night=night,layer=layer,a=a,b=b,
                                        minimum_detections=coverage,hours=len(x),
                                        temporal_overlap=np.minimum(x/x.sum(),y/y.sum()).sum()))
    rows = pd.DataFrame(records)
    rows.to_csv(HERE/"external_time_windows.csv",index=False,float_format="%.9g")
    results = []
    for cutoff in [5,10]:
        sub = rows[rows.minimum_detections>=cutoff]
        nightly = sub.groupby(["a","b","night"]).temporal_overlap.mean()
        by_pair = nightly.groupby(["a","b"]).agg(["mean","size"]).reset_index()
        by_pair = by_pair.rename(columns={"mean":"time_overlap","size":"nights"})
        by_pair = by_pair.merge(pairs[["a","b","overlap"]],validate="one_to_one")
        by_pair["minimum"] = cutoff
        by_pair["time_separation"] = 1-by_pair.time_overlap
        eligible = by_pair[by_pair.nights>=2]
        r = (spearmanr(eligible.overlap,eligible.time_separation).statistic
             if len(eligible)>=3 and eligible.overlap.nunique()>1 and eligible.time_separation.nunique()>1 else np.nan)
        print(f"{cutoff} detections: {len(sub)} eligible pair/tower/night/layer units; "
              f"{len(eligible)} pairs on at least two nights; descriptive Spearman r={r:.4f}")
        results.append(by_pair)
    pd.concat(results).to_csv(HERE/"external_time_pairs.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    main()
