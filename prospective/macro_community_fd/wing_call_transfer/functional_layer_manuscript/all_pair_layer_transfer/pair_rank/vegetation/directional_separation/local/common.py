"""Inputs, fold-independent weights, and score exports for the regional experiment."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from separation import ATLANTIC, HERE, KEY, VEGETATION, inputs, make_predictor, weights
from analysis import counted


def write(frame, name):
    compression = {"method":"gzip","mtime":0} if name.endswith(".gz") else None
    frame.to_csv(OUT/name,index=False,float_format="%.12g",lineterminator="\n",compression=compression)


def fits(train, kernel):
    return [make_predictor(train,kernel,"canopy_traits",profile_column="profile",profile_traits=inter)
            for inter in [(),("log_PF",)]]


def site_scores(data, metrics):
    dyads = data.groupby(["s1","s2","a","b"])[metrics].mean()
    edges = dyads.groupby(["s1","s2"]).mean().reset_index()
    ends = pd.concat([edges[[s,*metrics]].rename(columns={s:"forest"}) for s in ["s1","s2"]])
    sites = ends.groupby("forest")[metrics].mean()
    assert np.allclose(sites.mean(),weights(data)@data[metrics].to_numpy())
    return sites
