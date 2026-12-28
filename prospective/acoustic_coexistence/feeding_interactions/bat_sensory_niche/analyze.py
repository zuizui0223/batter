"""Conditional tests for a bat's attack layer and other bats' recorded feeding cues."""
from argparse import ArgumentParser
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import gammaln, logsumexp
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from prepare_events import fg_data, sabah_data, get_files, COMPLEX
from marker import acquire, annotations
from score import BASE, Matched, describe, predict, train


def read_sources(cache):
    get_files(cache)
    acquire(cache)
    fg, fg_refs, _ = fg_data(cache)
    sb, sb_refs, _ = sabah_data(cache)
    no, no_refs, _, _ = annotations(cache)
    return {"Nouragues": (fg, set(fg_refs)), "Sabah": (sb, set(sb_refs)-{COMPLEX}),
            "Marker": (no, set(no_refs))}


def unique_taxon_file(raw):
    return raw.groupby(["site","layer","file"]).species.transform("nunique").eq(1)


def cue_windows(raw, roster, focal, lag):
    raw = raw.copy()
    raw["single"] = unique_taxon_file(raw)
    keys = ["bout", "species", "file"]
    raw["file"] = raw.file.astype(str)
    focal = focal.drop(columns=["t"],errors="ignore").merge(raw[keys+["t"]],on=keys,
                                                             validate="one_to_one")
    raw_groups = dict(tuple(raw.groupby("bout")))
    parts = []
    for bout, focal_group in focal.groupby("bout",sort=False):
        g = raw_groups[bout].sort_values("t")
        eligible = g[g.single & ~g.ambiguous & g.species.isin(roster)]
        for species, subset in focal_group.groupby("species"):
            foreign = eligible[eligible.species != species]
            tt = subset.t.to_numpy("datetime64[s]").astype("int64")
            result = subset.copy()
            for col, source in [("eligible_files",foreign),("cue",foreign[foreign.buzz.eq(1)])]:
                times = source.t.to_numpy("datetime64[s]").astype("int64")
                result[col] = np.searchsorted(times,tt-lag)-np.searchsorted(times,tt-60)
            # Check one window per species/bout with literal timestamp filtering.
            a = result.iloc[len(result)//2]
            prev = foreign[(foreign.t >= a.t-pd.Timedelta(seconds=60))
                           & (foreign.t < a.t-pd.Timedelta(seconds=lag))]
            assert (a.eligible_files,a.cue)==(len(prev),prev.buzz.sum())
            parts.append(result)
    frame = pd.concat(parts,ignore_index=True)
    assert len(frame)==len(focal) and (frame.cue<=frame.eligible_files).all()
    assert (frame.eligible_files<=frame.others).all()
    return frame


def score_cues(sources):
    fg_sb = pd.read_csv(OUT.parent/"pass_features.csv.gz",dtype={"file":str})
    norway = pd.read_csv(OUT.parent/"marker_pass_features.csv.gz",dtype={"file":str})
    focal = pd.concat([fg_sb[fg_sb.seconds.eq(60)&fg_sb.roster.eq("exact")],
                       norway[norway.landscape.eq("Marker")]],ignore_index=True)
    scores, coverage, local = [], [], []
    for lag in (0,15):
        windows = {}
        for place,(raw,roster) in sources.items():
            if place=="Marker":
                raw = raw[raw.layer.eq("ground")]
            windows[place] = cue_windows(raw,roster,focal[focal.landscape.eq(place)],lag)
        for label in (["all","single"] if lag==0 else ["all"]):
            panels = {}
            for place, frame in windows.items():
                f = frame if label=="all" else frame[frame.one_taxon_file]
                p = Matched(f,"cue",BASE+["overlap","eligible_files"])
                panels[place] = p
                for layer, sub in p.sets.groupby("layer"):
                    coverage.append(dict(place=place,layer=layer,guard=lag,focal=label,
                                         **describe(sub),exposed_records=int((f.layer.eq(layer)&f.cue.gt(0)).sum())))
                if place=="Nouragues" and lag==0:
                    for level in ("night","site"):
                        for key in p.sets[level].unique():
                            held = p.sets[level].eq(key)
                            test = p.select(held)
                            local.append(dict(focal=label,level=level,held=key,**describe(test[3]),
                                              **predict(test,train(p.select(~held)))))
            for source, p in panels.items():
                model = train(p.select())
                for target, q in panels.items():
                    if source==target:
                        continue
                    test = q.select()
                    scores.append(dict(source=source,target=target,guard=lag,focal=label,
                                       **describe(test[3]),**predict(test,model)))
    pd.DataFrame(scores).to_csv(OUT/"feeding_cue_transfer.csv",index=False,float_format="%.10g")
    pd.DataFrame(coverage).to_csv(OUT/"feeding_cue_support.csv",index=False)
    pd.DataFrame(local).to_csv(OUT/"feeding_cue_local.csv",index=False,float_format="%.10g")


def layer_counts(sources):
    rows = []
    for place in ["Nouragues","Marker"]:
        raw, roster = sources[place]
        g = raw.copy()
        g["hour"] = g.t.dt.floor("h")
        if place=="Marker":
            g = g[g.layer.isin(["45m","95m"])].copy()
            both = g.groupby("hour").layer.transform("nunique").eq(2)
            g = g[both].copy()
            g["site"] = "met_tower"
        g["single"] = unique_taxon_file(g)
        g = g[~g.ambiguous & g.species.isin(roster)].copy()
        g["level"] = np.where(g.layer.isin(["above","95m"]),"upper","lower")
        for label, d in [("single",g[g.single]),("all",g)]:
            counts = d.groupby(["site","night","hour","species","level"]).buzz.agg(["size","sum"])
            cells = counts.unstack("level",fill_value=0).reindex(
                columns=pd.MultiIndex.from_product([["size","sum"],["lower","upper"]]),fill_value=0)
            cells.columns = ["lower","upper","buzz_lower","buzz_upper"]
            rows.append(cells.reset_index().assign(place=place,files=label))
    return pd.concat(rows,ignore_index=True)


def conditional_cells(cells):
    # Conditional hypergeometric likelihood for buzzes among all detections.
    def choose(n,k):
        return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
    out = []
    for r in cells.itertuples():
        buzz = r.buzz_lower+r.buzz_upper
        low, high = max(0,buzz-r.lower), min(buzz,r.upper)
        if low==high:
            continue
        k = np.arange(low,high+1)
        mass = choose(r.upper,k)+choose(r.lower,buzz-k)
        out.append((r.site,r.night,r.species,k,mass,r.buzz_upper))
    return out


def ll(cells, beta):
    return sum(kobs*beta-logsumexp(mass+beta*k)+logsumexp(mass)
               for _,_,_,k,mass,kobs in cells)


def coefficient(cells):
    result = minimize_scalar(lambda b: -ll(cells,b)+0.5*(b/1.5)**2,
                             bounds=(-12,12),method="bounded")
    assert result.success
    return result.x


def score_layers(tables):
    scores = []
    def record(files, kind, source, target, a, b):
        item = dict(files=files,validation=kind,source=source,target=target,train_sets=len(a),
                    test_sets=len(b),test_nights=len({r[1] for r in b}),test_taxa=len({r[2] for r in b}))
        if a and b:
            beta = coefficient(a)
            item.update(upper_lower_OR=np.exp(beta),gain_per_table=ll(b,beta)/len(b))
        scores.append(item)
    for label, obj in tables.groupby("files"):
        parts = {p:conditional_cells(v) for p,v in obj.groupby("place")}
        for place, a in parts.items():
            record(label,"local",place,place,a,a)
            other = next(p for p in parts if p!=place)
            record(label,"landscape",place,other,a,parts[other])
            for index, kind in [(0,"tower"),(1,"night")]:
                for key in sorted({r[index] for r in a}):
                    record(label,kind,place,key,[r for r in a if r[index]!=key],[r for r in a if r[index]==key])
    pd.DataFrame(scores).to_csv(OUT/"attack_layer_scores.csv",index=False,float_format="%.10g")


def main(cache):
    sources = read_sources(cache)
    table = layer_counts(sources)
    table.to_csv(OUT/"attack_layer_counts.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    summary = table.groupby(["place","files","site","species"])[["lower","upper","buzz_lower","buzz_upper"]].sum()
    summary.to_csv(OUT/"attack_layer_species.csv")
    score_layers(table)
    score_cues(sources)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("cache",type=Path)
    with threadpool_limits(1):
        main(parser.parse_args().cache)
