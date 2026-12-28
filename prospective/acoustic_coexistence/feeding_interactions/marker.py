"""Independent Norwegian forest, paired tower and same-site insect-camera extension."""
from argparse import ArgumentParser
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile
import hashlib
import json
import re
import numpy as np
import pandas as pd
import requests
from threadpoolctl import threadpool_limits
from prepare_events import features
from score import Matched, absolute_data, train, predict, describe, fit
from check_support import check_windows

OUT = Path(__file__).resolve().parent
URL = "https://datadryad.org/api/v2/versions/266552/download"
FILES = {"marker_bats.csv": ("cleaed_manual.output_27.11.2023.csv",
                            "5b38a948d10488702c99bae21dd65fb511100b3b2025822c2a838e18f9313a71"),
         "marker_insects.csv": ("raw_insect_data_tidied_27112023.csv",
                               "f0dc944fccc73779dd5441510fa0a3d871baecaa87adc2aa14788ee13df3fcfb")}
NAMED = {"EPNI", "PAUR", "NYNO", "VEMU", "PIPY", "PINA", "PIPI", "BABA"}


def acquire(cache):
    cache.mkdir(parents=True, exist_ok=True)
    if not all((cache/name).exists() for name in FILES):
        response = requests.get(URL, timeout=90)
        response.raise_for_status()
        with ZipFile(BytesIO(response.content)) as archive:
            for name, (member, digest) in FILES.items():
                source = next(p for p in archive.namelist() if Path(p).name == member)
                content = archive.read(source)
                assert hashlib.sha256(content).hexdigest() == digest
                (cache/name).write_bytes(content)
    for name, (_, digest) in FILES.items():
        assert hashlib.sha256((cache/name).read_bytes()).hexdigest() == digest


def annotations(cache):
    raw = pd.read_csv(cache/"marker_bats.csv", low_memory=False)
    d = raw[raw["AUTO.ID."].ne("Noise")].copy()
    d["file"] = d["IN.FILE"]
    d["tag"] = d["MANUAL.ID"].str.strip()
    special = d.file.eq("S4U10067_20200716_232445_000_SREwLRE.wav")
    # These three exceptional annotations are documented by the field researchers.
    d.loc[special, "tag"] = "SRE__LRE"
    d.loc[special, "file"] = "S4U10067_20200716_232445_000.wav"
    index = d.file.eq("S4U08483_20200808_002648_000.wav")
    d.loc[index, "tag"] = d.loc[index,"tag"].str.replace(".B", "", regex=False)
    index = d.file.eq("MARKER-2020_20200901_230046_000.wav")
    d.loc[index, "tag"] = d.loc[index,"tag"].str.replace("BABA", "SRE", regex=False)
    d = d[d.tag.notna() & d.tag.ne("Noise")].copy()
    d["site"] = d.INDIR.str.extract(r"\\(Met[AB]|[PC]\d+)[^\\]*\\WAV", expand=False)
    assert d.site.notna().all()
    keys = ["site", "file"]
    conflict = d.groupby(keys).tag.transform("nunique") > 1
    n_conflict = d.loc[conflict, keys].drop_duplicates().shape[0]
    d = d.loc[~conflict].drop_duplicates(keys).copy()
    d["t"] = pd.to_datetime(d.DATE+" "+d.TIME)
    d["night"] = (d.t-pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")
    d["layer"] = d.site.map({"MetA":"45m","MetB":"95m"}).fillna("ground")
    d["bout"] = d.site+"_"+d.night
    d["minute_origin"] = d.t.dt.floor("10min")
    # Reject complex, guild-only and unidentified codes as species names.
    single = d.tag.str.extract(r"^(?:SRE|MRE|LRE)_([A-Z]{4})$", expand=False)
    donor = d[d.site.str.startswith("P") & single.isin(NAMED)
              & d.Fmin.gt(0) & d.Fmax.gt(d.Fmin)].assign(taxon=single)
    bands, info = {}, []
    for tax, q in donor.groupby("taxon"):
        if len(q) >= 3:
            lo, hi = q.Fmin.median(), q.Fmax.median()
            bands[tax] = [(lo, hi)]
            info.append(dict(species=tax, donor_files=len(q), low_khz=lo, high_khz=hi))
    d = d[~d.site.str.startswith("P")].copy()
    d["token"] = d.tag.str.split(r"__+")
    d = d.explode("token")
    exact = d.token.str.extract(r"^(?:SRE|MRE|LRE)_([A-Z]{4})(?:\.|$)", expand=False)
    d["species"] = exact.where(exact.isin(NAMED), "unresolved")
    d["buzz"] = d.token.str.contains(r"\.B(?:\.|$)").astype(int)
    d["ambiguous"] = (d.token.str.contains(r"\.S") & d.buzz.eq(0))
    d = d.groupby(["site","file","t","night","layer","bout","minute_origin","species"],
                  as_index=False).agg(buzz=("buzz","max"), ambiguous=("ambiguous","max"))
    receipt = dict(version_url=URL, files=FILES, raw_files_rows=len(raw),
                   conflicting_manual_file_keys_excluded=n_conflict)
    return d, bands, pd.DataFrame(info), receipt


def prep(cache):
    d, bands, registry, receipt = annotations(cache)
    tower = d[d.layer.ne("ground")].copy()
    tower["hour"] = tower.t.dt.floor("h")
    both = tower.groupby("hour").layer.nunique().loc[lambda n:n==2].sort_index()
    receipt["tower_hours_with_both"] = len(both)
    paired = pd.DataFrame({"hour":both.index})
    paired["run"] = paired.hour.diff().ne(pd.Timedelta(hours=1)).cumsum()
    tower = tower.merge(paired, on="hour",validate="many_to_one")
    tower["bout"] += "_"+tower.run.astype(str)
    ground = d[d.layer.eq("ground")].copy()
    f = features(ground,bands,"Marker",60).assign(roster="exact")
    tf = features(tower,bands,"Marker_tower",60).assign(roster="exact") if not tower.empty else pd.DataFrame()
    targets = pd.concat([f,tf],ignore_index=True)
    for group, original in [(f,ground),(tf,tower)]:
        if not group.empty:
            check_windows(original,bands,group.sample(min(70,len(group)),random_state=890))
    times = d[["site","file","t"]].drop_duplicates()
    targets = targets.merge(times,on=["site","file"],validate="many_to_one")
    insects = pd.read_csv(cache/"marker_insects.csv")
    insects["image"] = pd.to_datetime(insects.Date+" "+insects.Time,format="%m.%d.%Y %H:%M:%S")
    assert not insects.duplicated(["Site","image"]).any()
    # Pick the latest image, then reject a failed image; never carry an earlier count across it.
    insects = insects.rename(columns={"Site":"site","Count":"insects"})
    targets = pd.merge_asof(targets.sort_values("t"), insects[["site","image","insects","Viable"]].sort_values("image"),
                            left_on="t",right_on="image",by="site",direction="backward",
                            tolerance=pd.Timedelta(minutes=10))
    delta = (targets.t-targets.image).dt.total_seconds()
    targets.loc[targets.Viable.ne("Yes") | delta.ge(600), "insects"] = np.nan
    registry.to_csv(OUT/"marker_reference_bands.csv",index=False)
    (OUT/"marker_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")
    targets.to_csv(OUT/"marker_pass_features.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    return targets


def prey_test(target):
    d = target.dropna(subset=["insects"])
    scores = []
    for night in d.night.unique():
        train_rows, test_rows = d[d.night!=night], d[d.night==night]
        if train_rows.buzz.nunique()<2:
            continue
        labels, predictions = test_rows.buzz.to_numpy(), []
        for use_prey, use_overlap in [(False,False),(True,False),(True,True)]:
            def predictors(rows):
                x = absolute_data(rows,"overlap")[0]
                vals = [x[:,:-1]]
                if use_prey:
                    vals.append(np.log1p(rows.insects.to_numpy())[:,None])
                if use_overlap:
                    vals.append(x[:,-1:])
                return np.column_stack(vals)
            x, y = predictors(train_rows), train_rows.buzz.to_numpy()
            b, a = fit(x,y,np.ones(len(y))/len(y),True)
            eta = predictors(test_rows) @ b + a
            predictions.append(np.logaddexp(0,(1-2*labels)*eta).mean())
        scores.append(dict(night=night,events=len(labels),buzz=sum(labels),sites=test_rows.site.nunique(),
                           taxa=test_rows.species.nunique(),nonzero_prey=test_rows.insects.gt(0).sum(),
                           nonzero_overlap=test_rows.overlap.gt(0).sum(),base=predictions[0],
                           with_prey=predictions[1],with_prey_overlap=predictions[2]))
    pd.DataFrame(scores).to_csv(OUT/"marker_prey_scores.csv",index=False,float_format="%.10g")


def main(cache):
    acquire(cache)
    norway = prep(cache)
    extra = pd.read_csv(OUT/"pass_features.csv.gz",dtype={"file":str})
    all_data = pd.concat([norway,extra[extra.seconds.eq(60)&extra.roster.eq("exact")]],ignore_index=True)
    matched, incidence, support, proximity = [], [], [], []
    sets = {}
    for place,f in all_data.groupby("landscape"):
        # A sparse tower may have no comparable feeding and nonfeeding observations.
        eligible = f.groupby(["block","species"]).buzz.nunique().max()==2
        panel = Matched(f,"overlap") if eligible else None
        sets[place] = panel
        for (site,layer),q in f.groupby(["site","layer"]):
            matched_sets = panel.sets[panel.sets.site.eq(site)&panel.sets.layer.eq(layer)] if panel else None
            support.append(dict(landscape=place,site=site,layer=layer,events=len(q),taxa=q.species.nunique(),
                                nights=q.night.nunique(),buzz=q.buzz.sum(),positive_overlap=q.overlap.gt(0).sum(),
                                sets=len(matched_sets) if panel else 0,
                                varying_sets=matched_sets.varying.sum() if panel else 0))
    for source,target in [("Nouragues","Marker"),("Marker","Nouragues"),("Sabah","Marker"),
                          ("Marker","Sabah"),("Nouragues","Marker_tower")]:
        if target not in sets:
            continue
        if sets[source] and sets[target]:
            held = sets[target].select()
            matched.append(dict(train=source,target=target,**describe(held[3]),
                                **predict(held,train(sets[source].select()))))
        a,b = (all_data[all_data.landscape.eq(k)] for k in (source,target))
        if sets[source] and sets[target]:
            smooth_donor = Matched(a,"proximity").select()
            smooth_test = Matched(b,"proximity").select()
            proximity.append(dict(train=source,target=target,**describe(smooth_test[3]),
                                  **predict(smooth_test,train(smooth_donor))))
        donor = train(absolute_data(a,"overlap"),True)
        for balance in [False,True]:
            incidence.append(dict(train=source,target=target,weighting="species" if balance else "records",
                                  events=len(b),taxa=b.species.nunique(),nights=b.night.nunique(),buzz=b.buzz.sum(),
                                  **predict(absolute_data(b,"overlap",balance),donor)))
    for name, rows in [("matched_scores",matched),("absolute_scores",incidence),("support",support),
                       ("center_sensitivity",proximity)]:
        pd.DataFrame(rows).to_csv(OUT/("marker_"+name+".csv"),index=False,float_format="%.10g")
    prey_test(norway[norway.landscape.eq("Marker")])


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("cache",type=Path)
    with threadpool_limits(1):
        main(parser.parse_args().cache)
