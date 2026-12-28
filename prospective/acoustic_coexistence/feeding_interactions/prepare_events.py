"""Derive comparable pre-pass exposures from two primary CC-BY field archives."""
from argparse import ArgumentParser
from pathlib import Path
import hashlib
import json
import re
import numpy as np
import pandas as pd
import requests

OUT=Path(__file__).resolve().parent
REPO=OUT.parents[2]
LAG=REPO/"prospective/macro_community_fd/wing_call_transfer/foraging_transfer/lagged_activity"
BORNEO="SAFE_data_archive_Bat_Riparian_Acoustic_Struebig_Mullin_Yoh_v2_0308202.xlsx"
SOURCES={
    "Bats_Unconsolidated.csv":("https://zenodo.org/records/4265167/files/Bats_Unconsolidated.csv?download=1","2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902"),
    BORNEO:("https://zenodo.org/records/3971012/files/"+BORNEO+"?download=1","08fc9aee748bded78bbf869989f2dd6564cee01d11a861868f002571eee67ede"),
    "carajas.pdf":("https://qeios-uploads.s3.eu-west-1.amazonaws.com/publication-ancillary-files/13OC3I/supplementary-material-1.pdf","d33486923ca91999b23e7a49ec96d90a51c5bdb4ff10e3380ea84836e412e2a1")}
# PDF pages, zero-based principal-harmonic columns; multiple columns denote alternating calls.
CARAJAS={"corbre":(6,[0,1,2]),"perkap":(10,[1]),"permac":(11,[1]),"pertri":(12,[1]),
         "sacbil":(15,[0,1]),"saclep":(16,[0,1]),"ptegym":(20,[1]),
         "pterub":(21,[1]),"pteali":(22,[0])}
SABAH=["Hice","Higa","Hiri","Rhac","Rhbo","Rhse"]
COMPLEX="Rhtr/Rhfr"


def get_files(cache):
    cache.mkdir(parents=True,exist_ok=True)
    for name,(url,expected) in SOURCES.items():
        f=cache/name
        if not f.exists():
            r=requests.get(url,timeout=60);r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==expected,name
            f.write_bytes(r.content)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==expected,name


def fg_data(cache):
    import pymupdf
    refs={}
    with pymupdf.open(cache/"carajas.pdf") as pdf:
        for tax,(page,columns) in CARAJAS.items():
            doc=pdf[page-1].get_text(sort=True)
            values=[]
            for label in ("Fmin","Fmax"):
                line=next(l for l in doc.splitlines() if re.match(r"\s*"+label+r"\s+\d",l))
                means=re.findall(r"(\d+(?:\.\d+)?)\s*±",line)
                values.append([float(means[c]) for c in columns])
            refs[tax]=list(zip(*values))
    raw=pd.read_csv(cache/"Bats_Unconsolidated.csv")
    loc=pd.read_csv(LAG/"file_positions.csv.gz")
    merged=raw.merge(loc,left_on=["IN.FILE","Position_color"],right_on=["file","position"],
                     how="left",validate="many_to_one")
    assert merged.unique_match.notna().all()
    merged=merged[merged.unique_match].copy()
    merged["t"]=pd.to_datetime(merged.DATE+" "+merged.TIME,format="%d/%m/%Y %H:%M:%S")
    merged["hour"]=merged.t.dt.floor("h")
    merged[["layer","site"]]=merged.position.str.split(".",regex=False,expand=True)
    hours=pd.read_csv(LAG/"archived_hours.csv",parse_dates=["time"])
    hours[["layer","site"]]=hours.position.str.split(".",regex=False,expand=True)
    paired=hours.pivot(index=["site","time"],columns="layer",values="wav_files").dropna().reset_index()
    assert (paired[["above","below"]]>0).all().all()
    paired=paired.sort_values(["site","time"])
    paired["run"]=paired.groupby("site").time.transform(lambda v:v.diff().ne(pd.Timedelta(hours=1)).cumsum())
    merged=merged.merge(paired[["site","time","run"]],left_on=["site","hour"],right_on=["site","time"],validate="many_to_one")
    merged["night"]=(merged.t-pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")
    merged["species"]=merged.MANUAL_ID.str.lower()
    assert set(merged.buzz)=={"yes","no"}
    merged["positive"]=merged.buzz.eq("yes").astype(int)
    keys=["site","layer","run","night","t","file","species"]
    g=merged.groupby(keys,as_index=False).positive.agg(["max","min"]).reset_index(drop=False)
    if "level_0" in g: g=g.drop(columns="level_0")
    g["ambiguous"]=g["max"]!=g["min"]
    g["buzz"]=g["max"]
    g["bout"]=g.site+"_"+g.layer+"_"+g.night+"_"+g.run.astype(str)
    g["minute_origin"]=g.t.dt.floor("10min")
    return g,refs,dict(raw=len(raw),unique_position_paired_annotations=len(merged),
                       collapsed_records=len(g),conflicting_species_files=int(g.ambiguous.sum()),
                       paired_tower_hours=len(paired))


def sabah_data(cache):
    raw=pd.read_excel(cache/BORNEO,sheet_name="MasterData",header=9)
    donor=raw[raw.Type.isin(["Oil Palm","Control Oil Palm"])&raw.Buzz.eq(0)&
              raw.Av_High_freq.gt(raw.Av_Low_freq)&raw.Av_Low_freq.gt(0)]
    refs={};sizes={}
    for tax in SABAH+[COMPLEX]:
        d=donor[donor.Species_ID==tax]
        assert len(d)>0,tax
        refs[tax]=[(float(d.Av_Low_freq.median()),float(d.Av_High_freq.median()))]
        sizes[tax]=len(d)
    g=raw[raw.Type.isin(["Forest","Control Forest"])].copy()
    g["file"]=g.field_name.astype(str)
    assert g.file.is_unique
    g["t"]=pd.to_datetime(g.Date.dt.strftime("%Y-%m-%d")+" "+g.Time.astype(str))
    g["night"]=g.Date.dt.strftime("%Y-%m-%d")
    g["bout"]=g.Location+"_"+g.night+"_"+g.Visit.astype(str)
    g["minute_origin"]=g.groupby("bout").t.transform("min")
    g["site"]=g.Location
    g["layer"]="riparian_point"
    g["species"]=g.Species_ID.fillna("unresolved")
    g["buzz"]=g.Buzz.astype(int)
    g["ambiguous"]=False
    g=g[(g.t-g.minute_origin).dt.total_seconds()<600].copy()
    return g,refs,dict(raw=len(raw),forest_before_window=int(raw.Type.isin(["Forest","Control Forest"]).sum()),
                       forest_first_ten_minutes=len(g),donor_nonbuzz_band_counts=sizes)


def spectral_similarity(a,b):
    # Maximum interval intersection/union across reference search-call types.
    jaccard=max(max(0,min(x2,y2)-max(x1,y1))/(max(x2,y2)-min(x1,y1))
                for x1,x2 in a for y1,y2 in b)
    distance=min(abs(np.log2(np.sqrt(x1*x2)/np.sqrt(y1*y2))) for x1,x2 in a for y1,y2 in b)
    return jaccard,2**(-6*distance)


def history_counts(times, focal, span):
    return np.searchsorted(times,focal,side="left")-np.searchsorted(times,focal-span,side="left")


def features(g,refs,landscape,span,include_fmqcf=False):
    order=sorted(refs)
    ij=np.array([[spectral_similarity(refs[s],refs[t]) if s!=t else (0,0)
                 for t in order] for s in order])
    tables=[]
    for key,grp in g.sort_values("t").groupby("bout"):
        times=grp.t.to_numpy("datetime64[s]").astype("int64")
        focal=grp.species.isin(refs)&~grp.ambiguous&(times>=times.min()+span)
        if not focal.any():continue
        h=grp.loc[focal,["file","bout","site","layer","night","t","minute_origin","species","buzz"]].copy()
        tt=times[focal]; ident=np.array([order.index(s) for s in h.species])
        file_times=times[~grp.file.duplicated()]
        total=history_counts(file_times,tt,span)
        hist=np.column_stack([history_counts(times[grp.species==s],tt,span) for s in order])
        own=hist[np.arange(len(h)),ident]
        h["all_files"]=total;h["own"]=own;h["others"]=hist.sum(1)-own
        h["overlap"]=(hist*ij[ident,:,0]).sum(1);h["proximity"]=(hist*ij[ident,:,1]).sum(1)
        if include_fmqcf:
            eligible=(grp.species.eq("unresolved") & grp.Call_type.eq("FMQCF") &
                      grp.Av_Low_freq.gt(0) & grp.Av_High_freq.gt(grp.Av_Low_freq))
            other=grp.loc[eligible]
            prior_times=times[eligible]
            left=np.searchsorted(prior_times,tt-span,side="left")
            right=np.searchsorted(prior_times,tt,side="left")
            h["others"]+=right-left
            intervals=list(zip(other.Av_Low_freq,other.Av_High_freq))
            for tax in h.species.unique():
                where=h.species.eq(tax).to_numpy()
                scores=[spectral_similarity(refs[tax],[band]) for band in intervals]
                sums=np.vstack([np.zeros(2),np.asarray(scores).reshape(-1,2)]).cumsum(axis=0)
                delta=sums[right[where]]-sums[left[where]]
                h.loc[where,"overlap"]+=np.maximum(0,delta[:,0])
                h.loc[where,"proximity"]+=np.maximum(0,delta[:,1])
        offset=(h.t-h.minute_origin).dt.total_seconds()
        h["elapsed"]=offset/600
        h["block"]=h.bout+"_"+h.minute_origin.dt.strftime("%Y%m%d%H%M")
        h["one_taxon_file"]=h.file.map(grp.groupby("file").species.nunique()).eq(1)
        tables.append(h.drop(columns=["minute_origin","t"]))
    f=pd.concat(tables,ignore_index=True).assign(landscape=landscape,seconds=span)
    assert f.overlap.ge(0).all() and (f.overlap<=f.others+1e-8).all()
    return f


def main(cache):
    get_files(cache)
    guiana,fg,fg_info=fg_data(cache);borneo,sb,sb_info=sabah_data(cache)
    bands=[];tables=[]
    for place,g,ref in [("Nouragues",guiana,fg),("Sabah",borneo,sb)]:
        for name,intervals in ref.items():
            for lo,hi in intervals:
                assert 0<lo<hi
                bands.append((place,name,lo,hi))
        for span in [60,30,120]:
            exact={k:v for k,v in ref.items() if k!=COMPLEX}
            tab=features(g,exact,place,span).assign(roster="exact")
            tables.append(tab)
            if span==60 and place=="Sabah":
                tables.append(features(g,ref,place,span).assign(roster="with_complex"))
                for roster,bands_used in [("exact_FMQCF",exact),("complex_FMQCF",ref)]:
                    tables.append(features(g,bands_used,place,span,True).assign(roster=roster))
    pd.DataFrame(bands,columns=["landscape","species","low_khz","high_khz"]).to_csv(OUT/"reference_bands.csv",index=False)
    allrows=pd.concat(tables,ignore_index=True)
    allrows.to_csv(OUT/"pass_features.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    receipt={"Nouragues":fg_info,"Sabah":sb_info,"sources":SOURCES}
    (OUT/"source_receipt.json").write_text(json.dumps(receipt,indent=2),encoding="utf8")
    print(receipt)
    print(allrows.groupby(["landscape","roster","seconds"]).buzz.agg(["size","sum"]))


if __name__=="__main__":
    parser=ArgumentParser();parser.add_argument("cache",type=Path)
    main(parser.parse_args().cache)
