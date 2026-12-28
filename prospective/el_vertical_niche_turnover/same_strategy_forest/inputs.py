"""Read the archived database and recover audited strategy labels from frozen COMBINE sources."""
import argparse
import hashlib
import io
import subprocess
import zipfile
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PAPER = ROOT / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript"
PAIR = PAPER / "all_pair_layer_transfer"
ARCHIVE = "prospective/voice_vegetation_validation/database_replay/inputs/batter_vertical_db_v1.zip"
DB_REV = "298377978b880bc19ebdc5b19aa80eb09d5fea6d"
DB_SHA = "3b3fa6acf702a7445ba1e6297ae200a192f3200b9a45b1fc711716d5380a81d8"
KEY = ["iucn2020_binomial","phylacine_binomial","order"]
FOOD = ["dphy_plant","dphy_vertebrate","dphy_invertebrate"]
FIELDS = ["foraging_stratum",*FOOD]
PINS = ["14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200"]


def write(df, name):
    df.to_csv(HERE / (name+".csv"),index=False,float_format="%.10g",lineterminator="\n")


def database():
    raw = subprocess.check_output(["git","-C",str(ROOT),"cat-file","blob",DB_REV+":"+ARCHIVE])
    assert hashlib.sha256(raw).hexdigest()==DB_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        return tuple(pd.read_csv(z.open(n+".csv")) for n in ("layer_counts","species"))


def extract(paths):
    tables=[]
    for path,pin in zip(paths,PINS):
        raw=Path(path).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==pin
        t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
        assert not t.duplicated(KEY).any()
        tables.append(t.set_index(KEY).sort_index())
    a,b=tables
    assert a.index.equals(b.index)
    a,b=a.reset_index(),b.reset_index()
    a["species"]=a.phylacine_binomial.str.strip().str.lower().str.replace(r"[\s_]+","_",regex=True)
    a=a[a.order.str.lower()=="chiroptera"]
    field,_=database()
    a=a[~a.species.duplicated(keep=False) & a.species.isin(field.species)].copy()
    skip={"","na","n/a","nan","none","null","unknown","not recognised","not recognized","not available","-"}
    keep=a.foraging_stratum.isin(["A","Ar","G","S"])
    split=pd.Series(False,index=a.index)
    for col in FIELDS:
        flags=b.loc[a.index,col].str.strip().str.lower()
        keep &= ~flags.isin(skip)&~flags.str.contains("imput",regex=False)
        split |= flags.str.contains("split from",regex=False)
    for col in FOOD:
        a[col]=pd.to_numeric(a[col],errors="coerce")
    keep &= a[FOOD].ge(0).all(axis=1)&a[FOOD].le(100).all(axis=1)&a[FOOD].sum(axis=1,min_count=3).sub(100).abs().lt(1e-6)
    a["split_source"]=split
    write(a.loc[keep,["species",*FIELDS,"split_source"]].sort_values("species"),"reported_strategy")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("reported")
    parser.add_argument("sources")
    args=parser.parse_args()
    extract([args.reported,args.sources])
