"""Fetch the original, pinned tracking files and terrain inputs into a private local cache."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
GPS=HERE.parent/"gps_reference_planes"
sys.path.insert(0,str(GPS))
from wall_to_wall import faburl


def cached(url,path):
    if not path.exists():
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        temp=path.with_suffix(path.suffix+".partial")
        temp.write_bytes(r.content)
        temp.replace(path)
    return path


def main(cache):
    cache.mkdir(parents=True,exist_ok=True)
    sources=json.loads((GPS/"sources.json").read_text())["sources"]
    terrain=set()
    for s in sources:
        if s["id"] not in ["hypsignathus","phyllostomus_2023"]:continue
        f=cached(s["url"],cache/(s["id"]+".csv"))
        raw=f.read_bytes()
        if s.get("expected_bytes")!=len(raw):raise ValueError("Unexpected source length")
        if s["id"]=="phyllostomus_2023":
            assert hashlib.sha256(raw).hexdigest()=="e45fb6fee5514668deca646ba386dd850c3fcfe3ea2087698992f3c89924c6de"
        else:
            assert hashlib.sha256(raw).hexdigest()=="e1e7c19818616e76890dd59f0160b25eca5d9adef6df01ee1903d49bca92b5c5"
        xy=pd.read_csv(f,usecols=s["xy"]).dropna()
        for x,y in np.floor(xy).astype(int).drop_duplicates().itertuples(index=False,name=None):
            terrain.add(faburl(y,x))
    for url in sorted(terrain):
        cached(url,cache/url.split("/")[-1])
    cached("https://cdn.proj.org/us_nga_egm08_25.tif",cache/"us_nga_egm08_25.tif")
    receipts=(GPS/"wall_to_wall_receipts.json").read_text()
    for name in [u.split("/")[-1] for u in terrain]+["us_nga_egm08_25.tif"]:
        assert hashlib.sha256((cache/name).read_bytes()).hexdigest() in receipts,name


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    main(ap.parse_args().cache)
