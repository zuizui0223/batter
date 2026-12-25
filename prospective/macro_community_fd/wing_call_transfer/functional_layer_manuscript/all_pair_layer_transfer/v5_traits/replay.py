"""Recover the frozen V5 roster in a private cache; do not export animal IDs or coordinates."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
from io import BytesIO
import json
from pathlib import Path
import pickle
import subprocess
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
COMMIT = "d40ebf93d6a5b4b91443b67296ab17c0138d61be"
GPS_DIR = "prospective/gps_3d_transition"
REF_DIR = "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/gps_reference_planes"
ANIMAL_URL = "https://datarepository.movebank.org/server/api/core/bitstreams/245d9c8c-8d79-46b4-9f6f-fb4e2a4087e3/content"


def code(cache):
    cache.mkdir(exist_ok=True,parents=True)
    root = subprocess.check_output(["git","rev-parse","--show-toplevel"],cwd=HERE,text=True).strip()
    archived = subprocess.check_output(["git","archive","--format=zip",COMMIT,GPS_DIR,REF_DIR],cwd=root)
    with ZipFile(BytesIO(archived)) as z:
        z.extractall(cache)
    sys.path.insert(0,str(cache/GPS_DIR))
    import v5_acc_conditional as v5
    return v5


def morphology():
    response=requests.get(ANIMAL_URL,timeout=120)
    response.raise_for_status()
    assert md5(response.content).hexdigest()=="2d0a9de5564c0547657d8f83bdebce6d"
    f=pd.read_csv(BytesIO(response.content),dtype={"animal-id":str,"tag-id":str})
    f["forearm_mm"]=pd.to_numeric(f["animal-comments"].str.extract(r"(?i)forearm length:\s*([\d.]+)\s*mm")[0])
    assert len(f)==63 and f["animal-id"].is_unique
    assert f["forearm_mm"].notna().all() and f["animal-mass"].notna().all()
    return f.set_index("animal-id")


def prep(cache):
    v5=code(cache)
    receipt=json.loads((cache/GPS_DIR/"V5_ACC_CONDITIONAL_RECEIPT.json").read_text(encoding="utf8"))
    chunks={z["start"]:z["sha256"] for k in ["original","additional"] for z in receipt["acceleration"][k]["chunks"]}
    raw_get=v5.wall.get
    def cached_get(url,timeout=120):
        path=cache/("public_"+sha256(url.encode()).hexdigest())
        if not path.exists():
            path.write_bytes(raw_get(url,timeout))
        return path.read_bytes()
    v5.wall.get=cached_get
    reader=v5.read_chunk
    def cached_chunk(i,start,end):
        path=cache/f"ACC_{start}_{end}"
        if path.exists():
            raw=path.read_bytes()
        else:
            _,_,_,raw=reader(i,start,end)
            assert sha256(raw).hexdigest()==chunks[start]
            path.write_bytes(raw)
        assert sha256(raw).hexdigest()==chunks[start]
        return i,start,end,raw
    v5.read_chunk=cached_chunk
    g=v5.gps_source()
    with ThreadPoolExecutor(max_workers=2) as ex:
        acc=ex.submit(v5.decode)
        sr={}
        env=ex.submit(v5.v2.prep,"eidolon",sr)
        original, by, diagnostics=acc.result()
        print("Verified ACC",diagnostics["expanded_unique_bursts"],flush=True)
        d,status=env.result()
    assert status=="READY", (status,sr.get("terrain",{}))
    assert sr["height_reference_diagnostics"]["exact_counts"]==json.loads((cache/GPS_DIR/"v2_eidolon_receipt.json").read_text())["height_reference_diagnostics"]["exact_counts"]
    assert len(d["ids"])==2102 and len(set(d["ids"]))==35
    keys,_,_=v5.state_keys(g,by)
    C,F,joined=v5.join(d,keys)
    assert joined==receipt["expanded_environment_support"],(joined,receipt["expanded_environment_support"])
    fm=morphology()
    assert set(d["ids"])<=set(fm.index)
    # Require a match on original animal and tag as well as species.
    for entry in g["events"]:
        assert entry["who"] in fm.index and str(fm.loc[entry["who"],"tag-id"])==entry["tag"]
    with (cache/"V5_inputs.pkl").open("wb") as fp:
        pickle.dump((d,C,F,fm),fp)
    print("Exact V5 roster recovered",int(F.sum()),len(set(d["ids"][F])),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    prep(ap.parse_args().cache.resolve())
