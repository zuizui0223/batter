"""Read public GEDI V3 profiles for a representative GPS cell or the full campaign extent."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import tiledb

PANELS=["hypsignathus","phyllostomus_2023"]
SOURCE="s3://dog-ext--gedidb--gedi-l2-l4-v003/array_uri"
# TileDB stores profile labels starting at index 1. RH label 98 is attribute 99.
FIELDS=["shot_number","rh_99","dz","sensitivity","degrade_flag","l2a_quality_flag_rel3","l2b_quality_flag_rel3"]
PROFILE=[f"pavd_z_{i}" for i in range(1,13)]
CFG={"vfs.s3.endpoint_override":"https://s3.gfz.de","vfs.s3.region":"eu-central-1","vfs.s3.scheme":"https",
     "vfs.s3.use_virtual_addressing":"false","vfs.s3.no_sign_request":"true","vfs.s3.connect_timeout_ms":"12000",
     "vfs.s3.request_timeout_ms":"90000","vfs.s3.max_parallel_ops":"6","sm.compute_concurrency_level":"4",
     "sm.io_concurrency_level":"8","py.init_buffer_bytes":"1048576"}


def fetch(panel,cache,all_cells=False):
    bat=pd.read_csv(cache/(panel+".csv"),usecols=["location-long","location-lat","individual-local-identifier","timestamp","ground-speed"])
    bat=bat.dropna().query("2 <= `ground-speed` <= 60").copy()
    bat["col"]=np.floor(bat["location-long"]*20).astype(int)
    bat["row"]=np.floor(bat["location-lat"]*20).astype(int)
    blocks=(bat.groupby(["row","col"])["individual-local-identifier"].agg(["nunique","size"])
            .sort_values(["nunique","size"],ascending=False,kind="stable"))
    row,col=blocks.index[0]
    # 0.05-degree cell plus 300 m edge buffer. Heights never select the cell.
    t=pd.to_datetime(bat.timestamp,utc=True).astype("int64")//86400000000000
    bounds=[row/20-.003,(row+1)/20+.003,col/20-.003,(col+1)/20+.003]
    stem=panel
    if all_cells:
        stem=panel+"_all"
        bounds=[bat["location-lat"].min()-.003,bat["location-lat"].max()+.003,
                bat["location-long"].min()-.003,bat["location-long"].max()+.003]
    cfg=tiledb.Config(CFG)
    with tiledb.scope_ctx(cfg):
        with tiledb.open(SOURCE) as ar:
            j=ar.query(attrs=FIELDS+PROFILE,coords=True).multi_index[
                bounds[0]:bounds[1],bounds[2]:bounds[3],int(t.min()-365):int(t.max()+365)]
    df=pd.DataFrame(j)
    assert not df.shot_number.duplicated().any()
    out=cache/(stem+"_gedi.parquet")
    df.to_parquet(out,index=False)
    info={"n":len(df),"row":int(row),"col":int(col),"sha256":hashlib.sha256(out.read_bytes()).hexdigest()}
    (cache/(stem+"_cell.json")).write_text(json.dumps(info))
    print(panel,"downloaded profiles",len(df),flush=True)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    ap.add_argument("panel",choices=PANELS)
    ap.add_argument("--all-cells",action="store_true")
    a=ap.parse_args()
    fetch(a.panel,a.cache,a.all_cells)
