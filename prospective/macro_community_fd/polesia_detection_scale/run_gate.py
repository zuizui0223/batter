"""Recover public Polesia source and recompute fixed-cell native profile support only."""
import hashlib,importlib.util,io,json,os,subprocess
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
LEGACY=ROOT.parent/"gedi_trait_macro_sdm"
spec=importlib.util.spec_from_file_location("fixed_context",ROOT/"european_response_partition/scale_context/run.py")
scale=importlib.util.module_from_spec(spec);spec.loader.exec_module(scale)
scale.GRAINS=(1,2,5,10)
OUT=Path("polesia_source_gate.json")
DRYAD="https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.kd51c5bj3/download"
OUTER_HASH="c0453f9e9bc1b5c1546660e7f47a5320d9fbccb732d353c455df36b52b02e56d"
INNER_HASH="3b2a99c2b0c76932a18a46148237c35d4bb36b363bac39f251e3b3dd24ba5fe7"
RDA_HASH="58e2e2f99e5961a4f6daffadec4cf7799dd744d1cbf9379e13c9a24ba0b0ecff"

def sha(b):return hashlib.sha256(b).hexdigest()
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("POLESIA_GATE="+json.dumps(o,allow_nan=False),flush=True)
def member(z,name):
    found=[x for x in z.namelist() if Path(x).name==name]
    assert len(found)==1,(name,len(found))
    assert z.getinfo(found[0]).file_size<64*1024**2
    return z.read(found[0])

def original_source(o):
    rec={"url":DRYAD,"doi":"10.5061/dryad.kd51c5bj3","status":"START"}
    try:
        with requests.get(DRYAD,stream=True,timeout=(20,90),headers={"Accept-Encoding":"identity","User-Agent":"batter-public-science/1.0"}) as req:
            rec.update(http_status=req.status_code,content_type=req.headers.get("Content-Type",""))
            if req.status_code in (401,403):
                rec["status"]="STOP_ACCESS";return rec
            req.raise_for_status()
            b=bytearray()
            for chunk in req.iter_content(1024*1024):
                b.extend(chunk)
                if len(b)>40*1024**2:raise ValueError("outer archive byte cap")
        rec.update(outer_bytes=len(b),outer_sha256=sha(b),outer_matches_original=sha(b)==OUTER_HASH)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert sum(x.file_size for x in z.infolist())<100*1024**2
            assert z.testzip() is None
            inner=member(z,"species_occurence_activity.zip")
        rec["inner_sha256"]=sha(inner);assert sha(inner)==INNER_HASH
        with zipfile.ZipFile(io.BytesIO(inner)) as z:
            assert sum(x.file_size for x in z.infolist())<100*1024**2
            assert z.testzip() is None
            data=member(z,"spOccupancy-data-1km.rda")
        rec["rda_sha256"]=sha(data);assert sha(data)==RDA_HASH
        rec["status"]="SOURCE_BYTES_VERIFIED"
        # Read only aggregate data structure; never upload responses or coordinates.
        import rdata
        local=Path("polesia_private_source.rda")
        local.write_bytes(data)
        obj=rdata.read_rda(local)
        def schema(v,depth=0):
            if depth<2 and isinstance(v,dict):
                return {"type":"dict","fields":{str(k):schema(a,depth+1) for k,a in v.items()}}
            return {"type":type(v).__name__,"shape":list(v.shape) if hasattr(v,"shape") else None,
                    "length":len(v) if isinstance(v,(list,tuple)) else None}
        rec["rda_schema"]={str(k):schema(v) for k,v in obj.items()}
        rec["status"]="SOURCE_READY"
        local.unlink(missing_ok=True)
    except Exception as e:
        rec.update(status="STOP_SOURCE_OR_QC",error_type=type(e).__name__,error=str(e)[:180].replace("https://","[remote]/"))
    finally:
        Path("polesia_private_source.rda").unlink(missing_ok=True)
    return rec

def environment(o):
    p=LEGACY/"POLESIA_GEDI_GRID_REQUEST_V1.json";raw=p.read_bytes()
    assert sha(raw)=="14e3dc1d12a17ea1ed155790e6ac558f58f7a6a40746b2702ec228ed4f365b22"
    coords=np.asarray(json.loads(raw),dtype=np.int64)
    assert coords.shape==(160,2) and len(np.unique(coords,axis=0))==160
    threshold=Transformer.from_crs(4326,6933,always_xy=True).transform(0,51.6)[1]
    assert np.all((coords[:,1]+1)*1000<=threshold)
    proc=subprocess.run(["gh","api","repos/zuizui0223/batter/actions/artifacts/15072056242/zip"],
                        capture_output=True,check=True,timeout=120)
    archive=proc.stdout
    assert sha(archive)=="a2ab0adeb9fbadba34e3f6345c48916ee457bd4a34561d465116a0b8e7cc3bdb"
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert z.testzip() is None
        gb=member(z,"cell_gedi_profiles.csv.gz")
    assert sha(gb)=="f39a3b5cfe9effd759fb6270527786530cd91464f0b11172b33eb8a546a71c87"
    g=pd.read_csv(io.BytesIO(gb),compression="gzip")
    assert len(g)==160 and not g.duplicated(["cell_x","cell_y"]).any()
    u=pd.DataFrame(coords,columns=["cell_x","cell_y"])
    g=u.merge(g,on=["cell_x","cell_y"],validate="one_to_one")
    assert len(g)==160
    eligible=g.gedi_support.astype(str).str.lower().eq("true").to_numpy()
    assert eligible.sum()==142
    native=scale.fetch_gvsm(coords,o);arr=scale.integrate(coords,native,o)
    valid=eligible.copy();rows={}
    for grain in scale.GRAINS:
        m=np.isfinite(arr[grain][0])&np.isfinite(arr[grain][1])
        valid&=m
        v=coords[valid]
        rows[str(grain)]={"gvsm_cells":int(m.sum()),"gvsm_and_gedi_at_grain":int((m&eligible).sum()),
                          "nested_common_cells":int(valid.sum()),"blocks25":len(np.unique(v//25,axis=0)),
                          "blocks50":len(np.unique(v//50,axis=0))}
    o["environment_gate"]={"status":"COMPLETE_ENVIRONMENT_ONLY","gedi_source_cells":len(coords),
        "gedi_eligible_cells":int(eligible.sum()),"gedi_archive_sha256":sha(archive),"gedi_grid_sha256":sha(gb),
        "nested_context_support":rows,"note":"candidate environment cells, not verified usable survey histories"}

def main():
    o={"status":"START","scope":"source and environmental coverage only; no ecological score"}
    save(o)
    try:
        environment(o)
    except Exception as e:
        o["environment_gate"]={"status":"STOP","error_type":type(e).__name__,"error":str(e)[:180].replace("https://","[remote]/")}
    save(o)
    o["source_gate"]=original_source(o)
    o["status"]="COMPLETE_SOURCE_GATE" if o["source_gate"]["status"]=="SOURCE_READY" else "SOURCE_STOP"
    save(o)

if __name__=="__main__":main()
