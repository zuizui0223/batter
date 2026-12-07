import sys, json, hashlib, csv
from pathlib import Path
import numpy as np
import requests
HERE=Path(__file__).resolve().parent
old=HERE.parents[1]/"macro_community_fd"/"wing_call_transfer"/"functional_layer_manuscript"/"gps_reference_planes"
sys.path.insert(0,str(old))
import wall_to_wall as wall
import arcgis_wall_to_wall as arc
out=Path("roeleke_surfaces");out.mkdir(exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
receipt={"status":"START","input_sources":{}}
try:
    for f,h in [("wall_to_wall.py","d2263dfad32973008b4cd595e5c8c876f1e299ef"),("arcgis_wall_to_wall.py","672a22a01f69be9c8a7a78aa3145a0c511fbd1d6")]:
        b=(old/f).read_bytes()
        assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==h
        receipt["input_sources"][f]=h
    u="https://repository.zalf.de/api/v2/resources/914/"
    rr=requests.get(u,timeout=40);rr.raise_for_status()
    d=rr.json()["resource"];assert str(d["pk"])=="914" and "download_resourcebase" in d["perms"]
    url=d["download_url"];from urllib.parse import urljoin
    rr=requests.get(urljoin("https://repository.zalf.de/",url),timeout=90);rr.raise_for_status()
    b=rr.content;assert sha(b)=="a2a3a9cc02b718e729aba4342a81d0e025c4809234b8dd6b7f88fc1ecc815186", ("source changed",sha(b))
    fs=json.loads(b)["features"];assert len(fs)==5627
    fs=sorted(fs,key=lambda f:int(f["properties"]["ogc_fid"]))
    fid=[int(f["properties"]["ogc_fid"]) for f in fs]
    xy=np.array([f["geometry"]["coordinates"][:2] for f in fs],float)
    assert len(set(fid))==5627 and np.isfinite(xy).all()
    receipt.update(source_sha256=sha(b),source_rows=len(fid),source_url=url)
    # Imported ArcGIS module patches wall.raster_join for canopy only.
    G=wall.raster_join(xy,"G",receipt)
    C=wall.raster_join(xy,"C",receipt)
    Ns=[]
    for name in ("us_nga_egm08_25.tif","us_nga_egm96_15.tif"):
        try:Ns.append(wall.geoid(xy,name,receipt))
        except Exception as e:
            receipt[name+"_stop"]=repr(e)[:400];Ns.append(np.full(len(fid),np.nan))
    Z=np.column_stack([G,C,*Ns])
    header=["fid","ground_native","ground_90m","canopy_native","canopy_90m","N08","N96"]
    with (out/"surfaces.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(header)
        for i,row in zip(fid,Z):
            w.writerow([i,*[format(v,".17g") if np.isfinite(v) else "" for v in row]])
    receipt.update(status="SAMPLED",valid=dict(zip(header[1:],map(int,np.isfinite(Z).sum(0)))),sample_sha256=sha((out/"surfaces.csv").read_bytes()))
except Exception as e:receipt.update(status="SOURCE_STOP",error=repr(e)[:500])
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False))
print(json.dumps(receipt,allow_nan=False))
