"""MD4R exact full PHYLACINE source raster census, no outcome fit."""
import hashlib,io,json,sys,zipfile,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from rasterio.io import MemoryFile
p,oldzip,out=map(Path,sys.argv[1:4]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def git(*a):return subprocess.check_output(["git","-C",str(p),*a],text=True)
assert git("rev-parse","HEAD").strip()=="db6f0a5584ef5b0d899770d231476c6589cb16b8"
paths={}
for l in git("ls-tree","-r","HEAD","Data/Ranges/Current","Data/Ranges/Spatial_metadata.csv").splitlines():
    a,b=l.split("\t",1);mode,kind,h=a.split()
    if kind=="blob":paths[b]=h
assert sum(x.startswith("Data/Ranges/Current/") for x in paths)==5831
meta="Data/Ranges/Spatial_metadata.csv"
assert paths[meta]=="f2538374945f602f7c148d1a534be491895cd6e1"
def verify(name):
    b=(p/name).read_bytes();assert blob(b)==paths[name],name;return b
m=pd.read_csv(io.BytesIO(verify(meta)));assert len(m)==5831 and m["Binomial.1.2"].is_unique
m=m.loc[m["Order.1.2"].eq("Chiroptera")].copy();assert len(m)==1162
names=[];maps=[];rows=[];tf=None
for _,r in m.iterrows():
    literal=r["Binomial.1.2"];s=literal.strip().lower().replace(" ","_")
    path="Data/Ranges/Current/"+literal+".tif";b=verify(path)
    with MemoryFile(b) as mem,mem.open() as ds:
        assert ds.count==1 and ds.crs.to_epsg()==6933 and ds.shape==(142,360)
        if tf is None:tf=tuple(ds.transform)[:6]
        assert tuple(ds.transform)[:6]==tf
        v=ds.read(1,masked=True);assert np.isin(v.compressed(),[0,1]).all()
        x=np.asarray(v.filled(0)==1).ravel()
    n=int(x.sum());expect=r["Number.Cells.Current.Range"]
    status="POSITIVE" if n and n==expect else "ZERO" if n==0 and n==expect else "COUNT_MISMATCH"
    rows.append({"species":s,"family":r["Family.1.2"].strip().lower(),"cells":n,"expected":None if pd.isna(expect) else int(expect),"status":status,"raster_blob":paths[path]})
    if status=="POSITIVE":names.append(s);maps.append(x)
a=np.array(maps,bool);assert len(names)==1141 and len(set(names))==1141 and (a.sum(0)>0).sum()==15206
assert sha(oldzip.read_bytes())=="2840ee598d8436baa010829bf639498928d01675d2925daf72fbeb2a0a8be60e"
with zipfile.ZipFile(oldzip) as z:
    assert z.testzip() is None;b=z.read("source_ranges.npz")
    assert sha(b)=="71c9b92f4058dd4fb89486d57bb7c5d4a109ceff267898ed3ff637dce6f2b0f8"
    with np.load(io.BytesIO(b),allow_pickle=False) as q:
        assert np.array_equal(q["shape"],[142,360]) and np.array_equal(q["transform"],tf)
        b0=np.unpackbits(q["packed"],axis=1)[:,:142*360].astype(bool);n0=list(q["names"])
        assert set(n0)<=set(names)
        assert np.array_equal(b0,a[[names.index(s) for s in n0]])
pd.DataFrame(rows).to_csv(out/"range_support.csv",index=False)
np.savez_compressed(out/"all_ranges.npz",names=np.array(names),packed=np.packbits(a,axis=1),shape=np.array([142,360]),transform=np.array(tf),epsg=6933)
r={"status":"FULL_RANGE_READY","verified_rasters":len(rows),"positive_taxa":len(names),"occupied_cells":int((a.sum(0)>0).sum()),"incidences":int(a.sum()),"old_replay_taxa":len(n0),"old_replay_exact":True,"source_commit":"db6f0a5584ef5b0d899770d231476c6589cb16b8","metadata_blob":paths[meta],"hashes":{s:sha((out/s).read_bytes()) for s in ["range_support.csv","all_ranges.npz"]}}
(out/"receipt.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r))
