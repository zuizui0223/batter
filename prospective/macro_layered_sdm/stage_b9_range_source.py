"""B9 source-only verification of the original PHYLACINE native mapped ranges."""
import hashlib,io,json,pathlib,zipfile,subprocess
import numpy as np,pandas as pd,requests,rasterio
OUT=pathlib.Path("b9_range");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"f0c849f23a0ec812b6f7c1f7ad2ac6f85b973367"}
def save(): (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
def sha(b):return hashlib.sha256(b).hexdigest()
def gitblob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def readzip(p,h):
    b=pathlib.Path(p).read_bytes();assert sha(b)==h,p;z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None;return z
def unique(z,s):
    hits=[x for x in z.namelist() if x.endswith(s)];assert len(hits)==1,(s,hits);return hits[0]
def main():
    t=readzip("crane_physical.zip","fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09")
    b=t.read(unique(t,"primary_LSA_physical.csv"));assert sha(b)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    traits=set(pd.read_csv(io.BytesIO(b))["scientificName.iucn"].str.strip().str.lower().str.replace(" ","_"));assert len(traits)==280
    traits|=set("artibeus_fimbriatus artibeus_obscurus chiroderma_doriae micronycteris_schmidtorum platyrrhinus_lineatus platyrrhinus_recifinus tonatia_bidens uroderma_magnirostrum vampyressa_pusilla platyrrhinus_helleri".split());assert len(traits)==290
    z8=readzip("b8.zip","a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b")
    t8=json.loads(z8.read("receipt.json"));b=z8.read("phylogeny.npz");assert sha(b)==t8["output_sha256"] and t8["status"]=="TREE_READY"
    names=sorted(traits&set(np.load(io.BytesIO(b),allow_pickle=False)["names"]));assert len(names)==277
    R["status"]="ACQUIRE";save()
    p=pathlib.Path("release.zip");n=0;h=hashlib.sha256()
    with requests.get("https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip",stream=True,timeout=(20,90)) as r:
        R["http"]=r.status_code;r.raise_for_status()
        with p.open("wb") as f:
            for x in r.iter_content(1024*1024):
                n+=len(x);assert n<=110*1024**2;h.update(x);f.write(x)
    assert n==106362537 and h.hexdigest()=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
    ref="db6f0a5584ef5b0d899770d231476c6589cb16b8"
    # Release metadata is not byte-identical to pinned git metadata: use the exact V4 git blobs.
    with zipfile.ZipFile(p) as z:
        R["release_metadata_git_blob"]=gitblob(z.read(unique(z,"Data/Ranges/Spatial_metadata.csv")))
    checkout=pathlib.Path("phylacine")
    assert subprocess.check_output(["git","-C",str(checkout),"rev-parse","HEAD"],text=True).strip()==ref
    blobs={}
    for line in subprocess.check_output(["git","-C",str(checkout),"ls-tree","-r","HEAD","Data/Ranges/Current","Data/Ranges/Spatial_metadata.csv"],text=True).splitlines():
        info,path=line.split("\t",1);mode,kind,bs=info.split()
        if kind=="blob":blobs[path]=bs
    assert len([x for x in blobs if x.startswith("Data/Ranges/Current/")])==5831
    metadata="Data/Ranges/Spatial_metadata.csv"
    assert blobs[metadata]=="f2538374945f602f7c148d1a534be491895cd6e1"
    def verified(path):
        b=(checkout/path).read_bytes();assert gitblob(b)==blobs[path],path;return b
    R["status"]="PINNED_GIT_RANGE_VERIFY";save()
    if True:
        raw=verified(metadata)
        md=pd.read_csv(io.BytesIO(raw));assert len(md)==5831 and md["Binomial.1.2"].is_unique
        md=md[md["Order.1.2"]=="Chiroptera"].copy();assert len(md)==1162
        md["name"]=md["Binomial.1.2"].str.strip().str.lower()
        assert md.name.is_unique;md=md.set_index("name")
        rows=[];maps=[];kept=[];transform=None;shape=None
        for s in names:
            if s not in md.index:
                rows.append({"species":s,"status":"NO_EXACT_METADATA","cells":0});continue
            r=md.loc[s];path="Data/Ranges/Current/"+r["Binomial.1.2"]+".tif";b=verified(path)
            with rasterio.MemoryFile(b) as m:
                with m.open() as ds:
                    assert ds.count==1 and ds.crs.to_epsg()==6933 and ds.shape==(142,360)
                    if transform is None:transform=ds.transform;shape=ds.shape
                    assert ds.transform==transform
                    a=ds.read(1,masked=True);v=a.compressed();assert np.isfinite(v).all() and np.isin(v,[0,1]).all()
                    mask=(a.filled(0)==1);count=int(mask.sum());assert count==int(r["Number.Cells.Current.Range"]),s
            rows.append({"species":s,"status":"POSITIVE" if count else "ZERO","cells":count,"raster_git_blob":blobs[path]})
            if count:kept.append(s);maps.append(mask.ravel())
    assert len(rows)==277 and len(kept)>0
    pd.DataFrame(rows).to_csv(OUT/"range_support.csv",index=False)
    np.savez_compressed(OUT/"source_ranges.npz",names=np.array(kept),packed=np.packbits(np.array(maps),axis=1),shape=np.array(shape),transform=np.array(tuple(transform)[:6]),epsg=6933)
    R.update(status="RANGES_READY",candidate_taxa=277,positive_taxa=len(kept),missing=[x["species"] for x in rows if x["status"]=="NO_EXACT_METADATA"],zero=[x["species"] for x in rows if x["status"]=="ZERO"],source_commit=ref,metadata_blob=blobs[metadata],source_zip_sha256=h.hexdigest(),source_range_sha256=sha((OUT/"source_ranges.npz").read_bytes()),support_sha256=sha((OUT/"range_support.csv").read_bytes()),shape=list(shape),transform=list(tuple(transform)[:6]),total_positive_cells=int(np.array(maps).sum()));save()
if __name__=="__main__":
    try:main()
    except Exception as e:R.update(status="SOURCE_OR_SCHEMA_STOP",error_type=type(e).__name__,error=str(e)[:500]);save();raise
