import os,sys,requests,hashlib,zipfile,io,json
from pathlib import Path
import numpy as np,pandas as pd
from pyproj import Transformer
O=Path("v10_input");O.mkdir(exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def get(url,p,expected,kind="sha256",cap=64*1024**2,headers=None):
    h=hashlib.sha256()
    with requests.get(url,headers=headers,stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        with open(p,"wb") as f:
            n=0
            for c in r.iter_content(65536):
                n+=len(c);assert n<=cap;f.write(c);h.update(c)
    b=Path(p).read_bytes()
    assert (blob(b) if kind=="blob" else sha(b))==expected,(p,"hash")
    return {"bytes":len(b),"sha256":h.hexdigest(),"git_blob":blob(b)}
R={}
if sys.argv[1]=="fetch":
    R["source"]=get("https://raw.githubusercontent.com/StrattonCh/CoupledUncoupled/9b505df58e9bf8f8c1fc029b97e8824086f42a4e/data%20prep/bc_final.rds","bc_final.rds","94be4adda2195a8a78400efa83b4a89e9c52d243","blob")
    assert R["source"]["bytes"]==837946
    R["dictionary"]=get("https://raw.githubusercontent.com/astutespruce/batamp-viz/15e2bf60d63aea0246fcec178ebd152b4164f367/ui/src/config.js",O/"config.js","cab3c375f1ea93db2582100875d7d0ac5bef4f47","blob")
    for tag,artifact,digest in [("availability",15396445256,"d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1"),("native",15572586141,"843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7")]:
        R[tag]=get(f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{artifact}/zip",tag+".zip",digest,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
        with zipfile.ZipFile(tag+".zip") as z:assert z.testzip() is None
    (O/"input_receipt.json").write_text(json.dumps(R,indent=2)+"\n")
else:
    R=json.loads((O/"input_receipt.json").read_text())
    def load(p,n):
        with zipfile.ZipFile(p) as z,np.load(io.BytesIO(z.read(n)),allow_pickle=False) as f:return {k:f[k].copy() for k in f.files}
    a=load("availability.zip","macro_fd_v51b_availability.npz");e=load("native.zip","native_environment_cache.npz")
    assert all(np.array_equal(a[k],e[k]) for k in ["row","col","region","regions"])
    assert sha(np.c_[a["row"],a["col"],a["region"]].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
    g=pd.read_csv("centers_tmp.csv");u=pd.read_csv("units_tmp.csv");p=pd.read_csv("pairs_tmp.csv",keep_default_na=False)
    assert g.grid.is_unique and u.unit.is_unique and p.unit.isin(u.unit).all() and u.grid.isin(g.grid).all() and (p.n>0).all()
    q=a["region"]==list(a["regions"]).index("North_America")
    rc=np.c_[a["row"][q],a["col"][q]]
    tiles,iv=np.unique(rc//8,axis=0,return_inverse=True);iv=iv.ravel()
    n=np.bincount(iv);v=np.stack([np.bincount(iv,weights=e["values"][q,j])/n for j in range(11)],axis=1)
    lookup={tuple(k):i for i,k in enumerate(tiles) if n[i]>=16}
    x,y=Transformer.from_crs(4269,6933,always_xy=True).transform(g.lon.to_numpy(),g.lat.to_numpy())
    tr=a["transform"];z=np.c_[(y-tr[5])/tr[4],(x-tr[2])/tr[0]]
    valid=np.isfinite(z).all(1)&g.lat.le(51.6).to_numpy()&g.lat.ge(-51.6).to_numpy()
    idx=np.full(len(g),-1,int)
    for i in np.flatnonzero(valid):
        if np.min(np.minimum(z[i]%8,8-z[i]%8))*12000>=10000:idx[i]=lookup.get(tuple(np.floor(z[i]/8).astype(int)),-1)
    keep=idx>=0
    g["height"]=np.nan;g["pavd"]=np.nan;g["block"]=-1;g["forest_cells"]=0
    g.loc[keep,"height"]=v[idx[keep],0];g.loc[keep,"pavd"]=v[idx[keep],1];g.loc[keep,"forest_cells"]=n[idx[keep]]
    _,blocks=np.unique(tiles[idx[keep]]//5,axis=0,return_inverse=True)
    g.loc[keep,"block"]=blocks.ravel()
    R["support"]={"source_rows":int(p.n.sum()),"grids":len(g),"units":len(u),"label_pair_rows":len(p),"polygon_bbox_proxy_grids":int(g.lon.notna().sum()),"in_latitude_domain":int(valid.sum()),"forest96_grids":int(keep.sum()),"forest96_blocks480":int(len(set(blocks.ravel())))}
    # Remove all coordinates and original GRTS IDs; only anonymous unit and grid numbers.
    u=u.merge(g[["grid","height","pavd","block","forest_cells"]],on="grid",validate="many_to_one")
    u.to_csv(O/"units.csv",index=False);p.to_csv(O/"paired_counts.csv",index=False)
    R["members"]={n:sha((O/n).read_bytes()) for n in ["units.csv","paired_counts.csv","config.js"]}
    (O/"input_receipt.json").write_text(json.dumps(R,indent=2)+"\n")
    print("V10_INPUT_SUPPORT="+json.dumps(R["support"]),flush=True)
