"""G17: fixed, outcome-aware landscape profile diagnostic; no true-height or causal inference."""
import sys, json, sqlite3, hashlib, zipfile, math
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from pyproj import Transformer

ZIP, FIELD, COORDS, OUT = map(Path, sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
dbpath=OUT.parent/"g17.sqlite"
DB_SHA="28e01e4a41abbb4244cefa304a57204d3f98a4d7df4b2a76fe436ebb03151afc"
with zipfile.ZipFile(ZIP) as z:
    assert z.testzip() is None and z.namelist()==["batter_vertical_db_v3.sqlite"]
    h=hashlib.sha256()
    with z.open(z.namelist()[0]) as src,dbpath.open("wb") as dst:
        while (b:=src.read(2**20)):
            h.update(b);dst.write(b)
    assert h.hexdigest()==DB_SHA
reg={f:"Amazon-Guiana" for f in ["Amana","BDFFP","Caparu","Catuaba","Madre_Selva","Mocoa","Paracou","Pinkaiti","Rio_Itaya"]}
reg.update({f:"Atlantic" for f in ["RioDoce","Paranapiacaba","SaltoMorato"]})
omit=["Amana","Catuaba","Pinkaiti","Paracou"]
checks=0; maxerr=0.
def eq(a,b,tol=1e-8):
    global checks,maxerr
    a,b=np.asarray(a),np.asarray(b)
    assert a.shape==b.shape
    e=float(np.max(np.abs(a-b))) if a.size else 0.
    checks+=a.size;maxerr=max(maxerr,e)
    assert e<tol,(e,a,b)
with sqlite3.connect(dbpath.resolve().as_uri()+"?mode=ro",uri=True) as db:
    assert db.execute("pragma quick_check").fetchone()==("ok",)
    assert db.execute("pragma user_version").fetchone()==(3,)
    epsg,shape,aff=db.execute("select epsg,shape_json,affine_json from grid_geometry where grid='gedi'").fetchone()
    assert epsg==6933
    shape=json.loads(shape); a,b,c,d,e,f=json.loads(aff)[:6]
    assert abs(b)<1e-10 and abs(d)<1e-10 and a>0 and e<0
    cols=["p"+str(k) for k in range(16)]
    ncols=["n"+str(k) for k in range(16)]
    native=pd.read_sql_query("select row,col,region,parent_id,"+",".join(cols+ncols)+" from foliage_native",db)
    assert len(native)==167361 and not native.duplicated(["row","col"]).any()
    assert native.row.between(0,shape[0]-1).all() and native.col.between(0,shape[1]-1).all()
    assert np.isfinite(native[cols]).all().all() and (native[cols]>=0).all().all()
    native["x"]=c+a*(native.col+.5)
    native["y"]=f+e*(native.row+.5)
    source_rows=pd.read_sql_query("select * from macro_sources where name='gedi_absolute_profiles.npz'",db).to_dict("records")
coords=pd.read_csv(COORDS).set_index("forest")
assert coords.index.is_unique and set(reg)<=set(coords.index)
tr=Transformer.from_crs(4326,6933,always_xy=True)
raw=pd.read_csv(FIELD)
assert len(raw)==594
assert not raw.duplicated(["method","forest","condition","species"]).any()
def profile(radius,bands,mincell):
    out={}
    for site in reg:
        r=coords.loc[site]; x,y=tr.transform(r.lon,r.lat)
        v=native[(native.x-x)**2+(native.y-y)**2<=radius**2*1e6].copy()
        count_all=len(v); cols1=cols[:bands]
        v=v[v[cols1].sum(axis=1)>0]
        X=v[cols1].to_numpy(float)
        cell={"n":len(v),"n_all":count_all,"radius_km":radius,"bands":bands,
              "eligible":bool(len(v)>=mincell),"lat":float(r.lat),"lon":float(r.lon),
              "x":x,"y":y,"grid_regions":sorted(v.region.unique().tolist()),"parent_count":int(v.parent_id.nunique())}
        if len(v):
            tot=X.sum(axis=1); p=X/tot[:,None]; z=np.sqrt(p); m=z.mean(axis=0)
            eq(p.sum(axis=1),np.ones(len(p)))
            H=float(((z-m)**2).sum(axis=1).mean()/2)
            eq(H,(1-float(m@m))/2)
            assert -1e-12<=H<=.5+1e-12
            # Independent explicit pair identity for the same cells.
            ds=((z[:,None,:]-z[None,:,:])**2).sum(axis=2)
            eq(H,float(ds.mean()/4))
            cell.update(H=H,z=m.tolist(),density_mean=X.mean(axis=0).tolist(),
                        density_total_mean=float(tot.mean()),density_total_sd=float(tot.std()),
                        closest_center_km=float(np.sqrt(((v.x-x)**2+(v.y-y)**2).min())/1000),
                        minimum_band_shots=int(v[ncols[:bands]].min().min()))
        out[site]=cell
    return out
def hav(f,g):
    r,s=coords.loc[f],coords.loc[g]
    lat1,lat2=np.deg2rad([r.lat,s.lat]); dl=np.deg2rad(r.lon-s.lon)
    h=np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dl/2)**2
    return float(6371*2*np.arcsin(np.sqrt(min(1,h))))
def contrasts(profiles,cut,cap,exclusions):
    a=raw[(raw.method=="capture") & raw.forest.isin([f for f in reg if profiles[f]["eligible"] and f not in exclusions]) &
          (raw.records>=cut) & raw.tree_match.astype(str).str.lower().eq("true") &
          (raw.effort_ratio>0)].copy()
    a=a[a.high.notna()&a.low.notna()&(a.high>=0)&(a.low>=0)&(a.high+a.low==a.records)]
    assert np.all(a.high%1==0) and np.all(a.low%1==0)
    n=np.minimum(a.records,30) if cap else a.records
    h=n*a.high/a.records+.5;l=n*a.low/a.records+.5
    a["y"]=np.log(h/l/a.effort_ratio);a["var"]=1/h+1/l
    p=[]
    for (f,cond),v in a.groupby(["forest","condition"]):
        assert v.effort_ratio.nunique()==1
        for u,w in combinations(v.sort_values("species").itertuples(),2):
            p.append({"forest":f,"region":reg[f],"condition":cond,"a":u.species,"b":w.species,"gap":u.y-w.y,"var":u.var+w.var})
    if not p:return pd.DataFrame()
    p=pd.DataFrame(p).groupby(["region","forest","a","b"],as_index=False)[["gap","var"]].mean()
    edges=[]
    for (r,s,t),v in p.groupby(["region","a","b"]):
        if len(v)<3:continue
        for u,w in combinations(v.sort_values("forest").itertuples(),2):
            f,g=u.forest,w.forest
            cf,cg=coords.loc[f],coords.loc[g]
            hf,hg=profiles[f],profiles[g]
            edge={"region":r,"a":s,"b":t,"pair":s+"|"+t,"f":f,"g":g,
                  "y":abs(u.gap-w.gap),"distance":np.log1p(hav(f,g)/500),
                  "canopy":abs(cf.canopy-cg.canopy)/5,"cover":abs(cf.wood_fraction-cg.wood_fraction)/.2,
                  "sampling":np.sqrt(u.var+w.var),"H":(hf["H"]+hg["H"])/2,
                  "P":float(np.linalg.norm(np.array(hf["z"])-hg["z"])/np.sqrt(2))}
            edges.append(edge)
    return pd.DataFrame(edges)
models={"P0":[],"B":["distance","canopy","cover","sampling"],"H":["distance","canopy","cover","sampling","H"],
        "P":["distance","canopy","cover","sampling","P"],"HP":["distance","canopy","cover","sampling","H","P"]}
def fit_predict(train,test,names):
    X=train[names].to_numpy(float);y=train.y.to_numpy(float)
    # Equal weight per distinct training species pair; intercept per pair.
    w=1/train.groupby("pair").pair.transform("size").to_numpy(float)
    center=(X*w[:,None]).sum(axis=0)/w.sum()
    sd=np.sqrt(((X-center)**2*w[:,None]).sum(axis=0)/w.sum())
    sd=np.where(sd>1e-12,sd,1)
    X=(X-center)/sd
    xx=pd.DataFrame(X,columns=names,index=train.index)
    xx["pair"]=train.pair
    gm=xx.groupby("pair")[names].mean();gy=train.groupby("pair").y.mean()
    xc=X-gm.loc[train.pair].to_numpy();yc=y-gy.loc[train.pair].to_numpy()
    if names:
        normal=xc.T@(w[:,None]*xc)+np.eye(len(names))
        rhs=xc.T@(w*yc);beta=np.linalg.solve(normal,rhs)
        eq(normal@beta,rhs)
    else:beta=np.array([])
    tx=(test[names].to_numpy(float)-center)/sd
    pred=np.maximum(0,gy.loc[test.pair].to_numpy()+(tx-gm.loc[test.pair].to_numpy())@beta)
    assert np.isfinite(pred).all()
    return pred,{k:float(v) for k,v in zip(names,beta)}
def evaluate(edges):
    out={}
    if edges.empty:return out
    for r,v in edges.groupby("region"):
        forests=sorted(set(v.f)|set(v.g)); fs=[];alltest=[]
        for f in forests:
            target=(v.f==f)|(v.g==f)
            train=v[~target].copy();test=v[target & v.pair.isin(train.pair)].copy()
            if test.empty:continue
            assert not ((train.f==f)|(train.g==f)).any()
            row={"forest":f,"edges":len(test),"pairs":int(test.pair.nunique()),"coefficients":{}}
            for m,names in models.items():
                pred,beta=fit_predict(train,test,names)
                test["err_"+m]=abs(test.y-pred);row["coefficients"][m]=beta
                if m=="P0":eq(pred,train.groupby("pair").y.mean().loc[test.pair].to_numpy())
            row["mae"]={m:float(test.groupby("pair")["err_"+m].mean().mean()) for m in models}
            row["gain_H"]=row["mae"]["B"]-row["mae"]["H"]
            fs.append(row);alltest.append(test[["a","b","pair"]])
        if not fs:continue
        ts=pd.concat(alltest);mae={m:float(np.mean([x["mae"][m] for x in fs])) for m in models}
        full={m:fit_predict(v,v,names)[1] for m,names in models.items()}
        comparisons={}
        for m in ["H","P","HP"]:
            gain=np.array([x["mae"]["B"]-x["mae"][m] for x in fs])
            comparisons[m]={"gain":float(gain.mean()),"relative":float(gain.mean()/mae["B"]),
               "wins":int((gain>1e-12).sum()),"score_delete_min":float(min(np.delete(gain,i).mean() for i in range(len(gain)))) if len(gain)>1 else None}
        out[r]={"forests":len(fs),"taxa":len(set(ts.a)|set(ts.b)),"pairs":int(ts.pair.nunique()),
                "unique_edges":len(v),"mae":mae,"comparisons":comparisons,"full_coefficients":full,"by_forest":fs}
    return out
specs=[("primary",48,6,8,5,True,[]),("radius24",24,6,4,5,True,[]),
       ("radius96",96,6,8,5,True,[]),("bands16",48,16,8,5,True,[]),
       ("strict",48,6,8,10,True,[]),("uncapped",48,6,8,5,False,[]),
       ("source_omission",48,6,8,5,True,omit)]
result={"db_sha256":DB_SHA,"source_rows":source_rows,"grid":{"epsg":epsg,"shape":shape,"affine":[a,b,c,d,e,f]},"arms":{}}
cache={}
for key,r,b,m,cut,cap,ex in specs:
    ck=(r,b,m)
    if ck not in cache:cache[ck]=profile(r,b,m)
    pr=cache[ck];ed=contrasts(pr,cut,cap,ex)
    result["arms"][key]={"profiles":pr,"regions":evaluate(ed),"exclusions":ex}
    if key=="primary" and not ed.empty:ed.to_csv(OUT/"primary_edges.csv",index=False)
result["checks"]=int(checks);result["maxerr"]=maxerr
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
receipt={"checks":int(checks),"maxerr":maxerr,"db_sha256":DB_SHA,"result_sha256":hashlib.sha256((OUT/"result.json").read_bytes()).hexdigest(),"grid":result["grid"],"arms":{}}
for k,a in result["arms"].items():
    receipt["arms"][k]={"profiles":{f:{n:v.get(n) for n in ["n","eligible","H","closest_center_km","parent_count","grid_regions"]} for f,v in a["profiles"].items()},
     "regions":{r:{n:v[n] for n in ["forests","taxa","pairs","unique_edges","mae","comparisons","full_coefficients"]} for r,v in a["regions"].items()}}
(OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
print("G17_RECEIPT="+json.dumps(receipt,separators=(",",":"),allow_nan=False))
