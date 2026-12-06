"""Local single-species exporter for B58V, using separately supplied original range/trait sources.
The derived mass is conditional on mapped membership, not occupancy/density/actual altitude.
Usage: python stage_b58v_query_species.py ROOT OUTPUT --species artibeus_lituratus --scenario WL --K 2
"""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit
import rasterio
from affine import Affine
p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
p.add_argument("--species");p.add_argument("--scenario",choices=["WL","weak_WL","reverse_WL","AR","null"],default="WL");p.add_argument("--K",type=float,choices=[1.,2.,4.],default=2.);p.add_argument("--selftest",action="store_true")
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
def req(ok,label):
    if not bool(ok):raise ValueError(label)
def sha(x):return hashlib.sha256(x).hexdigest()
def member(f,pin,n):
    raw=(a.root/f).read_bytes();req(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");h=[v for v in z.namelist() if v.endswith(n)];req(len(h)==1,n+" unique");return z.read(h[0])
b=member("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz")
req(sha(b)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member hash")
with np.load(io.BytesIO(b),allow_pickle=False) as z:
    names=z["names"];packed=z["packed"];tr=z["transform"];shape=tuple(z["shape"]);req(shape==(142,360) and int(z["epsg"])==6933,"grid")
forest=pd.read_csv(io.BytesIO(member("b58b.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65","h1_parent_results.csv")))
req(len(forest)==3774 and forest.parent_id.is_unique,"forest support")
v=pd.read_csv(io.BytesIO(member("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213","fine_trait_mapping.csv"))).set_index("species").loc[names,["AR","WL_N_m2"]].to_numpy(float)
k=np.isfinite(v).all(1)&(v>0).all(1);req(k.sum()==264,"known wing roster")
v0=np.log(v[k]);z=np.full_like(v,np.nan);z[k]=(v0-v0.mean(0))/v0.std(0)
ids=forest.parent_id.to_numpy(int);q0=np.unpackbits(packed,axis=1,count=51120).astype(bool)
def export(j):
    valid=ids[q0[j,ids]];axis,beta={"WL":(1,1.),"weak_WL":(1,.5),"reverse_WL":(1,-1.),"AR":(0,1.),"null":(1,0.)}[a.scenario]
    if k[j]:
        x=beta*z[j,axis];nom=float(expit(x));lo=float(expit(x-np.log(a.K)));hi=float(expit(x+np.log(a.K)))
    else:nom=np.nan;lo=0.;hi=1.
    req(0<=lo<=hi<=1 and (not k[j] or lo<=nom<=hi),"bounds")
    d=forest.set_index("parent_id").loc[valid,["row","col","region","lon","lat","RH98"]].reset_index()
    d["species"]=names[j];d["source_wing_traits_known"]=bool(k[j]);d["nominal_upper"]=nom;d["nominal_lower"]=1-nom
    d["upper_lower_bound"]=lo;d["upper_upper_bound"]=hi;d["lower_lower_bound"]=1-hi;d["lower_upper_bound"]=1-lo
    cols=["nominal_upper","nominal_lower","upper_lower_bound","upper_upper_bound","lower_lower_bound","lower_upper_bound"]
    stem=str(names[j])+"_"+a.scenario+"_K"+str(int(a.K));d.to_csv(a.out/(stem+".csv"),index=False)
    arr=np.full((len(cols),51120),-9999.,np.float32)
    for i,c in enumerate(cols):
        vv=d[c].to_numpy(float);arr[i,valid[np.isfinite(vv)]]=vv[np.isfinite(vv)].astype(np.float32)
    arr=arr.reshape((len(cols),)+shape)
    with rasterio.open(a.out/(stem+".tif"),"w",driver="GTiff",width=360,height=142,count=len(cols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999.,compress="deflate") as f:
        f.write(arr);f.update_tags(calibrated_height="false",scope="conditional mapped members within forest quality support only",scenario=a.scenario,K=a.K)
        for i,c in enumerate(cols,1):f.set_band_description(i,c)
    with rasterio.open(a.out/(stem+".tif")) as f:req(np.array_equal(f.read(),arr) and f.crs.to_epsg()==6933,"readback")
    return {"species":str(names[j]),"quality_mapped_parents":len(valid),"wing_known":bool(k[j]),"nominal_upper":nom if k[j] else None,"conditional_upper_bounds":[lo,hi],"height_calibrated":False}
if a.selftest:
    available=q0[:,ids].any(1);jj=[int(np.flatnonzero(available&mask)[0]) for mask in [k,~k]]
else:
    req(a.species is not None,"explicit species required")
    name="_".join(a.species.strip().casefold().replace("_"," ").split());j=np.flatnonzero(names==name);req(len(j)==1,"exact source species required; no alias rescue")
    jj=[int(j[0])]
res=[export(j) for j in jj]
print("B58V_QUERY",json.dumps(res,allow_nan=False))
