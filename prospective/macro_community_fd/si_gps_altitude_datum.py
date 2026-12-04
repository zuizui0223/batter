"""GPS altitude reference diagnostic on newly recovered original public source."""
import os,io,gzip,hashlib,json,zipfile,math
from pathlib import Path
import numpy as np,pandas as pd,requests
from partial_id_vertical_fd import artifact
OUT=Path("si_gps_altitude_datum.json")
PIN="03ca09de38be709a7c730fb4009fc8427035e631cc08a3e58001116697d5c340"
ORIGINAL="f02a4e5a65bfb164aaed8e8cd838dad0a63dcd47fe2ed265aba4a19422acd180"
MEMBERS={"GPS_data.csv":"263f2a6a9416939d4b61008b91077997d1f592be0ba5d1c23355a225f2c073c7","allotu.csv":"b60e78761f33dd59b33ac4e7ceb7ec3063d066ba884351b8df880915a740d548","OTU_INFO.xlsx":"0a4718eb17c117547ffcb4e28ac3f1d4678ceaba68907edd2adb784ba9f6801f","README.md":"d36c03b32599d9304e1a6d88a543e0633c536b894230866bf2e5b846aab1b418"}
def sha(x):return hashlib.sha256(x).hexdigest()
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("SI_DATUM_STAGE",o["status"],flush=True)
def stats(a):
    a=np.asarray(a,float)
    return {"n":len(a),"mean":float(a.mean()),"quantiles_0_5_25_50_75_95_100":np.quantile(a,[0,.05,.25,.5,.75,.95,1]).tolist()} if len(a) else None
def tile(lat,lon,o):
    ns=("N" if lat>=0 else "S")+f"{abs(lat):02d}"
    ew=("E" if lon>=0 else "W")+f"{abs(lon):03d}"
    key=ns+ew
    url=f"https://s3.amazonaws.com/elevation-tiles-prod/skadi/{ns}/{key}.hgt.gz"
    with requests.get(url,stream=True,timeout=(20,90)) as r:
        r.raise_for_status()
        buf=bytearray()
        for x in r.iter_content(1024*1024):
            buf.extend(x);assert len(buf)<=30*1024**2
    raw=gzip.decompress(buf);n=math.isqrt(len(raw)//2)
    assert n in (1201,3601) and n*n*2==len(raw)
    a=np.frombuffer(raw,dtype=">i2").reshape(n,n)
    o["terrain_sources"][key]={"url":url,"bytes":len(buf),"sha256":sha(buf),"uncompressed_sha256":sha(raw),"posts":n}
    return a
def sample(a,lat0,lon0,lat,lon):
    n=len(a);y=(lat0+1-lat)*(n-1);x=(lon-lon0)*(n-1)
    assert np.all((x>=0)&(x<=n-1)&(y>=0)&(y<=n-1))
    i=np.floor(y).astype(int);j=np.floor(x).astype(int)
    ii=np.minimum(i+1,n-1);jj=np.minimum(j+1,n-1)
    v=np.c_[a[i,j],a[i,jj],a[ii,j],a[ii,jj]].astype(float)
    near=a[np.floor(y+.5).astype(int),np.floor(x+.5).astype(int)].astype(float)
    w=np.c_[(1-y+i)*(1-x+j),(1-y+i)*(x-j),(y-i)*(1-x+j),(y-i)*(x-j)]
    assert np.max(abs(w.sum(1)-1))<1e-10 and np.min(w)>=-1e-10
    bil=np.sum(v*w,1);bil[(v==-32768).any(1)]=np.nan;near[near==-32768]=np.nan
    # Independent scalar interpolation on every point, not a coordinate export.
    good=np.isfinite(bil)
    for k in np.flatnonzero(good):
        direct=float(a[i[k],j[k]])*(1-(x[k]-j[k]))*(1-(y[k]-i[k]))+float(a[i[k],jj[k]])*(x[k]-j[k])*(1-(y[k]-i[k]))+float(a[ii[k],j[k]])*(1-(x[k]-j[k]))*(y[k]-i[k])+float(a[ii[k],jj[k]])*(x[k]-j[k])*(y[k]-i[k])
        assert abs(direct-bil[k])<1e-7
    return near,bil
def summarize(d,ecol):
    h=d.height.to_numpy(float);e=d[ecol].to_numpy(float);v=h-e
    if len(d)==0:return {"n":0}
    cor=float(np.corrcoef(h,e)[0,1]) if np.std(h)>0 and np.std(e)>0 else None
    slope=float(np.mean((h-h.mean())*(e-e.mean()))/np.var(e)) if np.var(e)>0 else None
    return {"n":len(d),"individuals":int(d.id.nunique()) if "id" in d else None,"height":stats(h),"terrain":stats(e),"difference":stats(v),"correlation":cor,"height_on_terrain_slope":slope,
            "median_abs_difference":float(np.median(abs(v))),"median_abs_raw":float(np.median(abs(h))),
            "fraction_difference_within_30_50_100m":[float(np.mean(abs(v)<=x)) for x in (30,50,100)],
            "fraction_raw_within_30_50_100m":[float(np.mean(abs(h)<=x)) for x in (30,50,100)]}
def main():
    o={"status":"START","limits":["GPS vertical datum not verified","terrain reference may contain vegetation/surface elevation","speed=0 not proof of stationary","no species mapping from prefixes","no ecological fit"],"terrain_sources":{}}
    try:
        z=artifact(15817090917,PIN);b=z.read("original_public_source.zip");assert sha(b)==ORIGINAL
        with zipfile.ZipFile(io.BytesIO(b)) as s:
            assert s.testzip() is None and set(s.namelist())==set(MEMBERS)
            assert {k:sha(s.read(k)) for k in MEMBERS}==MEMBERS
            d=pd.read_csv(s.open("GPS_data.csv"))
        assert len(d)==5696 and d.id.nunique()==19
        t=pd.to_datetime(d.timestamp,format="%Y/%m/%d %H:%M",errors="coerce")
        xy=(d.longitude.between(106,108,inclusive="left"))&(d.latitude.between(32,34,inclusive="left"))
        pos=d.height>0;speed=d.speed>=0
        keep=xy&pos&speed&t.notna()
        o["support"]={"rows":len(d),"unique_ids":int(d.id.nunique()),"zero_xy":int(((d.longitude==0)&(d.latitude==0)).sum()),"out_of_study_rectangle":int((~xy).sum()),"nonpositive_height":int((~pos).sum()),"negative_speed":int((~speed).sum()),"time_parse_failure":int(t.isna().sum()),"admitted":int(keep.sum())}
        d=d.loc[keep].copy();d["time"]=t[keep]
        o["support"]["admitted_ids"]=int(d.id.nunique());o["support"]["duplicate_id_time"]=int(d.duplicated(["id","time"]).sum())
        o["support"]["unique_xy"]=int(d[["longitude","latitude"]].drop_duplicates().shape[0])
        g=d.groupby(["longitude","latitude"]).height.agg(["size","min","max"]);g=g[g["size"]>=2];o["support"]["repeated_coordinate_height_ranges"]=stats((g["max"]-g["min"]).to_numpy())
        d["lat0"]=np.floor(d.latitude).astype(int);d["lon0"]=np.floor(d.longitude).astype(int);assert d.groupby(["lat0","lon0"]).ngroups<=4
        d["nearest"]=np.nan;d["bilinear"]=np.nan
        for (lat,lon),q in d.groupby(["lat0","lon0"]):
            a=tile(lat,lon,o);n,b=sample(a,lat,lon,q.latitude.to_numpy(),q.longitude.to_numpy())
            d.loc[q.index,"nearest"]=n;d.loc[q.index,"bilinear"]=b
        o["support"]["valid_terrain"]=int(d.bilinear.notna().sum())
        d=d.dropna(subset=["nearest","bilinear"]);assert len(d)>0
        o["nearest_bilinear_difference"]=stats(abs(d.nearest-d.bilinear))
        o["results"]={}
        for lab,q in [("all",d),("speed0",d[d.speed==0]),("speed_positive",d[d.speed>0]),("speed10",d[d.speed>=10])]:
            if len(q)==0:continue
            uniq=q.groupby(["longitude","latitude"])[["height","nearest","bilinear"]].median()
            ind=q.groupby("id")[["height","nearest","bilinear"]].mean()
            o["results"][lab]={"rows_bilinear":summarize(q,"bilinear"),"unique_coordinates_bilinear":summarize(uniq,"bilinear"),"equal_individual_mean_bilinear":summarize(ind,"bilinear"),"rows_nearest":summarize(q,"nearest")}
        o["status"]="COMPLETE_TERRAIN_REFERENCE_DIAGNOSTIC_NO_CALIBRATION";save(o)
        print("SI_DATUM_RESULT",json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:220];save(o);raise
if __name__=="__main__":main()
