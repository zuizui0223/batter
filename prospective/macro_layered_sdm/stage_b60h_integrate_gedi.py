"""B60H integration of 16 official local PAVD layers and verified RH98; no refits."""
from pathlib import Path
import io,zipfile,hashlib,json,sys,re
import numpy as np,pandas as pd
from pyproj import Transformer
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(a):return json.dumps(a,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def zread(path,pin=None):
    raw=path.read_bytes()
    if pin:req(sha(raw)==pin,path.name+" SHA")
    z=zipfile.ZipFile(io.BytesIO(raw));req(z.testzip() is None,path.name+" CRC")
    return z,sha(raw)
def member(z,n):
    a=[v for v in z.namelist() if v.endswith(n)];req(len(a)==1,n+" unique");return z.read(a[0])
sources={};tables={};receipts=[];missing=[]
for name in ["pilot","a","b","c","d"]:
    path=ROOT/(name+".zip")
    if not path.exists():missing.append(name);continue
    z,digest=zread(path,"bf090e6d9693022d0dff16017b1e2d74f4e91522b29117f8e74fdfefef1f327d" if name=="pilot" else None)
    j=json.loads(member(z,"result.json"))
    receipts.append({"group":name,"archive_sha256":digest,"status":j["status"],"sources":[{"name":v["name"],"status":v["status"],"granule":v.get("granule")} for v in j.get("sources",[])]})
    for s in j.get("sources",[]):
        if s["status"]!="WINDOW_READY":continue
        f=s["name"];req(f not in sources,"duplicate source")
        req(s["window"][:4]==[6501,6523,31272,31301] and s["window_cells"]==638 and s["geotiff_epsg"]=="6933" and s["bands"]=={"mean":0,"count":7},"exact window/source semantics")
        t=pd.read_csv(io.BytesIO(member(z,f.replace(".tif","_window.csv")))).sort_values(["row","col"]).reset_index(drop=True)
        req(len(t)==638 and not t.duplicated(["row","col"]).any(),"unique cells")
        v=np.isfinite(t["mean"])&(t["mean"]>=0)&np.isfinite(t["count"])&(t["count"]>=10)&(abs(t["count"]-np.rint(t["count"]))<1e-5)
        req(np.array_equal(v,t.valid_ge10.astype(bool)) and int(v.sum())==s["valid_ge10"],"pixel quality replay")
        sources[f]=s;tables[f]=t
expected=[f"gediv002_pavd-{h}-{h+5}_vf_20190417_20230316_1000m.tif" for h in range(0,80,5)]
rh="gediv002_rh-98-a0_vf_20190417_20230316_1000m.tif"
out={"stage":"B60H","effect_scoring":False,"receipts":receipts,"missing_groups":missing,"missing_layers":[f for f in expected+[rh] if f not in tables],"source_layers_ready":len(tables),"status":"INCOMPLETE_SOURCE"}
if out["missing_layers"]:
    (OUT/"result.json").write_text(dump(out));print("B60H_RESULT",dump(out),flush=True);sys.exit(0)
keys=["row","col","lon","lat"];base=tables[expected[0]][keys].copy()
for f,t in tables.items():req(np.allclose(t[keys],base,atol=1e-12,rtol=0),"identical native keys")
M=np.column_stack([tables[f]["mean"] for f in expected]);C=np.column_stack([tables[f]["count"] for f in expected]);V=np.column_stack([tables[f]["valid_ge10"].astype(bool) for f in expected])
full=V.all(1)&(M.sum(1)>0);rhvalid=tables[rh].valid_ge10.astype(bool).to_numpy()
P=np.full(M.shape,np.nan);P[full]=M[full]/M[full].sum(1)[:,None]
req(np.allclose(P[full].sum(1),1,atol=1e-12),"profile closure")
for i,h in enumerate(range(0,80,5)):
    base[f"pavd_{h}_{h+5}m"]=M[:,i];base[f"count_{h}_{h+5}m"]=C[:,i];base[f"foliage_fraction_{h}_{h+5}m"]=P[:,i]
base["complete_profile_ge10"]=full;base["RH98"]=tables[rh]["mean"];base["RH98_valid_ge10"]=rhvalid
base["integrated_PAVD"]=np.where(full,5*M.sum(1),np.nan)
base["foliage_centroid_m"]=P@np.arange(2.5,80,5)
for h in [5,10,15,20,25,30,35]:base[f"foliage_ge{h}m"]=P[:,h//5:].sum(1)
base.to_csv(OUT/"local_1km_full_gedi_profiles.csv",index=False)
np.savez_compressed(OUT/"local_1km_full_gedi_profiles.npz",row=base.row.to_numpy(),col=base.col.to_numpy(),lon=base.lon.to_numpy(),lat=base.lat.to_numpy(),height_edges_m=np.arange(0,81,5),mean_PAVD=M,count=C,valid=V,complete=full,RH98=tables[rh]["mean"].to_numpy(),RH98_valid=rhvalid,epsg=np.array(6933),transform=np.array([1000.,0.,-17272530.445161562,0.,-1000.,5776540.830638585]))
# Source-segregated locality anchors, not exact fruit survey plot locations.
# Munzinger et al. 2020 Table 1, botanical plot A, distinct 2012-13 survey; Sam & Koane 2014 bird survey.
# No use of alternative coordinates as confirmed plot geolocation.
anchors=[
("botanical_A_2020",200,"Kausi",-5.739897,145.329742),
("botanical_A_2020",700,"Oromongu",-5.731961,145.252165),
("botanical_A_2020",1200,"Memeku",-5.720874,145.269465),
("botanical_A_2020",1700,"Bananumbo",-5.759269,145.235608),
("botanical_A_2020",2200,"Sinopas",-5.758978,145.186067),
("botanical_A_2020",2700,"Kiangimangi",-5.815272,145.156467),
("bird_2014",200,"Kausi",-(5+44/60+33/3600),145+20/60+1/3600),
("bird_2014",700,"Numba",-(5+44/60+14/3600),145+16/60+12/3600),
("bird_2014",1200,"Memeku",-(5+43/60+18/3600),145+16/60+17/3600),
("bird_2014",1700,"Bananumbu",-(5+45/60+21/3600),145+14/60+11/3600),
# 2014 2100 m is not relabelled 2200 m.
("bird_2014",2100,"Sinopass",-(5+45/60+34/3600),145+10/60+49/3600),
("bird_2014",2700,"Bruno Sawmill",-(5+48/60+57/3600),145+9/60+2/3600)
]
A=pd.DataFrame(anchors,columns=["coordinate_source","reported_elevation_m","locality","lat","lon"]);A["exact_fruit_plot_verified"]=False
A.to_csv(OUT/"candidate_anchors_not_collocated.csv",index=False)
T=Transformer.from_crs(4326,6933,always_xy=True)
x,y=T.transform(base.lon.to_numpy(),base.lat.to_numpy());ax,ay=T.transform(A.lon.to_numpy(),A.lat.to_numpy())
rows=[]
for k,a in A.iterrows():
    d=np.hypot(x-ax[k],y-ay[k]);nearest=int(d.argmin())
    for radius in [1,2,5]:
        j=d<=radius*1000
        q=j&full&rhvalid
        t={"coordinate_source":a.coordinate_source,"reported_elevation_m":int(a.reported_elevation_m),"locality":a.locality,"buffer_km_projected":radius,"window_cells":int(j.sum()),"complete_pavd_RH98":int(q.sum()),"nearest_center_m":float(d[nearest]),"nearest_profile_valid":bool(full[nearest]&rhvalid[nearest]),"exact_fruit_plot_verified":False}
        for v in ["RH98","integrated_PAVD","foliage_centroid_m","foliage_ge5m","foliage_ge10m","foliage_ge15m","foliage_ge20m"]:
            t[v+"_median"]=float(base.loc[q,v].median()) if q.any() else None
        rows.append(t)
Aout=pd.DataFrame(rows);Aout.to_csv(OUT/"anchor_buffer_profiles_descriptive.csv",index=False)
# Record overlapping footprints; independent site replication is not asserted.
j=B=np.array([np.hypot(x-a,y-b)<=2000 for a,b in zip(ax,ay)])
overlap=(j.astype(int)@j.astype(int).T)
pd.DataFrame(overlap).to_csv(OUT/"anchor_2km_overlap_counts.csv",index=False)
out.update(status="COMPLETE_REGIONAL_STRUCTURE_NOT_COLLOCATED",cells=len(base),complete_pavd=int(full.sum()),complete_pavd_rh98=int((full&rhvalid).sum()),all_16_counts_equal=int((full&(C==C[:,0,None]).all(1)).sum()),granules={f:sources[f]["granule"] for f in expected+[rh]},anchor_2km=Aout[Aout.buffer_km_projected==2].astype(object).where(pd.notna(Aout[Aout.buffer_km_projected==2]),None).to_dict("records"),limits="Regional GEDI foliage mass and later-time RH98; anchor coordinates from distinct studies, not verified fruit plots, no elevation assignment by interpolation, no ecological correlation or bat vertical allocation.")
(OUT/"result.json").write_text(dump(out));print("B60H_RESULT",dump(out),flush=True)
