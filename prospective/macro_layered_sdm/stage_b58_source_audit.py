"""B58 phase A: pinned source census and outcome-blind environmental support.
No regression, FD estimate, correlation, or test of H1/H2.
Run: python stage_b58_source_audit.py recovered b58_audit
"""
import hashlib, io, json, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer

ROOT, OUT = map(Path, sys.argv[1:3])
OUT.mkdir(parents=True, exist_ok=True)
def sha(b): return hashlib.sha256(b).hexdigest()
def require(ok, label):
    if not bool(ok): raise ValueError(label)
def unpack(filename, outer, suffix, inner=None):
    raw=(ROOT/filename).read_bytes()
    require(sha(raw)==outer, filename+" outer hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, filename+" CRC")
        matches=[n for n in z.namelist() if n.endswith(suffix)]
        require(len(matches)==1, filename+" unique member")
        data=z.read(matches[0])
    require(inner is None or sha(data)==inner, suffix+" member hash")
    with np.load(io.BytesIO(data),allow_pickle=False) as z:
        arrays={k:z[k].copy() for k in z.files}
    return arrays, {"archive_sha256":outer,"member":matches[0],
        "member_sha256":sha(data),"schema":{k:{"shape":list(a.shape),"dtype":str(a.dtype)} for k,a in arrays.items()}}
def norm(v): return "_".join(str(v).strip().casefold().replace("_"," ").split())
def entropy(p):
    log=np.zeros_like(p); np.log(p,out=log,where=p>0)
    return -(p*log).sum(-1)
REGIONS={"Europe":(-12,40,35,72),"North_America":(-170,-50,15,70),"East_Asia":(73,146,15,60),
         "South_America":(-90,-30,-60,15),"Africa":(-20,52,-35,35),"Australasia":(110,180,-50,-10)}
SCHEMA=["log1p_RH98","lower_PAVD_fraction","bio1","bio4","bio5","bio6","bio12","bio15","cover","log1p_PAI","abs_lat"]
R,r_receipt=unpack("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz")
E,e_receipt=unpack("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
V,v_receipt=unpack("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
names=R["names"]; rs=tuple(R["shape"]); tr=R["transform"]
require(rs==(142,360) and int(R["epsg"])==6933 and len(set(names))==len(names)==1141,"range grid/taxa")
require(tr.shape==(6,) and tr[1]==tr[3]==0 and tr[0]>0 and tr[4]<0,"range transform")
M=np.unpackbits(R["packed"],axis=1,count=51120)
require(M.shape==(1141,51120) and M.any(1).all(),"positive range maps")
raw=(ROOT/"taxonomy.csv").read_bytes()
require(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="f2538374945f602f7c148d1a534be491895cd6e1","taxonomy git blob")
T=pd.read_csv(io.BytesIO(raw)); T["key"]=T["Binomial.1.2"].map(norm)
require(len(T)==5831 and T.key.is_unique,"taxonomy census")
B=T[T["Order.1.2"]=="Chiroptera"]
require(len(B)==1162 and (B["Number.Cells.Current.Range"]>0).sum()==1141,"all bats denominator")
require(set(B.loc[B["Number.Cells.Current.Range"]>0,"key"])==set(names),"exact positive roster")
T=T.set_index("key").loc[names]
require(np.array_equal(T["Number.Cells.Current.Range"].to_numpy(),M.sum(1)),"range per-species counts")
require(np.array_equal(T["Family.1.2"].to_numpy(),R["family"]) and np.array_equal(T["Genus.1.2"].to_numpy(),R["genus"]),"range taxonomy")
require(int(E["epsg"])==6933 and np.array_equal(E["height_edges_m"],np.arange(0,81,5)),"GEDI grid/height edges")
require(E["complete"].all() and E["valid"].all() and len(E["row"])==167361,"GEDI completeness")
require(all(np.array_equal(E[k],V[k]) for k in ("row","col","region","regions")),"GEDI climate alignment")
require(V["values"].shape==(167361,11) and np.isfinite(V["values"]).all(),"environment schema")
te=E["transform"]; require(te.shape==(6,) and te[1]==te[3]==0 and te[0]>0 and te[4]<0,"native transform")
row,col=E["row"],E["col"]
require(len(set(zip(row.tolist(),col.tolist())))==len(row),"unique native profiles")
A=np.asarray(E["mean_PAVD"],float)
require(A.shape==(167361,16) and np.isfinite(A).all() and (A>=0).all() and (A.sum(1)>0).all(),"nonnegative positive profiles")
P=A/A.sum(1)[:,None]
x=te[2]+(col+.5)*te[0]; y=te[5]+(row+.5)*te[4]
rr=np.floor((y-tr[5])/tr[4]).astype(int); cc=np.floor((x-tr[2])/tr[0]).astype(int)
require(((rr>=0)&(rr<rs[0])&(cc>=0)&(cc<rs[1])).all(),"native centres in range grid")
parent=rr*rs[1]+cc
source_region=np.asarray(E["regions"])[E["region"].astype(int)]
require(set(source_region)<=set(REGIONS),"source regions")
# Unique parent assigned by highest count of native centres; fixed region order for ties.
# Preserve only native cells of winning region in the primary region-parent unit.
order=list(REGIONS); rank=np.array([order.index(str(a)) for a in source_region])
rc=np.zeros((51120,len(order)),dtype=np.int32); np.add.at(rc,(parent,rank),1)
winner=rc.argmax(1); dup=np.flatnonzero((rc>0).sum(1)>1)
keep=rank==winner[parent]
u,iv,counts=np.unique(parent[keep],return_inverse=True,return_counts=True)
r,c=u//rs[1],u%rs[1]
px=tr[2]+(c+.5)*tr[0]; py=tr[5]+(r+.5)*tr[4]
inv=Transformer.from_crs(6933,4326,always_xy=True)
lon,lat=inv.transform(px,py)
_,lat_top=inv.transform(px,py+abs(tr[4])/2)
_,lat_bottom=inv.transform(px,py-abs(tr[4])/2)
whole_lat=np.isfinite(lat_top)&np.isfinite(lat_bottom)&(np.abs(lat_top)<=51.6)&(np.abs(lat_bottom)<=51.6)
def avg(a): return np.bincount(iv,weights=np.asarray(a)[keep],minlength=len(u))/counts
pb=np.column_stack([avg(P[:,k]) for k in range(16)])
F=avg(entropy(P)); J=entropy(pb)-F
require(np.isfinite(F).all() and (J>=-1e-12).all(),"entropy sign")
require(np.max(abs(pb.sum(1)-1))<1e-12,"profile normalization")
direct_error=0.
for i in np.linspace(0,len(u)-1,min(100,len(u)),dtype=int):
    z=P[np.flatnonzero(keep)[iv==i]]
    direct_error=max(direct_error,float(abs(entropy(z).mean()-F[i])),float(abs(entropy(z.mean(0))-entropy(z).mean()-J[i])))
require(direct_error<1e-10,"direct entropy audit")
D=pd.DataFrame({"parent_id":u,"row":r,"col":c,"region":[order[winner[k]] for k in u],
    "x":px,"y":py,"lon":lon,"lat":lat,"abs_latitude":np.abs(lat),"whole_gedi_latitude":whole_lat,
    "native_count":counts,"within_entropy":F,"between_js":np.maximum(J,0),
    "mean_foliage_height":avg(P@np.arange(2.5,80,5)),
    "log_integrated_pavd":np.log(avg(A.sum(1)*5)),
    "log_native_count":np.log(counts)})
for k,n in enumerate(SCHEMA):
    D[n]=avg(V["values"][:,k])
D["RH98"]=avg(np.expm1(V["values"][:,0]))
# Geometric containment sensitivity; no response-based eligibility.
full_native=(np.abs(x-(tr[2]+(cc+.5)*tr[0]))+abs(te[0])/2<=abs(tr[0])/2+1e-7)&(np.abs(y-(tr[5]+(rr+.5)*tr[4]))+abs(te[4])/2<=abs(tr[4])/2+1e-7)
D["contained_native_count"]=np.bincount(parent[keep&full_native],minlength=51120)[u]
D["pre_modis_support"]=(D.native_count>=10)&D.whole_gedi_latitude
s=M[:,u].sum(0)
require(np.array_equal(s,np.count_nonzero(M[:,u],axis=0)),"direct richness")
# Do not join richness to F/J in the output; no effect is evaluated.
D.to_csv(OUT/"environment_parent_pre_modis.csv",index=False)
pd.DataFrame({"parent_id":u,"mapped_richness":s}).to_csv(OUT/"mapped_richness_separate.csv",index=False)
census={}
for g in order:
    a=(D.region==g)&D.pre_modis_support
    d=D[a]; mask=a.to_numpy()
    census[g]={"parents":len(d),"native_profiles":int(d.native_count.sum()),
       "blocks5":len(set(zip(d.row//5,d.col//5))),"blocks10":len(set(zip(d.row//10,d.col//10))),
       "mapped_taxa":int(M[:,u[mask]].any(1).sum()),"zero_richness_parents":int((s[mask]==0).sum()),
       "pre_modis_region_admitted":bool(len(d)>=100 and len(set(zip(d.row//5,d.col//5)))>=10 and len(set(zip(d.row//10,d.col//10)))>=8)}
report={"stage":"B58 source and support audit only","effect_scoring":False,"range_taxa_total":len(B),
    "positive_mapped_taxa":len(names),"native_profiles":len(P),"parent_grid_shape":[int(k) for k in rs],"range_transform":tr.tolist(),
    "native_transform":te.tolist(),"region_census_pre_modis":census,
    "duplicate_region_parents":len(dup),"discarded_native_centres_by_region_assignment":int((~keep).sum()),
    "entropy_direct_max_error":direct_error,"pre_modis_parents":int(D.pre_modis_support.sum()),
    "pre_modis_native_profiles":int(D.loc[D.pre_modis_support,"native_count"].sum()),
    "sources":{"range":r_receipt,"GEDI":e_receipt,"environment":v_receipt,"taxonomy_sha256":sha(raw)},
    "final_H1_H2_gate":"STOP until MODIS land-cover/NPP area/QC receipt and frozen common support"}
(OUT/"source_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B58_SOURCE_AUDIT",json.dumps(report,allow_nan=False),flush=True)
