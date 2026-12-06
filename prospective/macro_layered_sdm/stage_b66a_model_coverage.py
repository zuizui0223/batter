"""B66A read-only integration of actual archived seven-band projection and mapped macro atlas."""
import io,hashlib,json,sys,zipfile,shutil
from pathlib import Path
import numpy as np,pandas as pd
from netCDF4 import Dataset
import rasterio
from affine import Affine
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def fsha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def op(n,h):
    p=ROOT/n;req(fsha(p)==h,n+" SHA");z=zipfile.ZipFile(p);req(z.testzip() is None,n+" CRC");return z
def member(z,n,h=None):
    a=[x for x in z.namelist() if Path(x).name==n];req(len(a)==1,n+" unique")
    b=z.read(a[0]);req(h is None or sha(b)==h,n+" SHA");return b
def csv(z,n,**k):return pd.read_csv(io.BytesIO(member(z,n)),**k)
def norm(s):return " ".join(str(s).casefold().replace("_"," ").split())
def get(nc,k):
    a=nc[k][:];return np.asarray(np.ma.filled(a,np.nan) if a.dtype.kind=="f" else a)
def div(x,y):
    a,b=np.broadcast_arrays(np.asarray(x,float),np.asarray(y,float));return np.divide(a,b,out=np.full(a.shape,np.nan),where=b>0)
def close(a,b,label,tol=1e-8):
    a,b=np.asarray(a,float),np.asarray(b,float);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),label+" shape/NA");m=float(np.max(abs(a[np.isfinite(a)]-b[np.isfinite(b)]),initial=0));req(m<=tol,label+" err "+str(m));return m
R=op("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f")
with np.load(io.BytesIO(member(R,"all_bat_range_cache.npz","dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8")),allow_pickle=False) as r:
    names=np.array([norm(s) for s in r["names"]]);fam=r["family"];gen=r["genus"];M=np.unpackbits(r["packed"],axis=1,count=51120).astype(bool);tr=r["transform"];req(tuple(r["shape"])==(142,360) and int(r["epsg"])==6933,"range grid")
req(M.shape==(1141,51120) and M.sum()==335117 and M.any(0).sum()==15206 and len(set(names))==1141,"range census")
idx={s:i for i,s in enumerate(names)}
B=op("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1")
D=csv(B,"global_native_parent_atlas.csv.gz",compression="gzip").sort_values("parent_id").reset_index(drop=True)
u=D.parent_id.to_numpy(int);req(len(u)==15213 and len(set(u))==len(u) and np.array_equal(u,D.row.to_numpy(int)*360+D.col.to_numpy(int)),"atlas keys")
req(np.array_equal(M[:,u].sum(0),D.mapped_richness) and D.forest_H1_quality.sum()==3774,"atlas richness/support")
# Existing cube read-only, never reproject or refit.
C=op("md3d.zip","e27181bec6d9b3348744b959fc0747a966165a38fcc89b33d6a62eba1bbbbdb2")
path=ROOT/"md3d.nc";a=[s for s in C.namelist() if Path(s).name=="multidimensional_sdm_full.nc"];req(len(a)==1,"cube member")
with C.open(a[0]) as f,path.open("wb") as g:shutil.copyfileobj(f,g)
req(fsha(path)=="ee5e5f85f053783aa5bb23950ec52238b32943c936c55a3d878e5f1af5268b0d","cube pin")
with Dataset(path) as nc:
    sp=np.array([norm(s) for s in nc["species"][:]]);sup=get(nc,"common_support").astype(bool)
    active=sup.any(0);req(len(sp)==29 and active.sum()==28 and sup.shape==(53941,29) and sup.sum()*7==8635417,"cube roster")
    ri=np.array([idx[s] for s in sp[active]]);sup=sup[:,active];req(len(set(ri))==28,"exact active taxa")
    nr,nc0=get(nc,"row").astype(int),get(nc,"col").astype(int);pr,pc=get(nc,"parent_row").astype(int),get(nc,"parent_col").astype(int);pid=pr*360+pc
    x,y=get(nc,"x"),get(nc,"y")
    req(np.array_equal(pc,np.floor((x-tr[2])/tr[0]).astype(int)) and np.array_equal(pr,np.floor((y-tr[5])/tr[4]).astype(int)),"exact parent geometry")
    req(np.all((pr>=0)&(pr<142)&(pc>=0)&(pc<360)) and len(set(zip(nr,nc0)))==53941 and len(set(pid))==1127,"native keys")
    clear=get(nc,"inside_original_hull").astype(bool)&~get(nc,"vertical_extrapolation").astype(bool).any(1)
    old=get(nc,"original_atlas").astype(bool);reg=np.asarray(nc["region"][:]).astype(str)
    req(clear.sum()==7261 and old.sum()==17007 and (sup.sum(1)>=5).all(),"flags replay")
    req(np.all(~sup|M[ri[:,None],pid].T),"exact literal range subset")
    pav=get(nc,"PAVD");q=get(nc,"conditional_height_allocation")[:,active,:]
    req(np.array_equal(get(nc,"height_bounds_m"),np.column_stack([np.arange(0,35,5),np.arange(5,36,5)])),"height bins")
    req(np.isfinite(q[sup]).all() and (q[sup]>=0).all() and np.isnan(q[~sup]).all(),"q support")
    qerr=close(q[sup].sum(1),np.ones(int(sup.sum())),"q closure",3e-7)
    trained=get(nc,"vertical_training_taxon").astype(bool)[active]
# Independent native profile geometry crosswalk, all 16 observed bands. Same measurement, not new validation.
G=op("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3")
with np.load(io.BytesIO(member(G,"gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")),allow_pickle=False) as a:
    gr,gc=a["row"],a["col"];gd=a["mean_PAVD"].astype(float);gt=a["transform"];req(len(gr)==167361 and gd.shape==(167361,16) and a["complete"].all() and a["valid"].all() and (gd>=0).all() and (gd.sum(1)>0).all(),"native foliage")
    req(int(a["epsg"])==6933 and np.array_equal(a["height_edges_m"],np.arange(0,81,5)),"foliage grid")
gidx={k:i for i,k in enumerate(zip(gr,gc))};req(len(gidx)==len(gr),"unique source native pixels")
ii=np.array([gidx[k] for k in zip(nr,nc0)])
err=close(pav,gd[ii,:7].astype(np.float32),"PAVD stored",1e-7)
close(x,gt[2]+(gc[ii]+.5)*gt[0],"native x",1e-7);close(y,gt[5]+(gr[ii]+.5)*gt[4],"native y",1e-7)
above=gd[:,7:].sum(1)/gd.sum(1);above_c=above[ii]
# Native support table only, no per-species masks redistributed.
nmap=M[:,pid].sum(0);native=pd.DataFrame({"row":nr,"col":nc0,"parent_id":pid,"region":reg,"mapped_richness":nmap,"modeled_species":sup.sum(1),"modeled_fraction":sup.sum(1)/nmap,"both_vertical_flags_clear":clear,"original_cube":old,"foliage_fraction_above35m":above_c})
native.to_csv(OUT/"native_cube_support.csv.gz",index=False,compression={"method":"gzip","mtime":0})
P=np.zeros((len(names),51120),bool);Pcl=np.zeros_like(P)
for j,k in enumerate(ri):
    P[k,np.unique(pid[sup[:,j]])]=True
    Pcl[k,np.unique(pid[sup[:,j]&clear])]=True
req(np.all(~P|M) and np.all(~Pcl|P),"parent union subsets")
req(P.any(0).sum()==1127 and P.any(1).sum()==28,"union count")
D["model_supported_species"]=P[:,u].sum(0);D["model_clear_species"]=Pcl[:,u].sum(0)
D["model_fraction"]=div(D.model_supported_species,D.mapped_richness)
D["model_clear_fraction"]=div(D.model_clear_species,D.mapped_richness)
agg=native.groupby("parent_id").agg(native_model_cells=("row","size"),native_clear_cells=("both_vertical_flags_clear","sum"),native_mean_model_fraction=("modeled_fraction","mean"),native_min_model_fraction=("modeled_fraction","min"),native_mean_foliage_above35=("foliage_fraction_above35m","mean")).reset_index()
D=D.merge(agg,on="parent_id",how="left",validate="one_to_one");D[["native_model_cells","native_clear_cells"]]=D[["native_model_cells","native_clear_cells"]].fillna(0).astype(int)
req(len(D)==len(u) and D.native_model_cells.sum()==53941 and D.native_clear_cells.sum()==7261,"parent totals")
covered=D.model_supported_species.gt(0).to_numpy();clear_parent=D.model_clear_species.gt(0).to_numpy()
# Trait and coarse strategy exact definitions from frozen B55/B57.
T=op("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a")
s=json.loads(member(T,"strategy_source_mapping.json"));req(len(s)==1035,"strategy")
Z=np.full((len(names),3),np.nan);st=np.full(len(names),"unknown",dtype="U10")
for r in s:
    k=idx[norm(r["species"])];req(st[k]=="unknown" and r["family"]==fam[k] and r["genus"]==gen[k],"strategy taxonomy");Z[k]=r["diet"];st[k]=r["stratum"]
known=st!="unknown";req(known.sum()==1035 and np.allclose(Z[known].sum(1),1),"strategy simplex")
full=M[:,u].T;mod=P[:,u].T
def strat(X,tag):
    n=X[:,known].sum(1);D[tag+"_strategy_n"]=n
    D[tag+"_plant_fraction"]=div(X[:,known]@Z[known,0],n)
    for k in ["A","Ar","G","S"]:D[tag+"_stratum_"+k]=div(X[:,st==k].sum(1),n)
strat(full,"full");strat(mod,"modeled")
close(D.full_strategy_n,D.classified_richness,"classified count")
close(D.full_plant_fraction,D.diet_plant,"plant composition")
V=op("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213")
ft=csv(V,"fine_trait_mapping.csv");ft["key"]=ft.species.map(norm);ft=ft.set_index("key").loc[names];req(np.array_equal(ft.family,fam) and np.array_equal(ft.genus,gen),"trait taxonomy")
def rao(X,k,z):
    n=X[:,k].sum(1);mu=div(X[:,k]@z,n[:,None]);var=2*(div(X[:,k]@(z*z).sum(1),n)-(mu*mu).sum(1));return n,np.maximum(var,0)
td={}
for tag,cols,n0 in [("physical",["AR","WL_N_m2"],264),("skeletal",["LD3_FL","LD5_FL"],76),("sensory",["EO","CD"],105)]:
    val=ft[cols].to_numpy(float);k=np.isfinite(val).all(1)&(val>0).all(1);req(k.sum()==n0,tag+" roster")
    z=np.log(val[k]);z=(z-z.mean(0))/z.std(0)
    a,b=rao(full,k,z);c,d=rao(mod,k,z)
    close(a,D[tag+"_known_richness"],tag+" counts");close(b,D[tag+"_rao_Q"],tag+" rao",2e-8)
    D["model_"+tag+"_known"]=c;D["model_"+tag+"_known_fraction"]=div(c,a);D["model_"+tag+"_rao_Q"]=d
    ok=covered&(a>=5)&(c>=5)
    td[tag]={"full_source_taxa":int(k.sum()),"active_model_taxa":int(k[ri].sum()),"paired_parents_ge5":int(ok.sum()),"mean_full_rao":float(b[ok].mean()) if ok.any() else None,"mean_model_rao":float(d[ok].mean()) if ok.any() else None,"mean_model_minus_full":float((d-b)[ok].mean()) if ok.any() else None,"median_absolute_difference":float(np.median(abs(d-b)[ok])) if ok.any() else None,"model_greater_fraction":float(np.mean(d[ok]>b[ok])) if ok.any() else None}
def stats(mask):
    t=D[mask];n=t.mapped_richness.sum();a=t.model_supported_species.sum();b=t.model_clear_species.sum()
    return {"parents":len(t),"represented_parents":int(t.model_supported_species.gt(0).sum()),"clear_parents":int(t.model_clear_species.gt(0).sum()),"mapped_incidences":int(n),"model_incidences":int(a),"clear_incidences":int(b),"incidence_fraction":float(a/n) if n else None,"clear_incidence_fraction":float(b/n) if n else None,"mean_parent_fraction":float(t.model_fraction.mean()) if n else None,"mean_parent_clear_fraction":float(t.model_clear_fraction.mean()) if n else None}
def foliage_summary(v):
    return {"n":len(v),"mean":float(np.mean(v)),"median":float(np.median(v)),"q90":float(np.quantile(v,.9)),"fraction_gt10pct":float(np.mean(v>.1)),"fraction_gt25pct":float(np.mean(v>.25))}
pos=D.mapped_richness.gt(0).to_numpy();forest=D.forest_H1_quality.eq(1).to_numpy()
scopes={"global_positive":pos,"quality_forest_positive":pos&forest,"model_parent_union":covered,"model_parents_quality_forest":covered&forest,"flag_clear_parent_union":clear_parent}
res={k:stats(v) for k,v in scopes.items()}
regions={str(k):stats(covered&D.range_window.eq(k).to_numpy()) for k in sorted(set(D.loc[covered,"range_window"]))}
# strategy difference on same roster-supported parents, descriptive, source equal-species not H weights.
ss=covered&(D.full_strategy_n>=5)&(D.modeled_strategy_n>=5)
strategy={"paired_parents_ge5":int(ss.sum()),"full_mean_plant_fraction":float(D.loc[ss,"full_plant_fraction"].mean()),"modeled_mean_plant_fraction":float(D.loc[ss,"modeled_plant_fraction"].mean()),"mean_difference":float((D.loc[ss,"modeled_plant_fraction"]-D.loc[ss,"full_plant_fraction"]).mean()),"stratum":{k:{"full":float(D.loc[ss,"full_stratum_"+k].mean()),"modeled":float(D.loc[ss,"modeled_stratum_"+k].mean())} for k in ["A","Ar","G","S"]}}
# Priority only by missing mapped incidences in actual supported parent cohort; not true ecological importance.
gap=(M[:,u[covered]]&~P[:,u[covered]]).sum(1)
targets=pd.DataFrame({"species":names,"family":fam,"genus":gen,"unmodeled_mapped_parent_incidences":gap,"is_active_model_taxon":np.isin(np.arange(len(names)),ri),"strategy":st}).sort_values(["unmodeled_mapped_parent_incidences","species"],ascending=[False,True])
targets=targets[targets.unmodeled_mapped_parent_incidences.gt(0)]
targets.to_csv(OUT/"missing_model_species_priority.csv",index=False)
D.to_csv(OUT/"parent_support_atlas.csv.gz",index=False,compression={"method":"gzip","mtime":0})
cols=["mapped_richness","model_supported_species","model_clear_species","model_fraction","model_clear_fraction","native_model_cells","native_clear_cells","native_mean_foliage_above35","model_physical_known_fraction","model_skeletal_known_fraction","model_sensory_known_fraction"]
arr=np.full((len(cols),51120),-9999,dtype=np.float32)
for j,k in enumerate(cols):
    a=D[k].to_numpy(float);arr[j,u]=np.where(np.isfinite(a),a,-9999).astype(np.float32)
arr=arr.reshape(len(cols),142,360)
f=OUT/"macro_7band_support_atlas.tif"
with rasterio.open(f,"w",driver="GTiff",width=360,height=142,count=len(cols),dtype="float32",crs="EPSG:6933",transform=Affine(*tr),nodata=-9999,compress="deflate") as ds:
    ds.write(arr)
    for j,k in enumerate(cols):ds.set_band_description(j+1,k)
    ds.update_tags(interpretation="Mapped range representation and extrapolation flags only; not occupancy or vertical validation. Zero coverage means not modeled.")
with rasterio.open(f) as ds:req(np.array_equal(ds.read(),arr) and ds.crs.to_epsg()==6933 and tuple(ds.descriptions)==tuple(cols) and tuple(ds.transform)[:6]==tuple(tr),"raster replay")
out={"stage":"B66A","effect_fitting":False,"occupancy_calibrated":False,"vertical_calibrated":False,"support":res,"regions":regions,"strategy":strategy,"traits":td,"native_foliage_above35":{"all_source":foliage_summary(above),"model":foliage_summary(above_c),"both_flags_clear":foliage_summary(above_c[clear])},"native":{"cells":len(native),"clear":int(clear.sum()),"active_taxa":int(active.sum()),"training_taxa_in_active":int(trained.sum()),"mean_model_fraction":float(native.modeled_fraction.mean()),"mean_model_fraction_clear":float(native.loc[clear,"modeled_fraction"].mean())},"top_missing_model_taxa":targets.head(15).to_dict("records"),"audits":{"q_closure_max":qerr,"PAVD_max_error":err,"raster_readback":True},"limits":"Same original range source, measured foliage, and conditional capture-allocation cube; no new data or biological validation. Model union means some native cell within parent, not full local community. Both flags clear is extrapolation screen, not calibrated use. Foliage above 35m not bat mass; FD comparisons same equal-species known trait rosters, no height-dependent extrapolation. Prior B59 resource forecasts and B65 stops untouched."}
(OUT/"result.json").write_text(dump(out));print("B66A_RESULT",dump(out),flush=True)
