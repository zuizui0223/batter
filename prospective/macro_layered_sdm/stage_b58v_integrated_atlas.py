"""B58V: evidence-indexed macro atlas on original PHYLACINE native grid.
No fitted height kernel, occurrence probability, resource-to-height multiplication, or new hypothesis score.
"""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.special import expit
from pyproj import Transformer
import rasterio
from affine import Affine
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
RECEIPTS={};AUDIT={}
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def load(f,pin,members):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" archive digest")
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC")
        for n in members:
            hits=[x for x in z.namelist() if x.endswith(n)];req(len(hits)==1,n+" unique")
            out[n]=z.read(hits[0])
    RECEIPTS[f]={"archive_sha256":pin,"members":{n:sha(v) for n,v in out.items()}}
    return out
def npz(b):
    with np.load(io.BytesIO(b),allow_pickle=False) as q:return {k:q[k].copy() for k in q.files}
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def savej(path,o):path.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def close(k,x,y,tol=1e-8):
    x=np.asarray(x,float);y=np.asarray(y,float)
    req(x.shape==y.shape and np.array_equal(np.isnan(x),np.isnan(y)),k+" shape/NA")
    e=float(np.max(np.abs(x[np.isfinite(x)]-y[np.isfinite(y)]),initial=0))
    req(e<=tol,k+" maxerr "+str(e));AUDIT[k]=max(e,AUDIT.get(k,0.))
def writecsv(name,d):d.to_csv(OUT/name,index=False,compression={"method":"gzip","mtime":0} if name.endswith(".gz") else None)
R=load("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
r=npz(R["all_bat_range_cache.npz"]);names=r["names"];fam=r["family"];gen=r["genus"]
shape=tuple(r["shape"]);tr=r["transform"];req(shape==(142,360) and int(r["epsg"])==6933,"native grid")
M0=np.unpackbits(r["packed"],axis=1,count=51120).astype(bool)
req(M0.shape==(1141,51120) and len(set(names))==1141 and M0.any(1).all() and M0.sum()==335117 and M0.any(0).sum()==15206,"original range census")
T=load("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json","primary_strategy_atlas.csv.gz","result.json"])
V=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
S=load("b58b.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",["h1_parent_results.csv","result.json"])
A=load("b58a.zip","334c44dfb3d0f0199d8429826347eb33890a30f41dd064f806758ccf755ebe6c",["environment_parent_pre_modis.csv","source_audit.json","mapped_richness_separate.csv"])
E=load("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3",["gedi_absolute_profiles.npz"])
req(sha(E["gedi_absolute_profiles.npz"])=="1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77","GEDI member")
forest=csv(S["h1_parent_results.csv"]).sort_values("parent_id").reset_index(drop=True)
req(len(forest)==3774 and forest.parent_id.is_unique,"exact H1 parents")
fp=forest.parent_id.to_numpy(int);req(np.array_equal(fp,forest.row.to_numpy(int)*360+forest.col.to_numpy(int)),"H1 parent IDs")
close("H1 range richness",M0[:,fp].sum(0),forest.richness.to_numpy())
aa=csv(A["environment_parent_pre_modis.csv"]).set_index("parent_id").loc[fp]
req(aa.pre_modis_support.astype(bool).all(),"H1 source quality")
for k in ["row","col","native_count","within_entropy","between_js","RH98","x","y","mean_foliage_height","log_integrated_pavd"]:
    close("forest_source_"+k,forest[k].to_numpy(),aa[k].to_numpy())
req(np.array_equal(forest.region,aa.region),"H1 source regions")
REGIONS={"Europe":(-12,40,35,72),"North_America":(-170,-50,15,70),"East_Asia":(73,146,15,60),
         "South_America":(-90,-30,-60,15),"Africa":(-20,52,-35,35),"Australasia":(110,180,-50,-10)}
u=np.union1d(np.flatnonzero(M0.any(0)),fp);row=u//360;col=u%360
x=tr[2]+(col+.5)*tr[0];y=tr[5]+(row+.5)*tr[4]
lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(x,y)
region=np.full(len(u),"other",dtype="U24")
for g,(x0,x1,y0,y1) in REGIONS.items():
    j=(lon>=x0)&(lon<x1)&(lat>=y0)&(lat<y1);req((region[j]=="other").all(),"window disjoint");region[j]=g
M=sparse.csr_matrix(M0[:,u].T.astype(float));n=np.asarray(M.sum(1)).ravel()
D=pd.DataFrame({"parent_id":u,"row":row,"col":col,"x":x,"y":y,"lon":lon,"lat":lat,"range_window":region,
                "mapped_richness":n.astype(int),"forest_H1_quality":np.isin(u,fp).astype(int)})
loc={p:i for i,p in enumerate(names)};Z=np.full((len(names),12),np.nan);st=np.full(len(names),"unknown",dtype="U10")
records=json.loads(T["strategy_source_mapping.json"]);req(len(records)==1035,"strategy source")
STR=["A","Ar","G","S"];FOOD=["plant","vertebrate","invertebrate"]
for a in records:
    j=loc[a["species"]];req(st[j]=="unknown" and a["family"]==fam[j] and a["genus"]==gen[j],"strategy exact taxonomy")
    st[j]=a["stratum"];v=np.asarray(a["diet"],float);req((v>=0).all() and abs(v.sum()-1)<1e-10,"diet simplex")
    t=np.zeros((4,3));t[STR.index(st[j])]=v;Z[j]=t.ravel()
known=st!="unknown";nk=np.asarray(M[:,known].sum(1)).ravel()
def divide(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float);return np.divide(a,b,out=np.full(np.broadcast_shapes(a.shape,b.shape),np.nan),where=b>0)
D["classified_richness"]=nk.astype(int);D["unclassified_richness"]=(n-nk).astype(int);D["strategy_coverage"]=divide(nk,n)
comp=divide(M[:,known]@Z[known],nk[:,None])
close("strategy_simplex",comp[nk>0].sum(1),np.ones(int((nk>0).sum())))
for i,s in enumerate(STR):
    D["count_"+s]=np.asarray(M[:,st==s].sum(1)).ravel().astype(int)
    for j,f in enumerate(FOOD):D[s+"_"+f]=comp[:,i*3+j]
for j,f in enumerate(FOOD):D["diet_"+f]=comp.reshape(len(D),4,3).sum(1)[:,j]
close("category_closure",D[["count_"+s for s in STR]].sum(1).to_numpy(),nk)
for tag,labels in [("family",fam),("genus",gen)]:
    groups=np.array(sorted(set(labels)));B=np.column_stack([labels==g for g in groups]).astype(float)
    D[tag+"_richness"]=np.count_nonzero(M@B,axis=1)
old55=csv(T["primary_strategy_atlas.csv.gz"],compression="gzip")
req(len(old55)==8422,"B55 archived primary cells")
old55["parent_id"]=old55.row.astype(int)*360+old55.col.astype(int)
req(old55.parent_id.is_unique,"B55 parent key")
o=D.set_index("parent_id").loc[old55.parent_id]
close("B55 original richness",o.mapped_richness,old55.richness)
close("B55 classified counts",o.classified_richness,old55.known_richness)
for k in [s+"_"+f for s in STR for f in FOOD]:close("B55_"+k,o[k],old55[k])
# Trait-specific composition, source complete cases only.
ft=csv(V["fine_trait_mapping.csv"]).set_index("species").loc[names]
req(np.array_equal(ft.family,fam) and np.array_equal(ft.genus,gen),"B57 exact taxonomy")
vs=json.loads(V["result.json"])["source"];traits={}
for domain,cols,nn in [("physical",["AR","WL_N_m2"],264),("skeletal",["LD3_FL","LD5_FL"],76),("sensory",["EO","CD"],105)]:
    z=ft[cols].to_numpy(float);k=np.isfinite(z).all(1)&(z>0).all(1);req(k.sum()==nn,domain+" roster")
    zz=np.log(z[k]);mu=zz.mean(0);sd=zz.std(0)
    close(domain+" source_mean",mu,np.array(vs["scales"][domain]["mean_log"]))
    close(domain+" source_sd",sd,np.array(vs["scales"][domain]["sd_log"]))
    zz=(zz-mu)/sd;mk=M[:,k];n1=np.asarray(mk.sum(1)).ravel()
    q=divide(mk@zz,n1[:,None]);fd=2*(divide(mk@(zz*zz).sum(1),n1)-(q*q).sum(1))
    req(np.all(fd[np.isfinite(fd)]>=-1e-9),"FD nonnegative")
    D[domain+"_known_richness"]=n1.astype(int);D[domain+"_coverage"]=divide(n1,n);D[domain+"_rao_Q"]=np.maximum(fd,0)
    for j,c in enumerate(cols):D[domain+"_CWM_logz_"+c]=q[:,j]
    traits[domain]=(k,zz,cols)
# Verify all H1 counts; no re-scoring.
o=D.set_index("parent_id").loc[fp]
for a0,b0 in [("classified_richness","known_richness"),("unclassified_richness","unknown_richness"),("strategy_coverage","known_coverage")]+[("count_"+s,"count_"+s) for s in STR]:
    if a0=="strategy_coverage":
        # B58B used 0 by convention when mapped richness=0. This atlas
        # deliberately keeps undefined proportions NA, without changing counts.
        pos=forest.richness.to_numpy()>0
        oldcov=forest[b0].to_numpy(float);newcov=o[a0].to_numpy(float)
        req((oldcov[~pos]==0).all() and np.isnan(newcov[~pos]).all(),"zero denominator convention")
        close("H1_strategy_coverage_positive_denominator",newcov[pos],oldcov[pos])
        print("B58V_ZERO_RICHNESS",int((~pos).sum()),flush=True)
    else:
        close("H1_"+a0,o[a0].to_numpy(),forest[b0].to_numpy())
# GEDI: identical B58A winner by source-region native-center counts.
e=npz(E["gedi_absolute_profiles.npz"]);pavd=e["mean_PAVD"].astype(float);te=e["transform"]
req(pavd.shape==(167361,16) and e["complete"].all() and e["valid"].all() and int(e["epsg"])==6933 and np.array_equal(e["height_edges_m"],np.arange(0,81,5)),"GEDI source grid")
req(np.isfinite(pavd).all() and (pavd>=0).all() and (pavd.sum(1)>0).all(),"positive PAVD")
P=pavd/pavd.sum(1)[:,None]
ex=te[2]+(e["col"]+.5)*te[0];ey=te[5]+(e["row"]+.5)*te[4]
rr=np.floor((ey-tr[5])/tr[4]).astype(int);cc=np.floor((ex-tr[2])/tr[0]).astype(int)
req(((rr>=0)&(rr<142)&(cc>=0)&(cc<360)).all(),"native centers")
parent=rr*360+cc;reg=np.asarray(e["regions"])[e["region"].astype(int)]
order=list(REGIONS);rank=np.array([order.index(str(a)) for a in reg]);rc=np.zeros((51120,len(order)),int);np.add.at(rc,(parent,rank),1)
winner=rc.argmax(1);keep=rank==winner[parent];uu,iv,counts=np.unique(parent[keep],return_inverse=True,return_counts=True)
j=np.searchsorted(uu,fp);req(np.array_equal(uu[j],fp),"GEDI parent join")
req(np.array_equal(np.array(order)[winner[fp]],forest.region),"winning region")
def avg(a):return np.bincount(iv,weights=np.asarray(a)[keep],minlength=len(uu))/counts
def entropy(p):
    l=np.zeros_like(p);np.log(p,out=l,where=p>0);return -(p*l).sum(-1)
pb=np.column_stack([avg(P[:,k]) for k in range(16)])[j]
pm=np.column_stack([avg(pavd[:,k]) for k in range(16)])[j]
ff=avg(entropy(P))[j];jj=entropy(pb)-ff
close("GEDI native_count",counts[j],forest.native_count)
close("GEDI within_entropy",ff,forest.within_entropy)
close("GEDI between_JS",np.maximum(jj,0),forest.between_js)
close("GEDI foliage_centroid",pb@np.arange(2.5,80,5),forest.mean_foliage_height)
close("GEDI integrated_PAVD",np.log(pm.sum(1)*5),forest.log_integrated_pavd)
close("GEDI normalized profile",pb.sum(1),np.ones(len(fp)))
fol=forest[["parent_id","row","col","region","native_count","RH98","within_entropy","between_js","mean_foliage_height","log_integrated_pavd"]].copy()
for i in range(16):
    fol[f"foliage_mass_{5*i}_{5*i+5}m"]=pb[:,i];fol[f"mean_PAVD_{5*i}_{5*i+5}m"]=pm[:,i]
writecsv("forest_environment_original.csv.gz",forest)
writecsv("forest_foliage_profiles.csv.gz",fol)
# All H1 rows, including possible zero richness; missing known traits never assigned.
fidx=np.searchsorted(u,fp);req(np.array_equal(u[fidx],fp),"global-forest native join")
fk,zz,wcols=traits["physical"];B=M[fidx][:,fk].tocsr();nn=np.asarray(B.sum(1)).ravel();N=n[fidx];unknown=N-nn
scenarios={"WL":(1,1.),"weak_WL":(1,.5),"reverse_WL":(1,-1.),"AR":(0,1.),"null":(1,0.)}
vertical=[];vraster=forest[["parent_id","region"]].copy()
mean=divide(B@zz,nn[:,None]);qtotal=np.maximum(2*(divide(B@(zz*zz).sum(1),nn)-(mean*mean).sum(1)),0)
for sn,(axis,beta) in scenarios.items():
    logits=beta*zz[:,axis];q=expit(logits);up=B@q;down=nn-up
    zu=B@(q[:,None]*zz);zl=B@((1-q)[:,None]*zz)
    mu=divide(zu,up[:,None]);ml=divide(zl,down[:,None])
    qU=np.maximum(2*(divide(B@(q*(zz*zz).sum(1)),up)-(mu*mu).sum(1)),0)
    qL=np.maximum(2*(divide(B@((1-q)*(zz*zz).sum(1)),down)-(ml*ml).sum(1)),0)
    m=divide(up,nn);bet=2*m*(1-m)*((mu-ml)**2).sum(1)
    ix=nn>0;close(sn+"_FD conservation",(m*qU+(1-m)*qL+bet)[ix],qtotal[ix])
    frac=np.divide(bet,qtotal,out=np.full(len(nn),np.nan),where=qtotal>1e-12)
    close(sn+"_known_mass",up+down,nn)
    prev=None
    for K in [1.,2.,4.]:
        lo=B@expit(logits-np.log(K));hi=B@expit(logits+np.log(K))
        low=divide(lo,N);high=divide(hi+unknown,N)
        req((lo<=up+1e-10).all() and (hi>=up-1e-10).all() and (hi+unknown<=N+1e-10).all(),"scenario bounds")
        if prev is not None:req((lo<=prev[0]+1e-10).all() and (hi>=prev[1]-1e-10).all(),"K nesting")
        prev=lo,hi
        a=pd.DataFrame({"parent_id":fp,"region":forest.region,"scenario":sn,"K":K,"mapped_richness":N.astype(int),
          "physical_known":nn.astype(int),"physical_unknown":unknown.astype(int),"known_nominal_upper_mass":up,"known_nominal_lower_mass":down,
          "known_upper_mass_lower":lo,"known_upper_mass_upper":hi,"full_pool_upper_fraction_lower":low,"full_pool_upper_fraction_upper":high,
          "full_pool_lower_fraction_lower":1-high,"full_pool_lower_fraction_upper":1-low,
          "full_pool_no_height_lower":np.where(N>0,0.,np.nan),"full_pool_no_height_upper":np.where(N>0,1.,np.nan),
          "known_wing_FD_total":qtotal,"known_wing_FD_upper":qU,"known_wing_FD_lower":qL,"known_between_fraction":frac})
        vertical.append(a)
        for k,v in [("upper_lo",low),("upper_hi",high)]:vraster[f"{sn}_K{int(K)}_{k}"]=v
    vraster[sn+"_known_upper_fraction"]=m;vraster[sn+"_known_between_FD_fraction"]=frac
Vt=pd.concat(vertical,ignore_index=True);writecsv("forest_two_band_scenarios.csv.gz",Vt)
# Archived B48 distinct matched map roster, no recomputation or substitution.
B48=load("b48.zip","56fab55b98e4bf90b4012c570d5a6df838528462fea531d13f1b72ef65c27330",["parent_two_band_scenarios.csv.gz","result.json"])
b48=csv(B48["parent_two_band_scenarios.csv.gz"],compression="gzip")
req(len(b48)==444960 and set(b48.source)=={"PHYLACINE","MDD"},"archived B48 scenario rows")
b48["parent_id"]=b48.parent_row.astype(int)*360+b48.parent_col.astype(int)
req(b48.parent_id.between(0,51119).all(),"B48 native IDs")
b48["B58V_forest_quality"]=b48.parent_id.isin(fp);rm=forest.set_index("parent_id").region
b48["B58V_same_forest_region"]=b48.region==b48.parent_id.map(rm)
writecsv("archived_B48_paired_map_scenarios.csv.gz",b48)
# Resource forecasts and pair bounds at their actual botanical-area grain.
F=load("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["parent_botanical_area.csv","result.json"])
cross=csv(F["parent_botanical_area.csv"],dtype={"area":str,"parent_id":int},keep_default_na=False)
req(len(cross)==1759 and cross.parent_id.is_unique and set(cross.parent_id)<=set(fp),"botanical parent crosswalk")
req((cross.area_status=="UNIQUE").sum()==1645,"unique botanical parent")
writecsv("parent_botanical_area_crosswalk.csv",cross)
D["botanical_area"]=D.parent_id.map(cross[cross.area_status=="UNIQUE"].set_index("parent_id").area)
H=load("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937",["result.json","frugivory_primary_predictions.csv","nectarivory_min10_predictions.csv","frugivory_primary_strict_crossfit.csv","nectarivory_min10_strict_crossfit.csv"])
h=json.loads(H["result.json"]);resource={}
for tag,stem in [("fruit","frugivory_primary"),("nectar_secondary","nectarivory_min10")]:
    p=csv(H[stem+"_predictions.csv"],dtype={"area":str,"level2":str});req(not p.duplicated(["bat","area","level2"]).any(),"held prediction key")
    p["CF_loss"]=(p.CF-p.mapped_fraction)**2;p["CFR_loss"]=(p.CFR-p.mapped_fraction)**2
    g=p.groupby(["level2","bat"])[["CF_loss","CFR_loss"]].mean();loss=g.groupby("level2").mean().mean()
    ref=h[tag]["strict"]["all_eligible_pairs"]
    close(tag+"_B58H_baseline",np.array([loss.CF_loss]),np.array([ref["CF"]]))
    close(tag+"_B58H_full",np.array([loss.CFR_loss]),np.array([ref["CFR"]]))
    req(len(g)==h[tag]["strict"]["eligible_pairs"],"held species-fold support")
    c=csv(H[stem+"_strict_crossfit.csv"],index_col=0)
    c.index.name="bat";c=c.reset_index().melt(id_vars=["bat"],var_name="area",value_name="strict_documented_food_fraction")
    writecsv(tag+"_held_area_forecasts.csv.gz",p);writecsv(tag+"_strict_resource_fraction.csv.gz",c)
    resource[tag]={"held_prediction_rows":len(p),"species":p.bat.nunique(),"held_areas":p.area.nunique(),"folds":p.level2.nunique(),"species_fold_pairs":len(g),
        "CF_MSE":float(loss.CF_loss),"CFR_MSE":float(loss.CFR_loss),"improvement":float(1-loss.CFR_loss/loss.CF_loss),"strict_area_species_values":int(c.strict_documented_food_fraction.notna().sum())}
    D[tag+"_forecast_area_flag"]=D.botanical_area.isin(set(p.area)).astype(int)
J=load("b58s.zip","e59fbd04b3eaaf736ad9eb9a2d27159753439412c74477dc8633801b132409ad",["result.json","primary_pair_bounds.csv","nectar_secondary_pair_bounds.csv"])
js=json.loads(J["result.json"]);pair_summary={}
for tag in ["primary","nectar_secondary"]:
    p=csv(J[tag+"_pair_bounds.csv"],dtype={"area":str,"group":str});w=p.original_conditional_weight
    close(tag+"_B58S_weight",np.array([w.sum()]),np.array([1.]))
    close(tag+"_B58S_overlap",np.array([w@p.horizontal_overlap]),np.array([js["arms"][tag]["horizontal_reference_overlap"]]))
    writecsv(tag+"_documented_resource_height_pair_bounds.csv.gz",p)
    rows=[]
    for a,r0 in p.groupby("area"):
        w0=r0.original_conditional_weight.to_numpy();w0=w0/w0.sum()
        rows.append({"area":a,"group":r0.group.iloc[0],"pair_rows":len(r0),"horizontal_reference_overlap":float(w0@r0.horizontal_overlap),
             "balanced_flexible_lower":float(w0@r0.balanced_flexible_lower),"balanced_flexible_upper":float(w0@r0.balanced_flexible_upper),
             "zero_documented_shared_fraction":float(w0@(r0.shared_present==0))})
    ps=pd.DataFrame(rows);writecsv(tag+"_resource_overlap_area_summary.csv",ps)
    pair_summary[tag]={"rows":len(p),"areas":len(ps),"groups":p.group.nunique(),"weighted_horizontal_overlap":float(w@p.horizontal_overlap)}
    D[tag+"_resource_overlap_area_flag"]=D.botanical_area.isin(set(ps.area)).astype(int)
D["forest_region"]=D.parent_id.map(rm)
writecsv("global_native_parent_atlas.csv.gz",D)
# Aggregate raster layers, explicit NaN/no-data; no raw species masks.
TRANS=Affine(*tr);NODATA=-9999.;MANIFEST={}
def raster(name,df,cols,description):
    a=np.full((len(cols),np.prod(shape)),NODATA,dtype=np.float32);ids=df.parent_id.to_numpy(int)
    for j,k in enumerate(cols):
        v=df[k].to_numpy(float);req(np.isfinite(v[np.isfinite(v)]).all(),"numeric raster")
        a[j,ids[np.isfinite(v)]]=v[np.isfinite(v)].astype(np.float32)
    a=a.reshape((len(cols),)+shape);p=OUT/name
    with rasterio.open(p,"w",driver="GTiff",height=shape[0],width=shape[1],count=len(cols),dtype="float32",crs="EPSG:6933",transform=TRANS,nodata=NODATA,compress="deflate",predictor=3) as dst:
        dst.write(a);dst.update_tags(interpretation=description,stage="B58V",calibrated_height="false")
        for j,k in enumerate(cols,1):dst.set_band_description(j,k)
    with rasterio.open(p) as src:
        req(src.crs.to_epsg()==6933 and src.transform==TRANS and src.nodata==NODATA and src.descriptions==tuple(cols) and np.array_equal(src.read(),a),"raster readback "+name)
    MANIFEST[name]={"bands":cols,"meaning":description,"finite_pixels_per_band":(a!=NODATA).sum((1,2)).tolist(),"sha256":sha(p.read_bytes())}
    AUDIT["raster_readback_"+name]=0.
globalcols=["mapped_richness","classified_richness","unclassified_richness","strategy_coverage","family_richness","genus_richness"]+["count_"+s for s in STR]+["diet_"+f for f in FOOD]+[s+"_"+f for s in STR for f in FOOD]+[k for k in D if k.startswith(("physical_","skeletal_","sensory_"))]
raster("global_mapped_composition.tif",D,globalcols,"Mapped potential range assemblage; equal source-known species; no observed occupancy or density")
raster("forest_foliage_profiles.tif",fol,[k for k in fol if k.startswith(("foliage_mass_","mean_PAVD_"))]+["RH98","native_count","within_entropy","between_js"],"Measured source mean vegetation profiles only; 5m absolute bins; no bat-use values")
raster("forest_two_band_scenarios.tif",vraster,[k for k in vraster if k not in ["parent_id","region"]],"Hypothetical relative two-band mass bounds; no calibrated height, no altitude cutoff")
flags=["forest_H1_quality","fruit_forecast_area_flag","nectar_secondary_forecast_area_flag","primary_resource_overlap_area_flag","nectar_secondary_resource_overlap_area_flag"]
raster("evidence_support_masks.tif",D,flags,"Support flag only; no fine-grid resource forecast. Zero is outside listed support, not ecological absence.")
savej(OUT/"raster_manifest.json",MANIFEST)
# Portable species catalogue, no geographic raster clones.
species=pd.DataFrame({"species":names,"family":fam,"genus":gen,"strategy":st,"positive_range_cell_count":M0.sum(1)})
for j,f in enumerate(FOOD):species["diet_"+f]=Z.reshape(len(names),4,3).sum(1)[:,j]
for k in ["AR","WL_N_m2","LD3_FL","LD5_FL","EO","CD"]:species[k]=ft[k].to_numpy()
writecsv("source_taxon_catalogue.csv",species)
# Source-wide aggregate overview, not a calibrated map of flight.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
def grid(df,k):
    g=np.full(np.prod(shape),np.nan);g[df.parent_id.to_numpy(int)]=df[k].to_numpy(float);return g.reshape(shape)
fig,ax=plt.subplots(2,2,figsize=(13,7.2),constrained_layout=True)
for a,df,k,t in [(ax[0,0],D,"mapped_richness","Mapped bat richness (range maps)"),(ax[0,1],D,"diet_plant","Mean reported plant diet fraction"),
                 (ax[1,0],fol,"within_entropy","Measured within-column foliage entropy"),(ax[1,1],vraster,"WL_K2_upper_hi","Upper bound: WL scenario, K=2")]:
    im=a.imshow(grid(df,k),interpolation="nearest");a.set_title(t,fontsize=10);a.set_xticks([]);a.set_yticks([]);fig.colorbar(im,ax=a,shrink=.73)
fig.suptitle("B58V | Native equal-area grid — evidence and hypothetical allocation kept separate",fontsize=12)
fig.savefig(OUT/"atlas_overview.png",dpi=180);plt.close(fig)
# Summary, exact counts and coverage.
phys=D.set_index("parent_id").loc[fp];forest_n=int(N.sum())
wq=phys.physical_known_richness.to_numpy()
result={"stage":"B58V integrated evidence atlas v0.1","height_calibrated":False,"new_hypothesis_scores":False,
 "native_grid":{"shape":list(shape),"epsg":6933,"transform":tr.tolist(),"positive_mapped_cells":15206,"taxa":1141,"incidences":335117,"atlas_rows":len(D)},
 "source_trait_taxa":{"strategy":int(known.sum()),"physical":int(traits["physical"][0].sum()),"skeletal":int(traits["skeletal"][0].sum()),"sensory":int(traits["sensory"][0].sum())},
 "forest":{"quality_parents":len(forest),"native_profiles":int(forest.native_count.sum()),"mapped_taxa":int(M0[:,fp].any(1).sum()),"mapped_incidence":forest_n,
    "physical_known_incidence":int(nn.sum()),"physical_coverage_incidence":float(nn.sum()/forest_n),"no_mapped_species_cells":int((N==0).sum()),"no_physical_trait_cells":int((nn==0).sum()),"scenario_rows":len(Vt)},
 "B48_archive":{"rows":len(b48),"unique_region_parent":len(b48[["region","parent_id"]].drop_duplicates()),"unique_native_parent":b48.parent_id.nunique(),
    "native_parent_in_B58_quality":int(b48.loc[b48.B58V_forest_quality,"parent_id"].nunique()),"matching_region_parent":len(b48.loc[b48.B58V_same_forest_region,["region","parent_id"]].drop_duplicates())},
 "resource":resource,"pair_bounds":pair_summary,"rasters":{k:len(v["bands"]) for k,v in MANIFEST.items()},"audit":AUDIT,"source_receipts":RECEIPTS}
# Equal-region -> 5x5 block -> parent weights for a clearly labelled, descriptive atlas summary.
ww=np.zeros(len(forest))
for g,q in forest.groupby("region"):
    b=q.row.to_numpy(int)//5*1000+q.col.to_numpy(int)//5;_,inv,cnt=np.unique(b,return_inverse=True,return_counts=True);ww[q.index]=1/(forest.region.nunique()*len(cnt)*cnt[inv])
close("forest_region_weights",np.array([ww.sum()]),np.array([1.]))
s=Vt[(Vt.scenario=="WL")&(Vt.K==2)].reset_index(drop=True);ok=N>0
req(np.array_equal(s.parent_id,fp),"scenario ordering")
w=ww[ok]/ww[ok].sum()
result["forest"]["WL_K2_equal_region_block_mean_upper_interval"]=[float(w@s.loc[ok,"full_pool_upper_fraction_lower"]),float(w@s.loc[ok,"full_pool_upper_fraction_upper"])]
result["forest"]["WL_K2_equal_region_block_mean_interval_width"]=float(w@(s.loc[ok,"full_pool_upper_fraction_upper"]-s.loc[ok,"full_pool_upper_fraction_lower"]))
savej(OUT/"result.json",result)
print("B58V_RESULT",json.dumps({k:v for k,v in result.items() if k not in ["source_receipts","audit"]},allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
print("B58V_AUDIT",json.dumps(AUDIT),flush=True)
