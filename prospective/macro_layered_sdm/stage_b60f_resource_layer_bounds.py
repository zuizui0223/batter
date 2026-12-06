"""B60F: exact resource interval marginal bounds; audit existing GEDI spatial support."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from pyproj import Transformer,Geod
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def member(f,pin,n,mp=None):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC");a=[x for x in z.namelist() if x.endswith(n)];req(len(a)==1,n+" unique");r=z.read(a[0])
    if mp:req(sha(r)==mp,n+" SHA")
    return r
B=member("b60e.zip","f75b6438266d5a3b4998bc78db1251df66c64338b431b513a7aaaa38128fa607","ripe_plant_audit.csv")
D=pd.read_csv(io.BytesIO(B),keep_default_na=False)
req(len(D)==983 and D.Plant_ID.is_unique,"ripe audit")
for c in ["Elevation_m","P_Height_m","P_DBH_cm","F_Min_Height_m","F_Max_Height_m","F_Abundance_P","F_Abundance_G"]:
    D[c]=pd.to_numeric(D[c],errors="coerce")
def flag(c):
    v=D[c].astype(str).str.lower();req(v.isin(["true","false"]).all(),c+" bool");return v=="true"
pri=flag("primary");plausible=~flag("above_plant");strict=flag("strict_binomial")
wide=flag("valid_bounds")&flag("attached")&D.taxon.ne("")
req(pri.sum()==830 and (pri&plausible).sum()==820 and (pri&strict).sum()==455,"B60E fixed roster")
EDGES=np.arange(0,81,5,dtype=float);START=EDGES;END=np.r_[EDGES[1:],np.inf];CUT=np.arange(5,36,5,dtype=float)
def arrays(lo,hi):
    lo=np.asarray(lo,float)[:,None];hi=np.asarray(hi,float)[:,None]
    lower=(lo>=START)&(hi<END);upper=(hi>=START)&(lo<END)
    qlo=lo>=CUT;qhi=hi>=CUT
    req((lower<=upper).all() and (lower.sum(1)<=1).all() and (upper.sum(1)>=1).all(),"interval support")
    req((qlo<=qhi).all() and (np.diff(qlo.astype(int),axis=1)<=0).all() and (np.diff(qhi.astype(int),axis=1)<=0).all(),"threshold support")
    return lower,upper,qlo,qhi
# Independent exact construction from attainable bins at interval endpoints and every crossed edge.
for l,h in [(0,0),(5,5),(0,5),(4.9,5.1),(5,10),(8,8),(79,80),(80,81),(0,100)]:
    z=np.r_[l,h,EDGES[(EDGES>=l)&(EDGES<=h)]]
    hit=np.unique(np.searchsorted(EDGES[1:],z,side="right"))
    u=np.isin(np.arange(len(START)),hit)
    q=arrays([l],[h])
    req(np.array_equal(q[1][0],u) and np.array_equal(q[0][0],u&(len(hit)==1)),"constructive audit")
    req(np.array_equal(q[2][0],np.all(z[:,None]>=CUT,axis=0)) and np.array_equal(q[3][0],np.any(z[:,None]>=CUT,axis=0)),"threshold constructive audit")
rows=[];cross=[];cohort=[]
def weights(d,kind):
    if kind=="plant":return np.ones(len(d))
    if kind=="equal_site":return 1/d.groupby("site").Plant_ID.transform("size").to_numpy(float)
    if kind=="equal_taxon":return 1/d.groupby("taxon").Plant_ID.transform("size").to_numpy(float)
    if kind=="recorded_abundance":return d.F_Abundance_P.to_numpy(float)
    raise ValueError(kind)
def groupcalc(d,arm,kind,scope,group):
    if d.empty:return
    w=weights(d,kind);req(np.isfinite(w).all() and (w>0).all(),"positive weights")
    total=w.sum();w=w/total
    l,u,cl,cu=arrays(d.F_Min_Height_m,d.F_Max_Height_m)
    # independent row-wise support test on full observed cohort
    for a,b,q in zip(d.F_Min_Height_m,d.F_Max_Height_m,u):
        j0=np.searchsorted(EDGES[1:],a,side="right");j1=np.searchsorted(EDGES[1:],b,side="right")
        req(np.array_equal(q,(np.arange(len(START))>=j0)&(np.arange(len(START))<=j1)),"observed constructive membership")
    L=w@l;U=w@u;Q=w@cl;V=w@cu
    req(L.sum()<=1+1e-12 and U.sum()>=1-1e-12,"marginal mass bounds")
    req((L<=U+1e-12).all() and (Q<=V+1e-12).all(),"aggregate bounds")
    base={"arm":arm,"weight":kind,"scope":scope,"group":str(group),"plants":len(d),"taxa":d.taxon.nunique(),"sites":d.site.nunique(),"raw_weight_total":float(total)}
    for a,b,m,n in zip(START,END,L,U):
        rows.append({**base,"layer_min_m":float(a),"layer_max_m":float(b) if np.isfinite(b) else None,"lower":float(m),"upper":float(n)})
    # Top-height comparison requires every record to have positive finite plant height.
    top=d.P_Height_m.to_numpy(float);known=np.isfinite(top)&(top>0)
    for j,h in enumerate(CUT):
        T=float(w@(top>=h)) if known.all() else None
        cross.append({**base,"threshold_m":float(h),"resource_lower":float(Q[j]),"resource_upper":float(V[j]),"bound_width":float(V[j]-Q[j]),"top_share":T,"top_minus_resource_lower":T-float(V[j]) if T is not None else None,"top_minus_resource_upper":T-float(Q[j]) if T is not None else None})
for arm,mask in [("ripe_primary",pri),("ripe_plausible",pri&plausible),("ripe_exact_binomial",pri&strict),("ripe_attached_bounds",wide)]:
    d=D[mask].copy();known=np.isfinite(d.F_Abundance_P)&(d.F_Abundance_P>0);w=d.loc[known,"F_Abundance_P"]
    cohort.append({"arm":arm,"plants":len(d),"taxa":d.taxon.nunique(),"point_intervals":int((d.F_Max_Height_m==d.F_Min_Height_m).sum()),"positive_count_weight":int(known.sum()),"zero_count_weight":int(d.F_Abundance_P.eq(0).sum()),"missing_or_negative_count_weight":int((~np.isfinite(d.F_Abundance_P)|(d.F_Abundance_P<0)).sum()),"sum_recorded_weights":float(w.sum()),"max_weight_share":float(w.max()/w.sum()) if len(w) else None,"median_interval_width_m":float((d.F_Max_Height_m-d.F_Min_Height_m).median())})
    for kind in ["plant","equal_site","equal_taxon","recorded_abundance"]:
        t=d[known] if kind=="recorded_abundance" else d
        groupcalc(t,arm,kind,"all","all")
        for g,v in t.groupby("Elevation_m"):groupcalc(v,arm,kind,"elevation",int(g))
        # site-level bounds are always plant/count weighted; equal-site and equal-taxon overall retained.
        if kind in ["plant","recorded_abundance"]:
            for g,v in t.groupby("site"):groupcalc(v,arm,kind,"site",g)
    # Count-weight complete support plant comparator makes effect of weights separable from coverage.
    groupcalc(d[known],arm,"plant","positive_count_subset","all")
L=pd.DataFrame(rows);C=pd.DataFrame(cross);L.to_csv(OUT/"resource_layer_bounds.csv",index=False);C.to_csv(OUT/"cumulative_resource_bounds.csv",index=False);pd.DataFrame(cohort).to_csv(OUT/"cohort_audit.csv",index=False)
def records(t):return t.astype(object).where(pd.notna(t),None).to_dict("records")
def rcut(t):return records(t[["arm","weight","scope","group","plants","threshold_m","resource_lower","resource_upper","top_share","top_minus_resource_lower","top_minus_resource_upper"]])
contrast=[]
for (arm,weight,h),a in C[C.scope=="elevation"].groupby(["arm","weight","threshold_m"]):
    l=a[a.group=="200"];u=a[a.group=="2700"]
    if len(l)==1 and len(u)==1:
        contrast.append({"arm":arm,"weight":weight,"threshold_m":h,"high_minus_low_lower":float(u.resource_lower.iloc[0]-l.resource_upper.iloc[0]),"high_minus_low_upper":float(u.resource_upper.iloc[0]-l.resource_lower.iloc[0])})
pd.DataFrame(contrast).to_csv(OUT/"endpoint_elevation_contrast_bounds.csv",index=False)
# Actual source-native GEDI coverage, not synthetic forest values.
raw=member("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
with np.load(io.BytesIO(raw),allow_pickle=False) as r:
    tr=r["transform"];x=tr[2]+(r["col"]+.5)*tr[0];y=tr[5]+(r["row"]+.5)*tr[4];req(len(x)==167361 and int(r["epsg"])==6933,"native profiles")
    req(r["complete"].all() and r["valid"].all(),"native support")
    lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(x,y)
    reg=np.asarray(r["regions"])[r["region"].astype(int)]
# Published endpoints define a segment, not exact plot points.
ends=np.array([[145+20/60,-(5+44/60)],[145+9/60,-(5+49/60)]])
# Local azimuthal equidistant centered midpoint, distance to straight segment approx (20 km study).
lon0,lat0=ends.mean(0);proj=Transformer.from_crs(4326,f"+proj=aeqd +lat_0={lat0} +lon_0={lon0} +datum=WGS84 +units=m",always_xy=True)
xx,yy=proj.transform(lon,lat);px=np.column_stack([xx,yy]);a=np.array(proj.transform(*ends[0]));b=np.array(proj.transform(*ends[1]));v=b-a;t=np.clip(((px-a)@v)/(v@v),0,1);dd=np.linalg.norm(px-(a+t[:,None]*v),axis=1)
i=int(dd.argmin());box=(lon>=ends[:,0].min())&(lon<=ends[:,0].max())&(lat>=ends[:,1].min())&(lat<=ends[:,1].max())
# Global projection distances can be undefined near antipode; use finite subset explicitly.
req(np.isfinite(dd[i]),"finite nearest")
gedi={"native_profile_count":len(x),"published_endpoints_lonlat":ends.tolist(),"native_centers_in_bbox":int(box.sum()),"native_centers_within_segment_buffer_km":{str(k):int((dd<=k*1000).sum()) for k in [10,25,50]},"nearest_native_center_distance_km":float(dd[i]/1000),"nearest_native_center_lonlat":[float(lon[i]),float(lat[i])],"nearest_source_window":str(reg[i]),"matched_GEDI_local_profile":False,"limits":"Published study endpoints only; no exact individual coordinates, no local footprint matching; no use of nearest profile. 2016 field work predates GEDI."}
(OUT/"gedi_coverage.json").write_text(dump(gedi))
result={"stage":"B60F","effect_fitting":False,"cohorts":cohort,"gedi":gedi,"primary_plant":rcut(C[(C.arm=="ripe_primary")&(C.weight=="plant")&(C.scope=="all")]),"primary_weighted":rcut(C[(C.arm=="ripe_primary")&(C.weight=="recorded_abundance")&(C.scope=="all")]),"plausible_plant":rcut(C[(C.arm=="ripe_plausible")&(C.weight=="plant")&(C.scope=="all")]),"primary_elevation":rcut(C[(C.arm=="ripe_primary")&(C.weight=="plant")&(C.scope=="elevation")&C.threshold_m.isin([5,10,15,20])]),"elevation_contrast":records(pd.DataFrame(contrast).query("arm == 'ripe_primary' and weight == 'plant'")),"limits":"Marginal bounds conditional on reported extrema, equal-plant or recorded-count weights only, not fruit density or bat use. No GEDI matching or proxy fitting."}
(OUT/"result.json").write_text(dump(result));print("B60F_RESULT",dump(result),flush=True)
