"""B60K fixed saved-output location sensitivity, without matching or fitting."""
import io,json,hashlib,sys,zipfile
from pathlib import Path
from itertools import combinations
import numpy as np,pandas as pd
from pyproj import Transformer
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def archive(f,pin):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" hash")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC");return z
def csv(z,n,**kw):
    a=[v for v in z.namelist() if v.endswith(n)];req(len(a)==1,n+" unique");return pd.read_csv(io.BytesIO(z.read(a[0])),**kw)
F=archive("b60f.zip","e0bf4219a2a335f8b1ff962867e5aea5b8821adb26e42136cdaf6e04cb99f065")
G=archive("b60h.zip","3d333fd75c91b2d2cbf867d5b26c4df81b457b9795fc7119c53c12204182f0c7")
D=csv(G,"local_1km_full_gedi_profiles.csv");A=csv(G,"candidate_anchors_not_collocated.csv")
R=csv(F,"cumulative_resource_bounds.csv",dtype={"group":str})
req(len(D)==638 and not D.duplicated(["row","col"]).any(),"native grid")
def boolcol(v):
    q=v.astype(str).str.lower();req(q.isin(["true","false"]).all(),"bool");return q.eq("true").to_numpy()
valid=boolcol(D.complete_profile_ge10)&boolcol(D.RH98_valid_ge10)
req(valid.sum()==465,"complete source")
req(len(A)==12 and (~boolcol(A.exact_fruit_plot_verified)).all(),"candidate anchors")
E=[200,700,1200,1700,2200,2700]
H=[5,10,15,20]
P=Transformer.from_crs(4326,6933,always_xy=True)
x,y=P.transform(D.lon.to_numpy(),D.lat.to_numpy());ax,ay=P.transform(A.lon.to_numpy(),A.lat.to_numpy())
D["pixel_id"]=D.row.astype(str)+":"+D.col.astype(str)
pool={e:set() for e in E};neigh=[]
for i,a in A.iterrows():
    e=int(a.reported_elevation_m)
    if e not in E:continue
    distance=np.hypot(x-ax[i],y-ay[i])
    for radius in [1,2,5]:
        loc=distance<=radius*1000
        q=loc&valid
        pool[e].update(np.flatnonzero(q).tolist())
        for h in H:
            v=D.loc[q,f"foliage_ge{h}m"].to_numpy(float)
            req(np.isfinite(v).all() and ((v>=0)&(v<=1+1e-10)).all(),"foliage fraction")
            neigh.append({"source":a.coordinate_source,"elevation":e,"locality":a.locality,"radius_km":radius,"h":h,"cells":int(loc.sum()),"valid":len(v),"foliage_min":float(v.min()) if len(v) else np.nan,"foliage_median":float(np.median(v)) if len(v) else np.nan,"foliage_max":float(v.max()) if len(v) else np.nan})
N=pd.DataFrame(neigh);N.to_csv(OUT/"all_neighborhoods.csv",index=False)
arms=["ripe_primary","ripe_plausible","ripe_exact_binomial"]
weights=["plant","equal_site","equal_taxon","recorded_abundance"]
r=R[(R.scope=="elevation")&R.arm.isin(arms)&R.weight.isin(weights)&R.threshold_m.isin(H)].copy()
r["elevation"]=r.group.astype(int);r["h"]=r.threshold_m.astype(int)
req(len(r)==len(arms)*len(weights)*len(E)*len(H) and not r.duplicated(["arm","weight","elevation","h"]).any(),"fixed comparison roster")
J=r.merge(N,on=["elevation","h"],validate="many_to_many")
J["difference_min"]=J.foliage_min-J.resource_upper;J["difference_max"]=J.foliage_max-J.resource_lower
J["status"]=np.where(J.valid==0,"NO_SUPPORT",np.where(J.difference_min>1e-12,"FOLIAGE_ABOVE_CROP",np.where(J.difference_max<-1e-12,"FOLIAGE_BELOW_CROP","OVERLAP")))
J.to_csv(OUT/"neighborhood_sensitivity.csv",index=False)
U=[]
for e in E:
    q=np.array(sorted(pool[e]),int);req(len(q)>0,"nonempty union")
    for h in H:
        v=D.iloc[q][f"foliage_ge{h}m"].to_numpy(float)
        U.append({"elevation":e,"h":h,"union_valid_pixels":len(q),"union_foliage_min":float(v.min()),"union_foliage_max":float(v.max())})
U=pd.DataFrame(U)
B=r.merge(U,on=["elevation","h"],validate="many_to_one")
B["difference_min"]=B.union_foliage_min-B.resource_upper;B["difference_max"]=B.union_foliage_max-B.resource_lower
B["status"]=np.where(B.difference_min>1e-12,"FOLIAGE_ABOVE_CROP",np.where(B.difference_max<-1e-12,"FOLIAGE_BELOW_CROP","OVERLAP"))
B.to_csv(OUT/"all_candidate_union_sensitivity.csv",index=False)
pairs=[]
for (arm,w,h),t in B.groupby(["arm","weight","h"]):
    t=t.set_index("elevation")
    for a,b in combinations(E,2):
        u,v=t.loc[a],t.loc[b]
        crop=(1 if v.resource_lower>u.resource_upper+1e-12 else -1 if v.resource_upper<u.resource_lower-1e-12 else 0)
        fol=(1 if v.union_foliage_min>u.union_foliage_max+1e-12 else -1 if v.union_foliage_max<u.union_foliage_min-1e-12 else 0)
        pairs.append({"arm":arm,"weight":w,"h":int(h),"low_elevation":a,"high_elevation":b,"crop_order":crop,"foliage_order":fol,"robust_inversion":crop*fol==-1,"pixel_overlap":len(pool[a]&pool[b])})
Q=pd.DataFrame(pairs);Q.to_csv(OUT/"rank_interval_comparison.csv",index=False)
def rec(t):return t.astype(object).where(pd.notna(t),None).to_dict("records")
summary=[]
for (arm,w,h),t in B.groupby(["arm","weight","h"]):
    j=J[(J.arm==arm)&(J.weight==w)&(J.h==h)]
    q=Q[(Q.arm==arm)&(Q.weight==w)&(Q.h==h)]
    summary.append({"arm":arm,"weight":w,"h":int(h),"elevations_strict_above":int(t.status.eq("FOLIAGE_ABOVE_CROP").sum()),"elevations_strict_below":int(t.status.eq("FOLIAGE_BELOW_CROP").sum()),"nonempty_neighborhoods":int((j.valid>0).sum()),"missing_neighborhoods":int((j.valid==0).sum()),"strict_above_neighborhoods":int(j.status.eq("FOLIAGE_ABOVE_CROP").sum()),"strict_below_neighborhoods":int(j.status.eq("FOLIAGE_BELOW_CROP").sum()),"strict_crop_rank_pairs":int(q.crop_order.ne(0).sum()),"strict_foliage_rank_pairs":int(q.foliage_order.ne(0).sum()),"robust_inversions":int(q.robust_inversion.sum())})
S=pd.DataFrame(summary);S.to_csv(OUT/"summary.csv",index=False)
result={"stage":"B60K","effect_fitting":False,"primary_10m":rec(B[(B.arm=="ripe_primary")&(B.weight=="plant")&(B.h==10)][["elevation","plants","resource_lower","resource_upper","union_valid_pixels","union_foliage_min","union_foliage_max","difference_min","difference_max","status"]]),"primary_summaries":rec(S[S.arm=="ripe_primary"]),"sensitivity_10m":rec(S[(S.arm!="ripe_primary")&(S.h==10)]),"candidate_neighborhoods":int(len(N)/len(H)),"neighborhoods_with_valid":int(len(N[N.valid>0])/len(H)),"pixel_overlap_pairs":rec(Q[(Q.arm=="ripe_primary")&(Q.weight=="plant")&(Q.h==10)][["low_elevation","high_elevation","pixel_overlap","crop_order","foliage_order","robust_inversion"]]),"limits":"Descriptive regional juxtaposition across noncollocated years and denominators. Missing neighborhoods unknown; no ecological p-values, no true resource density, no bat use, no causal inference."}
(OUT/"result.json").write_text(dump(result));print("B60K_RESULT",dump(result),flush=True)
