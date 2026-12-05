"""E8: archive-relative vertical evidence gaps, no ecological fit."""
import sys, json, hashlib, csv, io, zipfile, urllib.request, re
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
out=Path(sys.argv[3]);out.mkdir(exist_ok=True)
atlas,design=map(Path,sys.argv[1:3])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def check(p,s):
    assert blob(p.read_bytes())==s,(p,s)
    return p
def readj(n,s):return json.loads(check(here/n,s).read_text())
def members(z):
    assert z.testzip() is None
    a={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    assert len(a)==sum(not n.endswith("/") for n in z.namelist())
    return a
assert sha(atlas)=="78896221559adf436113d6ccf9484eaf1e19e4b9c44ffb6b0b46b2ae052b92e4"
assert sha(design)=="ad8a49b154ff180a9aa18cff214a1aef0d48802eb5082eeae95919b6da1178c5"
fit=readj("JDF29_RESULT_20261205.json","b55265000636c27c0385b86e3c3805ff57fc660c")
readj("JDF29_MAP_RESULT_20261205.json","41c8e8c5e89fb460b592bed7b88e46fc5fa62ddf")
readj("JDF29_MONITORING_DESIGN_RESULT_20261205.json","0bb372843900b99086d49cda2e8c14e40cd136db")
external=readj("JDF29_NEW_FOREST_COUNTS_20261205.json","a4d54b2be27f42b6bfe032cf52ccfe0a94ae1589")
names=np.array(fit["full"]["species"]);assert len(names)==29 and names.tolist()==sorted(names)
ix={n:i for i,n in enumerate(names)}
scaled=np.array([fit["full"]["scaled"][n] for n in names])
Xdom=[scaled[:,3:5],scaled[:,1:2]]
audit={"weight_sum":0.,"atlas_order_score_error":0.,"order_tie_differences":0,"parent_order_tie_differences":0,
       "distance_error_km":0.,"partition_error":0.,"monotonicity_violations":0}
with zipfile.ZipFile(atlas) as z:
    m=members(z);cells=pd.read_csv(z.open(m["cells.csv.gz"]),compression="gzip")
    d={w:dict(np.load(z.open(m[f"allocations_{w}.npz"]))) for w in [.25,.5,.75]}
U=d[.5]["horizontal"];N=len(cells)
assert N==17007 and U.shape==(N,29) and (U>0).any(0).sum()==28
assert np.isfinite(U).all() and (U>=0).all() and (U>0).sum(1).min()>=5
audit["weight_sum"]=float(abs(U.sum(1)-1).max());assert audit["weight_sum"]<1e-12
assert not cells.duplicated(["row","col"]).any()
for a in d.values():
    assert a["names"].tolist()==names.tolist()
    assert np.array_equal(a["row"],cells.row) and np.array_equal(a["col"],cells.col) and np.array_equal(a["horizontal"],U)
parents,inv,cnt=np.unique(cells[["parent_row","parent_col"]].values,axis=0,return_inverse=True,return_counts=True)
M=len(parents);assert M==481
first=np.unique(inv,return_index=True)[1]
assert np.max(abs(U-U[first][inv]))<1e-12
# Common upper-share factor cancels from the ranking.
s=np.zeros_like(U)
for X in Xdom:
    xc=X[None,:,:]-(U@X)[:,None,:]
    dist=(xc*xc).sum(2);V=(U*dist).sum(1);assert min(V)>1e-12
    s+=dist/V[:,None]
scores={"U":U,"X":U*np.sqrt(s)}
ind=np.arange(N)[:,None]
orders={p:np.argsort(-np.where(U>0,v,-np.inf),axis=1,kind="stable")[:,:5] for p,v in scores.items()}
with zipfile.ZipFile(design) as z:
    m=members(z)
    for w in [.25,.5,.75]:
        for model in ["J","A"]:
            a=np.load(z.open(m[f"design_{w}_{model}_0.1.npz"]))
            assert np.array_equal(a["row"],cells.row) and np.array_equal(a["col"],cells.col)
            assert a["species"].tolist()==names.tolist()
            for p,v in scores.items():
                prev=a[p+"_order"];o=orders[p]
                assert prev.shape==o.shape
                err=float(abs(v[ind,prev]-v[ind,o]).max())
                audit["atlas_order_score_error"]=max(audit["atlas_order_score_error"],err)
                audit["order_tie_differences"]+=int((prev!=o).sum())
                assert err<1e-12 and np.all(U[ind,prev]>0)
for p,o in orders.items():
    assert np.max(abs(scores[p][ind,o]-scores[p][ind,o[first][inv]]))<1e-12
    audit["parent_order_tie_differences"]+=int((o!=o[first][inv]).sum())
# Exact source registry. Additional references are landscape coordinates, not net sites.
coords=pd.read_csv(check(here.parent/"sdm_forest_inputs.csv","b896c98dd12d178db2e20c13fd8c50f629b41c43"))
check(here.parent.parent/"plant_wing_height/canopy.py","ce7b427b59f76af246e3293d5d36685d17690c37")
sites=coords[["forest","lat","lon"]].copy();sites["provenance"]="archived sdm_forest_inputs.csv"
extra=[
("Dzibilchaltun",21+5/60+32.4/3600,-(89+35/60+51.4/3600),"archived canopy.py; study-area reference"),
("PedrasGrandes",-(28+29/60+1/3600),-(49+15/60+19/3600),"archived canopy.py; study-area reference"),
("Guaribas",-6-48/60,-35-5/60,"Nunes 2013 thesis printed p19 SEMA3; https://repositorio.ufpb.br/jspui/bitstream/tede/4132/1/arquivototal.pdf"),
("Morro_Sao_Pedro",-30-10/60,-51-6/60,"Pires & Fabian 2013 p122 midpoint study-area bounds; https://doi.org/10.5007/2175-7925.2013v26n4p121"),
("Nouragues",4+2/60+30/3600,-52-40/60-30/3600,"Gomes et al. 2020 methods; https://doi.org/10.7717/peerj.10591")]
sites=pd.concat([sites,pd.DataFrame(extra,columns=sites.columns)],ignore_index=True)
assert sites.forest.is_unique and len(sites)==18
sites.to_csv(out/"source_coordinates.csv",index=False)
rows=pd.read_csv(check(here.parent/"field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"))
# Missing source counts are not zero, and never qualifying evidence.
missing=rows[rows[["low","high","records"]].isna().any(axis=1)].copy()
assert len(missing)==2 and missing.forest.eq("Pinkaiti").all() and missing.species.eq("glossophaga_soricina").all()
missing.to_csv(out/"excluded_missing_counts.csv",index=False)
rows=rows.drop(index=missing.index).copy()
assert (rows.low+rows.high==rows.records).all() and (rows.effort_ratio>0).all()
excluded_sites=sorted(set(rows.forest)-set(sites.forest))
rows=rows[rows.forest.isin(sites.forest)].copy()
e=pd.DataFrame(external["rows"],columns=external["columns"])
assert len(e)==31 and (e.low>=e.recapture_low).all() and (e.high>=e.recapture_high).all()
e["low"]-=e.recapture_low;e["high"]-=e.recapture_high
e["method"]="capture";e["condition"]="first_capture";e["source_species"]=e.species
e["records"]=e.low+e.high;e["source"]="external_E4_literal_transcription";e["effort_ratio"]=e.forest.map({"Guaribas":38880/45360,"Morro_Sao_Pedro":1})
rows=pd.concat([rows,e[rows.columns.intersection(e.columns)]],ignore_index=True)
assert len(rows[rows.method=="capture"].forest.unique())==17 and len(rows[rows.method=="acoustic"].forest.unique())==3
assert (rows.low>=0).all() and (rows.high>=0).all() and (rows.effort_ratio>0).all()
assert not rows.duplicated(["forest","method","condition","species"]).any()
def norm(n):return re.sub(r"[\s.]+","_",str(n).strip().casefold())
exact=rows.source_species.map(norm)==rows.species.map(norm)
r=rows[rows.species.isin(names)&exact].copy()
r.to_csv(out/"exact_layer_records.csv",index=False)
ambig={"sturnira_lilium","myotis_nigricans","pteronotus_parnellii","tonatia_saurophila"}
source_summary={"capture_forests":17,"acoustic_forests":3,"unique_landscape_references":len(sites),
    "excluded_forests":excluded_sites,"all_rows_in_region":len(rows),"exact_roster_rows":len(r),"excluded_missing_count_rows":missing[["forest","method","condition","species"]].to_dict("records"),
    "nonexact_roster_rows":rows.loc[rows.species.isin(names)&~exact,["forest","species","source_species","records"]].to_dict("records"),
    "capture_exact_taxa":int(r[(r.method=="capture")&(r.records>0)].species.nunique()),
    "acoustic_exact_taxa":int(r[(r.method=="acoustic")&(r.records>0)].species.nunique()),
    "capture_exact_records":int(r[r.method=="capture"].records.sum()),
    "acoustic_exact_records":int(r[r.method=="acoustic"].records.sum())}
def vectors(lat,lon):
    a,b=np.radians(lat),np.radians(lon)
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
cv=vectors(cells.lat.values,cells.lon.values)
def distance(lat,lon):
    v=vectors(np.array(lat,float),np.array(lon,float))
    x=6371.0088*np.arccos(np.clip(cv@v.T,-1,1))
    # independent haversine verification at fixed evenly spaced cells/sites
    ii=np.linspace(0,N-1,23,dtype=int);jj=np.linspace(0,len(v)-1,min(11,len(v)),dtype=int)
    la=np.radians(cells.lat.values[ii,None]);lo=np.radians(cells.lon.values[ii,None])
    a=np.radians(np.asarray(lat)[jj]);b=np.radians(np.asarray(lon)[jj])
    hav=2*6371.0088*np.arcsin(np.sqrt(np.clip(np.sin((la-a)/2)**2+np.cos(la)*np.cos(a)*np.sin((lo-b)/2)**2,0,1)))
    audit["distance_error_km"]=max(audit["distance_error_km"],float(np.max(abs(x[np.ix_(ii,jj)]-hav))))
    return x
D=distance(sites.lat,sites.lon)
si={n:i for i,n in enumerate(sites.forest)}
def pmean(x):return np.bincount(inv,weights=x,minlength=M)/cnt
def frac(x):
    a=np.asarray(x,float)
    if a.ndim>1:a=a.mean(1)
    return {"native":float(a.mean()),"parent_equal":float(pmean(a).mean())}
def qstats(x):
    a=np.asarray(x,float);finite=a[np.isfinite(a)]
    return {"n_finite":len(finite),"n_missing":int(a.size-len(finite)),"quantile_km":np.quantile(finite,[0,.1,.5,.9,1]).tolist() if len(finite) else None}
def evidence(method,nmin=5,both=False,exclude_new=False,exclude_complex=False):
    all_sites=sorted(set(rows.loc[rows.method==method,"forest"]))
    if exclude_new:all_sites=[s for s in all_sites if s not in ["Guaribas","Morro_Sao_Pedro"]]
    x=r[(r.method==method)&(r.forest.isin(all_sites))&(r.records>=nmin)]
    if both:x=x[(x.low>0)&(x.high>0)]
    if exclude_complex:x=x[~x.species.isin(ambig)]
    z=np.full((N,len(names)),np.inf);n=np.zeros(len(names),int)
    for sp,g in x.groupby("species"):
        ids=[si[s] for s in sorted(set(g.forest))]
        z[:,ix[sp]]=D[:,ids].min(1);n[ix[sp]]=len(ids)
    anyd=D[:,[si[s] for s in all_sites]].min(1)
    assert np.all(z>=anyd[:,None]-1e-8)
    return z,anyd,n
def coverage(order,dist,anyd,R,k):
    z=dist[ind,order[:,:k]];near=anyd<=R;covered=z<=R
    assert not (covered&~near[:,None]).any()
    no_survey=~near[:,None]*np.ones_like(covered,bool)
    no_count=near[:,None]&~covered
    audit["partition_error"]=max(audit["partition_error"],float(abs(covered.astype(int)+no_count+no_survey-1).max()))
    return {"no_survey":frac(no_survey),"nearby_no_count":frac(no_count),"covered":frac(covered),
            "n_cells_nearby_survey":int(near.sum()),
            "conditional_near_survey_coverage_native":float(covered[near].mean()) if near.any() else None,
            "conditional_near_survey_coverage_parent_weighted":float(pmean(covered.mean(1)).sum()/pmean(near.astype(float)).sum()) if near.any() else None,
            "cells_all_covered":int(covered.all(1).sum()),"cells_none_covered":int((~covered).all(1).sum()),
            "cells_at_least_one_covered":int(covered.any(1).sum()),"nearest_species_km":qstats(z)}
def summaries(label,dist,anyd,klist=[3],radii=[100,250,500,1000]):
    s={}
    for p,o in orders.items():
        for k in klist:
            last=-1
            for R in radii:
                v=coverage(o,dist,anyd,R,k);s[f"{p}_{k}_{R}"]=v
                c=v["covered"]["native"];audit["monotonicity_violations"]+=int(c<last-1e-12);last=c
    return s
c,ca,nc=evidence("capture")
a,aa,na=evidence("acoustic")
anyd=np.minimum(ca,aa);bothmethod=np.minimum(c,a)
all_scenarios={"capture_primary":summaries("capture_primary",c,ca,[1,3,5]),
               "acoustic_primary":summaries("acoustic_primary",a,aa),
               "either_method_primary":summaries("either_method_primary",bothmethod,anyd)}
for label,kwargs in [("count1",{"nmin":1}),("count10",{"nmin":10}),("both_layer_detection",{"both":True}),("exclude_new",{"exclude_new":True}),("exclude_complex",{"exclude_complex":True})]:
    v,b,_=evidence("capture",**kwargs);all_scenarios["capture_"+label]=summaries(label,v,b)
# Atlantic BATS exact source readback. Secondary opportunity, never an upper-layer count.
pins={"ATLANTIC_BATS_Capture.csv":"ef1af2d4f2a3ead54bdef403c05eca6bd5fdb6b8","ATLANTIC_BATS_Study_site.csv":"b16f12a538ba92b8455905ab16a7a72f3f19a528","ATLANTIC_BATS_Reference.csv":"cee57b2287a1aabe8241f0c671de5ea76bd88524"}
url="https://raw.githubusercontent.com/LEEClab/Atlantic_series/136aa78f49e14a4160b40b4456f21b7677c625c4/ATLANTIC_BATS/DATASET/2018_02_d21/"
def public_table(f):
    with urllib.request.urlopen(urllib.request.Request(url+f,headers={"User-Agent":"Academic source verification"}),timeout=60) as res:b=res.read(10*1024**2+1)
    assert len(b)<=10*1024**2 and blob(b)==pins[f]
    try:
        t=b.decode("utf-8-sig");encoding="utf-8-sig" if b.startswith(b"\xef\xbb\xbf") else "utf-8"
    except UnicodeDecodeError:t=b.decode("cp1252");encoding="cp1252"
    assert t.encode(encoding)==b
    rr=list(csv.reader(io.StringIO(t)))
    if len(rr[0])==1 and "," in rr[0][0]:
        assert all(len(x)==1 for x in rr);rr=[next(csv.reader([x[0]])) for x in rr]
    assert all(len(x)==len(rr[0]) for x in rr)
    return pd.DataFrame(rr[1:],columns=rr[0])
ac=public_table("ATLANTIC_BATS_Capture.csv");st=public_table("ATLANTIC_BATS_Study_site.csv");rf=public_table("ATLANTIC_BATS_Reference.csv")
ac["Capture_number"]=pd.to_numeric(ac.Capture_number);assert len(ac)==21320 and ac.ID.nunique()==205 and ac.Capture_number.sum()==91880
assert not ac.duplicated(["ID","Species"]).any() and st.ID.is_unique
assert set(ac.ID)<=set(st.ID)
st["Latitude"]=pd.to_numeric(st.Latitude,errors="coerce");st["Longitude"]=pd.to_numeric(st.Longitude,errors="coerce")
st=st[st.ID.isin(ac.ID)&np.isfinite(st.Latitude)&np.isfinite(st.Longitude)].reset_index(drop=True)
ad=distance(st.Latitude,st.Longitude);atidx={s:i for i,s in enumerate(st.ID)}
ac["species"]=ac.Species.map(norm)
ar=ac[(ac.Capture_number>=5)&ac.species.isin(names)&ac.Strata_sampling.isin(["U","UC"])]
def atlantic_dist(precise,strata):
    sr=set(st.loc[st.Precision.eq("Precise") if precise else np.ones(len(st),bool),"ID"])
    x=ar[(ar.Strata_sampling==strata)&ar.ID.isin(sr)]
    dd=np.full((N,len(names)),np.inf)
    for sp,g in x.groupby("species"):dd[:,ix[sp]]=ad[:,[atidx[k] for k in sorted(set(g.ID))]].min(1)
    return dd
atlantic={};atlD={}
for precise in [True,False]:
    label="precise" if precise else "all"
    g=atlantic_dist(precise,"U");m=atlantic_dist(precise,"UC")
    atlD[label]=(g,m)
    result={}
    for p,o in orders.items():
        for R in [100,250,500,1000]:
            ii=o[:,:3];miss=c[ind,ii]>R
            G=g[ind,ii]<=R;MIX=m[ind,ii]<=R
            # mutually exclusive by UC opportunity first
            uc=miss&MIX;ground=miss&~MIX&G;neither=miss&~MIX&~G
            assert np.array_equal(miss,uc|ground|neither)
            result[f"{p}_{R}"]={"gap_slots":int(miss.sum()),"UC_opportunity":frac(uc),"ground_only_nearby":frac(ground),"neither":frac(neither),
                "fraction_of_gaps_with_UC":float(uc.sum()/miss.sum()) if miss.any() else None,
                "fraction_of_gaps_with_ground_only":float(ground.sum()/miss.sum()) if miss.any() else None}
    atlantic[label]=result
uc=ar[ar.Strata_sampling=="UC"].merge(st[["ID","Precision"]],on="ID",how="inner")
uc.to_csv(out/"atlantic_UC_exact_taxon_candidates.csv",index=False)
candidate=[]
for s,g in uc.groupby("ID"):
    candidate.append({"id":s,"precision":g.Precision.iloc[0],"taxa":sorted(set(g.species)),
        "counts":{r.species:int(r.Capture_number) for r in g.itertuples()},
        "reference":rf.loc[rf.ID==s,"References"].tolist()})
# Priority slots and geographic clusters, fixed 250 km and k=3.
f=orders["X"][:,:3];dom=orders["U"][:,:3]
capture=c[ind,f];acoust=a[ind,f];uD=c[ind,dom];gap=capture>250;near=ca<=250
G,MIX=atlD["precise"];gD=G[ind,f];mD=MIX[ind,f]
slot_weight=1/cnt[inv,None]/M/3
species_table=[]
for j,sp in enumerate(names):
    pick=f==j;bad=pick&gap;nearbad=bad&near[:,None]
    species_table.append({"species":sp,"top3_slots":int(pick.sum()),"gap_slots":int(bad.sum()),"near_survey_gap_slots":int(nearbad.sum()),
        "gap_parent_weight_fraction":float((slot_weight*bad).sum()),"capture_forests_ge5":int(nc[j]),"acoustic_forests_ge5":int(na[j]),
        "acoustic_rescued_slots":int((bad&(acoust<=250)).sum()),"ground_only_slots":int((bad&(gD<=250)&(mD>250)).sum()),
        "UC_slots":int((bad&(mD<=250)).sum())})
spdf=pd.DataFrame(species_table).sort_values(["gap_parent_weight_fraction","species"],ascending=[False,True])
spdf.to_csv(out/"species_gaps.csv",index=False)
# Descriptive fixed 10-degree blocks, not ecoregions.
latbin=(np.floor(cells.lat/10)*10).astype(int);lonbin=(np.floor(cells.lon/10)*10).astype(int)
bins=[]
for (la,lo),ids in cells.assign(latbin=latbin,lonbin=lonbin).groupby(["latbin","lonbin"]).groups.items():
    ii=np.array(list(ids));b=gap[ii];ng=gap[ii]&near[ii,None]
    counts=Counter(names[f[ii][b]])
    bins.append({"lat_min":int(la),"lon_min":int(lo),"n_cells":len(ii),"n_parents":int(len(set(inv[ii]))),
        "gap_fraction":float(b.mean()),"near_survey_gap_fraction":float(ng.mean()),
        "gap_slots":int(b.sum()),"gap_parent_weight_fraction":float((slot_weight[ii]*b).sum()),
        "top_gap_species":counts.most_common(3)})
bins.sort(key=lambda x:-x["gap_parent_weight_fraction"])
pd.DataFrame(bins).to_csv(out/"geographic_blocks.csv",index=False)
frame=cells[["row","col","lat","lon","parent_row","parent_col"]].copy()
frame["nearest_capture_survey_km"]=ca;frame["nearest_acoustic_survey_km"]=aa
for pol,o in orders.items():
    for j in range(5):
        i=o[:,j]
        frame[f"{pol}_priority_{j+1}"]=names[i]
        for key,dist in [("capture",c),("acoustic",a),("Atlantic_U_precise",G),("Atlantic_UC_precise",MIX)]:
            v=dist[np.arange(N),i];frame[f"{pol}_{key}_{j+1}_km"]=np.where(np.isfinite(v),v,np.nan)
frame["X_capture_gap_slots"]=gap.sum(1);frame["X_near_survey_gap_slots"]=(gap&near[:,None]).sum(1)
frame["X_capture_or_acoustic_gap_slots"]=(np.minimum(capture,acoust)>250).sum(1)
frame["U_capture_gap_slots"]=(uD>250).sum(1)
frame.to_csv(out/"cell_gaps.csv.gz",index=False)
fig,axs=plt.subplots(2,2,figsize=(12,9),constrained_layout=True)
for ax,k,title in zip(axs.flat,["X_capture_gap_slots","X_near_survey_gap_slots","X_capture_or_acoustic_gap_slots","U_capture_gap_slots"],
                        ["Trait-priority: capture gap","Trait-priority: nearby survey, missing taxon count","Trait-priority: capture or acoustic gap","Weight-priority: capture gap"]):
    im=ax.scatter(cells.lon,cells.lat,c=frame[k],s=2,cmap="viridis",vmin=0,vmax=3,linewidths=0)
    co=sites[sites.forest.isin(rows[rows.method=="capture"].forest)]
    ax.scatter(co.lon,co.lat,s=14,c="white",edgecolors="black",linewidths=.5)
    ax.set_title(title);ax.set_aspect("equal");ax.set_xlabel("longitude");ax.set_ylabel("latitude")
    fig.colorbar(im,ax=ax,ticks=[0,1,2,3],label="missing priority slots")
fig.suptitle("Recovered inventory only — 250 km / >=5 recorded events / top 3")
fig.savefig(out/"archive_gaps.png",dpi=170);plt.close(fig)
assert audit["distance_error_km"]<1e-5 and audit["partition_error"]==audit["monotonicity_violations"]==0
summary={"status":"ARCHIVE_RELATIVE_GAP_CENSUS_NOT_EXHAUSTIVE","upstream_gate":fit["gate"],
    "n_cells":N,"n_parents":M,"source_summary":source_summary,"audit":audit,
    "summary":all_scenarios,"atlantic":atlantic,
    "atlantic_census":{"site_coordinate_count":len(st),"precise_sites":int(st.Precision.eq("Precise").sum()),"rows":len(ac),"capture_sum":int(ac.Capture_number.sum()),
        "U_exact_taxa":int(ar[ar.Strata_sampling=="U"].species.nunique()),"UC_exact_taxa":int(uc.species.nunique()),"UC_candidates":candidate},
    "species":spdf.to_dict("records"),"geographic_bins":bins,
    "selection_overlap":float(np.mean([len(set(x)&set(y))/3 for x,y in zip(f,dom)]))}
(out/"result.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False,allow_nan=False))
brief={**summary,"summary":{k:{s:v for s,v in d.items() if "_3_" in s} for k,d in all_scenarios.items()},"geographic_bins":bins[:12]}
print("JDF29_GAP_RESULT "+json.dumps(brief,ensure_ascii=False,allow_nan=False),flush=True)
