"""B58I source-only audit of resource plant stature. No biological outcome scoring."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
from shapely.geometry import shape
from shapely import points,make_valid
from shapely.strtree import STRtree
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def report(x):return json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def recover(f,pin,ns):
    b=(ROOT/f).read_bytes();require(sha(b)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(z.testzip() is None,f+" CRC");out={}
        for n in ns:
            h=[p for p in z.namelist() if p.endswith(n)];require(len(h)==1,n+" unique");out[n]=z.read(h[0])
        return out
F=recover("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["plant_name_resolution.csv","resource_source_ledger.csv","plant_native_areas.csv","parent_botanical_area.csv"])
N=recover("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["NeoBat_Interactions_Records.csv","neobat_binomial_interactions.csv"])
H=recover("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937",["result.json"])
coh=json.loads(H["result.json"])
P=pd.read_csv(io.BytesIO(F["plant_name_resolution.csv"]),dtype=str,keep_default_na=False)
L=pd.read_csv(io.BytesIO(F["resource_source_ledger.csv"]),dtype=str,keep_default_na=False)
raw=pd.read_csv(io.BytesIO(N["NeoBat_Interactions_Records.csv"]),encoding="latin-1",dtype=str,keep_default_na=False)
require(len(raw)==2571 and raw.IDCode.is_unique and len(L)==1840 and len(P)==410 and P.input_plant.is_unique,"original census")
# Preserve repeated original records, not just deduplicated edges.
key=["bat","plant","Interaction","RefCode","SiteCode","PlantFamily"]
raw["bat"]=raw.CurrentBatSpecies.map(norm);raw["plant"]=raw.CurrentPlantSpecies.map(norm)
q=raw.merge(L[key].drop_duplicates(),on=key,how="inner",validate="many_to_one")
require(len(q)==len(L),"qualified original rows")
require(Counter(map(tuple,q[key].to_numpy()))==Counter(map(tuple,L[key].to_numpy())),"exact qualified identity")
q=q.merge(P,left_on="plant",right_on="input_plant",validate="many_to_one")
matched=q[q.status=="matched"].copy();require(matched.accepted_id.nunique()==367,"accepted plants")
forms={};stages={};conflict=[]
missing={"","na","n/a","nan","unknown","not available","-"}
for pid,g in matched.groupby("accepted_id"):
    v=sorted(set(s.strip() for s in g.LifeForm if s.strip().lower() not in missing))
    w=sorted(set(s.strip() for s in g.SuccessionalStage if s.strip().lower() not in missing))
    forms[pid]=v;stages[pid]=w
    if len(v)>1:conflict.append(pid)
U=P[P.status=="matched"].copy()
alias={}
for p in U.itertuples():
    for name in {norm(p.accepted_name),norm(p.input_plant)}:
        alias.setdefault(name,set()).add(p.accepted_id)
ambig={k for k,v in alias.items() if len(v)!=1}
lookup={k:next(iter(v)) for k,v in alias.items() if len(v)==1}
accepted={}
for p in U.itertuples():accepted.setdefault(norm(p.accepted_name),set()).add(p.accepted_id)
accepted={k:next(iter(v)) for k,v in accepted.items() if len(v)==1}
ident=U.drop_duplicates("accepted_id")[["accepted_id","accepted_name","family"]].copy()
ident["accepted_key"]=ident.accepted_name.map(norm)
ident["neobat_lifeform"]=ident.accepted_id.map(lambda k:"|".join(forms.get(k,[])))
ident["neobat_lifeform_unique"]=ident.accepted_id.map(lambda k:len(forms.get(k,[]))==1)
ident["neobat_successional_stage"]=ident.accepted_id.map(lambda k:"|".join(stages.get(k,[])))
pins={"Tallo.csv.zip":(5910432,"1ce15c5ad44601e25d2fb7a334e14e07f76d1fa7"),"Tallo_metadata.csv":(884,"b864227bfefb82458f91d878f96f3134441fe74b"),"Reference_look_up_table.csv":(10689,"2cc7c0e3c85aa292cab266d0cb4cbc0021df0f5e")}
src={}
for f,(sz,pin) in pins.items():
    b=(ROOT/f).read_bytes();require(len(b)==sz and blob(b)==pin,f+" source identity")
    src[f]={"bytes":sz,"sha256":sha(b),"git_blob":pin}
with zipfile.ZipFile(ROOT/"Tallo.csv.zip") as z:
    require(z.testzip() is None,"Tallo CRC")
    print("B58I_TALLO_MEMBERS",z.namelist(),flush=True)
    n=[k for k in z.namelist() if Path(k).name.casefold()=="tallo.csv" and "__MACOSX" not in Path(k).parts]
    require(len(n)==1,"unique Tallo data member: "+str(z.namelist()))
    b=z.read(n[0]);src["Tallo.csv"]={"bytes":len(b),"sha256":sha(b)}
    T=pd.read_csv(io.BytesIO(b),low_memory=False)
need=["tree_id","species","family","latitude","longitude","height_m","height_outlier","stem_diameter_cm","crown_radius_m","crown_radius_outlier","reference_id"]
require(set(need)<=set(T.columns),"Tallo schema")
require(T.tree_id.is_unique and T.tree_id.notna().all(),"unique tree ID")
T["species_key"]=T.species.map(norm)
T["accepted_id"]=T.species_key.map(lookup)
T["exact_accepted"]=T.species_key.isin(accepted)
T["height_m"]=pd.to_numeric(T.height_m,errors="coerce")
valid=np.isfinite(T.height_m)&(T.height_m>0)&T.height_outlier.eq("N")
matched_valid=valid&T.accepted_id.notna()
a=T[matched_valid].copy()
a["latitude"]=pd.to_numeric(a.latitude,errors="coerce");a["longitude"]=pd.to_numeric(a.longitude,errors="coerce")
geo=(ROOT/"level3.geojson").read_bytes();require(blob(geo)=="91104e5159e31f88154833a51d3b0d1c9271083f","geometry pin")
g=json.loads(geo);codes=[];polys=[]
for f in g["features"]:
    codes.append(f["properties"]["LEVEL3_COD"]);p=shape(f["geometry"]);polys.append(make_valid(p) if not p.is_valid else p)
tree=STRtree(polys)
lon=a.longitude.to_numpy();lat=a.latitude.to_numpy()
ok=np.isfinite(lon)&np.isfinite(lat)&(abs(lon)<=180)&(abs(lat)<=90)
idx=np.flatnonzero(ok);area=np.full(len(a),"",dtype="U8");status=np.full(len(a),"INVALID_COORD",dtype="U20");status[idx]="UNMAPPED"
h=tree.query(points(lon[idx],lat[idx]),predicate="within")
for i,j in zip(h[0],h[1]):
    k=idx[i]
    if status[k]=="AMBIGUOUS":continue
    if area[k]:area[k]="";status[k]="AMBIGUOUS"
    else:area[k]=codes[j];status[k]="UNIQUE"
a["area"]=area;a["area_status"]=status
pa=pd.read_csv(io.BytesIO(F["parent_botanical_area.csv"]),dtype={"area":str},keep_default_na=False)
newworld=set(pa.loc[pa.area_status.eq("UNIQUE"),"area"])
a["B58_newworld_area"]=a.area.isin(newworld)
native=pd.read_csv(io.BytesIO(F["plant_native_areas.csv"]),dtype=str,keep_default_na=False)
pairs=set(map(tuple,native[["accepted_id","area"]].to_numpy()))
a["native_area_documented"]=[(p,r) in pairs for p,r in zip(a.accepted_id,a.area)]
a[need+["species_key","accepted_id","exact_accepted","area","area_status","B58_newworld_area","native_area_documented"]].to_csv(OUT/"tallo_resource_heights.csv.gz",index=False,compression={"method":"gzip","mtime":0})
def summary(g):
    if not len(g):return {}
    return {"n":len(g),"median_m":float(g.height_m.median()),"p10_m":float(g.height_m.quantile(.1)),"p90_m":float(g.height_m.quantile(.9)),
            "references":int(g.reference_id.nunique()),"coordinates":len(g[["latitude","longitude"]].dropna().drop_duplicates()),"areas":int(g.loc[g.area_status.eq("UNIQUE"),"area"].nunique())}
stats={}
for p,g in a.groupby("accepted_id"):
    stats[p]={"all":summary(g),"exact_name":summary(g[g.exact_accepted]),"newworld":summary(g[g.B58_newworld_area]),
              "newworld_native":summary(g[g.B58_newworld_area&g.native_area_documented])}
for tag in ["all","exact_name","newworld","newworld_native"]:
    for k in ["n","median_m","p10_m","p90_m","references","coordinates","areas"]:
        ident[f"Tallo_{tag}_{k}"]=ident.accepted_id.map(lambda p:stats.get(p,{}).get(tag,{}).get(k,np.nan))
ident.to_csv(OUT/"resource_plant_stature.csv",index=False)
q[["IDCode","bat","plant","accepted_id","status","Interaction","RefCode","SiteCode","LifeForm","SuccessionalStage"]].to_csv(OUT/"neobat_lifeform_ledger.csv",index=False)
census={}
for tag,typ in [("fruit","Frugivory"),("nectar_secondary","Nectarivory")]:
    p=matched[matched.Interaction==typ].copy();sp=coh[tag]["species"];groups={}
    for label,sub in [("all_neo",p),("B58H_cohort",p[p.bat.isin(sp)])]:
        pp=set(sub.accepted_id);r=ident[ident.accepted_id.isin(pp)]
        batlist={}
        for bat,g in sub.groupby("bat"):
            ids=set(g.accepted_id);k=ident[ident.accepted_id.isin(ids)]
            batlist[bat]={"plants":len(ids),"unique_lifeform":int(k.neobat_lifeform_unique.sum()),
                 "Tallo_all":int(k.Tallo_all_n.notna().sum()),"Tallo_newworld":int(k.Tallo_newworld_n.notna().sum()),
                 "Tallo_newworld_ge5":int((k.Tallo_newworld_n>=5).sum())}
        groups[label]={"bats":int(sub.bat.nunique()),"plants":len(pp),"unique_lifeform":int(r.neobat_lifeform_unique.sum()),
                       "Tallo_all":int(r.Tallo_all_n.notna().sum()),"Tallo_newworld":int(r.Tallo_newworld_n.notna().sum()),"Tallo_newworld_ge5":int((r.Tallo_newworld_n>=5).sum()),
                       "bat_coverage":batlist}
    census[tag]=groups
out={"stage":"B58I Tallo and NeoBat source census","effect_scoring":False,"status":"PASS","sources":src,"original_records":len(raw),
     "eligible_links":len(q),"lifeform_counts_records":raw.LifeForm.value_counts().to_dict(),"lifeform_unique_plants":int(ident.neobat_lifeform_unique.sum()),
     "lifeform_conflicting_plants":len(conflict),"missing_lifeform_plants":int((ident.neobat_lifeform=="").sum()),
     "alias_ambiguous":len(ambig),"Tallo_rows":len(T),"Tallo_positive_nonoutlier":int(valid.sum()),
     "Tallo_resource_rows":len(a),"Tallo_resource_species":int(a.accepted_id.nunique()),
     "Tallo_resource_newworld_rows":int(a.B58_newworld_area.sum()),"Tallo_resource_newworld_species":int(a.loc[a.B58_newworld_area,"accepted_id"].nunique()),
     "Tallo_resource_native_newworld_rows":int((a.B58_newworld_area&a.native_area_documented).sum()),
     "Tallo_resource_area_status":a.area_status.value_counts().to_dict(),
     "coverage":census,"limits":"Individual measured tree height, not height of reproductive organs. Source sample not an abundance census; no zero imputation for absent plants."}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58I_TALLO",report({k:v for k,v in out.items() if k!="coverage"}),flush=True)
for typ,groups in census.items():
    for label,g in groups.items():
        print("B58I_COVERAGE",typ,label,report({k:v for k,v in g.items() if k!="bat_coverage"}),flush=True)
