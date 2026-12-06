"""B58F: independent botanical area resource source census, no associations."""
from pathlib import Path
import hashlib,io,json,re,sys,zipfile
import numpy as np
import pandas as pd
import pyreadr
from shapely.geometry import shape
from shapely import points,make_valid
from shapely.strtree import STRtree
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def ident(x):
    if pd.isna(x) or not str(x).strip():return ""
    s=str(x).strip()
    return s[:-2] if s.endswith(".0") and s[:-2].isdigit() else s
def getzip(name,pin,members):
    raw=(ROOT/name).read_bytes();require(sha(raw)==pin,name+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,name+" CRC")
        out={}
        for n in members:
            q=[x for x in z.namelist() if x.endswith(n)];require(len(q)==1,n+" unique");out[n]=z.read(q[0])
        return out
z=getzip("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["neobat_binomial_interactions.csv","source_receipt.json","NeoBat_Interactions_Sites.csv"])
rr=json.loads(z["source_receipt.json"]);require(rr["NeoBat"]["status"]=="PASS","NeoBat gate")
I=pd.read_csv(io.BytesIO(z["neobat_binomial_interactions.csv"]),dtype=str,keep_default_na=False)
S=pd.read_csv(io.BytesIO(z["NeoBat_Interactions_Sites.csv"]),encoding="latin-1",dtype=str,keep_default_na=False)
require(len(I)==1840 and I.plant.nunique()==410 and I.bat.nunique()==77 and len(S)==200 and S.SiteCode.is_unique,"NeoBat census")
require(I.SiteCode.isin(S.SiteCode).all() and set(I.Interaction)=={"Frugivory","Nectarivory"},"site/type keys")
A=getzip("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",["h1_parent_results.csv"])
D=pd.read_csv(io.BytesIO(A["h1_parent_results.csv"]));require(len(D)==3774 and D.parent_id.is_unique,"B58 exact cells")
R=getzip("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])["all_bat_range_cache.npz"]
require(sha(R)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R),allow_pickle=False) as r:
    names=np.array([norm(x) for x in r["names"]]);families=r["family"]; M=np.unpackbits(r["packed"],axis=1,count=51120)
require(len(names)==1141 and len(set(names))==1141 and M.shape==(1141,51120),"range census")
require(np.array_equal(M[:,D.parent_id.to_numpy(int)].sum(0),D.richness),"range richness replay")
pins={"wcvp_names.rda":(50703420,"f86957610091162870dfce97b5686d06e0f9b488"),"wcvp_distributions.rda":(8592108,"6c5fcbdf42590e87e10db204e548712fdbc04769"),"level3.geojson":(1846370,"91104e5159e31f88154833a51d3b0d1c9271083f")}
sources={}
for n,(size,pin) in pins.items():
    raw=(ROOT/n).read_bytes();require(len(raw)==size and blob(raw)==pin,n+" exact git source")
    sources[n]={"bytes":size,"git_blob":pin,"sha256":sha(raw)}
    del raw
# Use the original data frame, not package-built range estimates.
N=pyreadr.read_r(str(ROOT/"wcvp_names.rda"))["wcvp_names"]
need=["plant_name_id","taxon_rank","taxon_status","family","taxon_name","accepted_plant_name_id"]
require(set(need)<=set(N.columns),"WCVP names schema")
nrows=len(N);N=N[need].copy();N["id"]=N.plant_name_id.map(ident);N["aid"]=N.accepted_plant_name_id.map(ident)
require(N.id.is_unique and (N.id!="").all(),"WCVP ID uniqueness")
N["rank"]=N.taxon_rank.astype(str).str.strip().str.casefold()
N["status"]=N.taxon_status.astype(str).str.strip().str.casefold()
N["key"]=N.taxon_name.map(norm)
acc=N[N.status.eq("accepted")&N["rank"].eq("species")].set_index("id")
require(acc.index.is_unique,"accepted species ID")
pool=N[N["rank"].eq("species")&N.key.isin(set(I.plant))]
res=[]
for nm in sorted(set(I.plant)):
    q=pool[pool.key==nm];ids=set()
    for a in q.itertuples():
        if a.status=="accepted": ids.add(a.id)
        elif a.aid and a.aid in acc.index:ids.add(a.aid)
    ids=sorted(x for x in ids if x in acc.index)
    row={"input_plant":nm,"status":"matched" if len(ids)==1 else ("ambiguous" if len(ids)>1 else "unmatched"),
         "accepted_id":"","accepted_name":"","family":"","accepted_name_exact":False,"candidate_ids":";".join(ids),"source_exact_rows":len(q)}
    if len(ids)==1:
        a=acc.loc[ids[0]];row.update(accepted_id=ids[0],accepted_name=str(a.taxon_name),family=str(a.family),accepted_name_exact=norm(a.taxon_name)==nm)
    res.append(row)
P=pd.DataFrame(res);P.to_csv(OUT/"plant_name_resolution.csv",index=False)
K=P[P.status=="matched"].copy()
del N,acc,pool
Q=pyreadr.read_r(str(ROOT/"wcvp_distributions.rda"))["wcvp_distributions"]
qrows=len(Q);need=["plant_name_id","area_code_l3","introduced","extinct","location_doubtful"]
require(set(need)<=set(Q.columns),"WCVP distributions schema")
Q=Q[need].copy();Q["accepted_id"]=Q.plant_name_id.map(ident)
Q=Q[Q.accepted_id.isin(set(K.accepted_id))].copy()
for k in ["introduced","extinct","location_doubtful"]:Q[k]=pd.to_numeric(Q[k],errors="coerce")
Q["area"]=Q.area_code_l3.astype(str).str.strip().str.upper()
valid=Q.extinct.eq(0)&Q.location_doubtful.eq(0)&Q.introduced.isin([0,1])&Q.area.str.fullmatch("[A-Z]{3}")
current=Q[valid][["accepted_id","area"]].drop_duplicates()
native=Q[valid&Q.introduced.eq(0)][["accepted_id","area"]].drop_duplicates()
require(set(map(tuple,native.to_numpy()))<=set(map(tuple,current.to_numpy())),"native subset")
current.to_csv(OUT/"plant_current_areas.csv",index=False);native.to_csv(OUT/"plant_native_areas.csv",index=False)
# Explicit exact polygon assignment; a botanical-area label is not a 96-km plant observation.
geo=json.loads((ROOT/"level3.geojson").read_bytes())
polys=[];codes=[];repairs=[]
for f in geo["features"]:
    c=f["properties"]["LEVEL3_COD"];g=shape(f["geometry"])
    if not g.is_valid:repairs.append(c);g=make_valid(g)
    require(not g.is_empty and g.is_valid,"geometry "+c)
    codes.append(c);polys.append(g)
require(len(codes)==len(set(codes)),"unique polygon area codes")
tree=STRtree(polys)
def assign(lon,lat):
    lon=np.asarray(lon,float);lat=np.asarray(lat,float);ok=np.isfinite(lon)&np.isfinite(lat)&(abs(lon)<=180)&(abs(lat)<=90)
    z=np.full(len(lon),"",dtype="U8");status=np.full(len(lon),"INVALID_COORD",dtype="U20")
    idx=np.flatnonzero(ok);status[idx]="UNMAPPED"
    hit=tree.query(points(lon[idx],lat[idx]),predicate="within")
    for i,j in zip(hit[0],hit[1]):
        k=idx[i]
        if status[k]=="AMBIGUOUS":continue
        if z[k]:z[k]="";status[k]="AMBIGUOUS"
        else:z[k]=codes[j];status[k]="UNIQUE"
    return z,status
D=D[D.region.isin(["North_America","South_America"])].copy()
D["area"],D["area_status"]=assign(D.lon,D.lat)
S["area"],S["area_status"]=assign(pd.to_numeric(S.Longitude,errors="coerce"),pd.to_numeric(S.Latitude,errors="coerce"))
D[["parent_id","region","lon","lat","area","area_status"]].to_csv(OUT/"parent_botanical_area.csv",index=False)
S[["SiteCode","RefCode","Longitude","Latitude","Precision","area","area_status"]].to_csv(OUT/"site_botanical_area.csv",index=False)
# All food-list attrition retained; use unique IDs and known lists, no abundance claims.
L=I.merge(P,left_on="plant",right_on="input_plant",validate="many_to_one").merge(S[["SiteCode","area","area_status"]],on="SiteCode",validate="many_to_one")
L["bat_range_match"]=L.bat.isin(set(names));fammap=dict(zip(names,families));L["range_family"]=L.bat.map(fammap).fillna("")
L["has_native_area"]=L.accepted_id.isin(set(native.accepted_id))&L.status.eq("matched")
L["has_current_area"]=L.accepted_id.isin(set(current.accepted_id))&L.status.eq("matched")
L.to_csv(OUT/"resource_source_ledger.csv",index=False)
lists=[]
for (bat,typ),a in L.groupby(["bat","Interaction"]):
    lists.append({"bat":bat,"type":typ,"range_match":bool(a.bat_range_match.iloc[0]),"family":a.range_family.iloc[0],
        "original_plants":a.plant.nunique(),"matched_original_plants":a.loc[a.status.eq("matched"),"plant"].nunique(),
        "accepted_ids":a.loc[a.status.eq("matched"),"accepted_id"].nunique(),
        "native_available_ids":a.loc[a.has_native_area,"accepted_id"].nunique(),"current_available_ids":a.loc[a.has_current_area,"accepted_id"].nunique(),
        "native_original_plants":a.loc[a.has_native_area,"plant"].nunique(),"source_refs":a.RefCode.nunique(),
        "unique_source_areas":a.loc[a.area_status.eq("UNIQUE"),"area"].nunique()})
B=pd.DataFrame(lists);B.to_csv(OUT/"resource_list_coverage.csv",index=False)
mapped=L[L.bat_range_match&L.status.eq("matched")&L.has_native_area]
counts={}
for typ in ["Frugivory","Nectarivory"]:
    a=L[L.Interaction==typ];m=mapped[mapped.Interaction==typ]
    counts[typ]={"source_bats":a.bat.nunique(),"mapped_bats":a.loc[a.bat_range_match,"bat"].nunique(),"matched_native_bats":m.bat.nunique(),
        "matched_native_plants":m.accepted_id.nunique(),"matched_native_pairs":len(m[["bat","accepted_id"]].drop_duplicates()),
        "lists_ge3_native_plants_80pct":int(((B.type==typ)&B.range_match&(B.native_available_ids>=3)&(B.native_original_plants/B.original_plants>=.8)).sum())}
out={"stage":"B58F source gate","effect_scoring":False,"status":"PASS","WCVP_names_rows":nrows,"WCVP_distribution_rows":qrows,"sources":sources,
     "source_plant_names":410,"name_matches":P.status.value_counts().to_dict(),"accepted_name_exact":int(K.accepted_name_exact.sum()),
     "distinct_accepted_ids":K.accepted_id.nunique(),"native_plant_ids":native.accepted_id.nunique(),"current_plant_ids":current.accepted_id.nunique(),
     "native_area_records":len(native),"current_area_records":len(current),"polygon_areas":len(codes),"geometry_repair_codes":repairs,
     "native_areas_missing_geometry":sorted(set(native.area)-set(codes)),"parent_area_status":D.area_status.value_counts().to_dict(),
     "parent_unique_areas":D.loc[D.area_status.eq("UNIQUE"),"area"].nunique(),"site_area_status":S.area_status.value_counts().to_dict(),
     "site_unique_areas":S.loc[S.area_status.eq("UNIQUE"),"area"].nunique(),"mode_support":counts,
     "limitations":"Botanical-region checklist presence only; no within-area resource occurrence, abundance, phenology or true absence. No response effects computed."}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58F_SOURCE",json.dumps(out,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
