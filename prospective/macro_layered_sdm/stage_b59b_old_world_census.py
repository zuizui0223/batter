"""B59B: original Old World fruit-resource census and pinned WCVP/range/geometry linkage.
No ecological association scoring. Freeze geographic reference holdout only after literal region audit."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd,pyreadr
from openpyxl import load_workbook
from shapely.geometry import shape
from shapely import points,make_valid
from shapely.strtree import STRtree
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def blob(x):return hashlib.sha1(b"blob "+str(len(x)).encode()+b"\0"+x).hexdigest()
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split()) if x is not None else ""
def txt(x):return str(x).strip() if x is not None else ""
def ident(x):
    if pd.isna(x):return ""
    s=str(x).strip()
    return s[:-2] if s.endswith(".0") and s[:-2].isdigit() else s
def member(f,pin,n):
    raw=(ROOT/f).read_bytes();require(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,f+" CRC")
        q=[x for x in z.namelist() if x.endswith(n)]
        require(len(q)==1,n+" unique");return z.read(q[0])
raw=member("aziz.zip","9702afab4bc621acb7a97e87233b8a40852660aaa1e15cc56f0797d7966165e7","Supplementary Information 2_Pteropodid-Plant Database_1985-2020_05Mar2021.xlsx")
require(sha(raw)=="01735a9ee03563dc536583f8e202c2c2a7e8b64f8236d17deffb01a1a3ae833f","exact author workbook")
(OUT/"original_workbook.xlsx").write_bytes(raw)
w=load_workbook(io.BytesIO(raw),data_only=True);s=w["Database"]
cols=["Pteropodid species","Plant family","Plant genus","Plant species","Fr","Fl","L","Se","B","T","Sa","Country/ Region","Reference","Aspect studied/recorded/observed"]
require([s.cell(8,j).value for j in range(1,15)]==cols,"exact row 8 source schema")
require(s.max_row==4361,"original sheet dimension")
merges=[str(m) for m in s.merged_cells.ranges if m.max_row>=9]
# Only use explicit source merges, never infer a missing record by adjacent row.
for m in list(s.merged_cells.ranges):
    if m.min_row>=9 and m.min_col==m.max_col and m.min_col<=14:
        v=s.cell(m.min_row,m.min_col).value; s.unmerge_cells(str(m))
        for i in range(m.min_row,m.max_row+1):s.cell(i,m.min_col).value=v
rows=[]
for i in range(9,4362):
    d={c:txt(s.cell(i,j).value) for j,c in enumerate(cols,1)}
    if not any(d.values()):continue
    rows.append({"source_row":i,**d})
I=pd.DataFrame(rows);I.to_csv(OUT/"original_database_rows.csv",index=False)
# Source explicit flags: exact x only; all alternatives preserved for inspection, no guesses.
flag_counts={c:I[c].value_counts(dropna=False).to_dict() for c in ["Fr","Fl","L","Se","B","T","Sa"]}
def binomial(v):return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",v)) and v.split()[1] not in {"sp","spp","indet","unknown","species","cf","aff"}
def plantname(g,p):
    g,p=norm(g),norm(p)
    if binomial(p) and p.split()[0]==g:return p
    if re.fullmatch(r"[a-z][a-z-]+",g) and binomial(g+" "+p):return g+" "+p
    return ""
I["bat"]=I["Pteropodid species"].map(norm)
I["plant"]=[plantname(g,p) for g,p in zip(I["Plant genus"],I["Plant species"])]
I["fruit_flag"]=I.Fr.map(norm).eq("x")
I["strict_binomial"]=I.bat.map(binomial)&I.plant.map(binomial)
I["reference"]=I.Reference.map(norm);I["country_region"]=I["Country/ Region"].map(norm)
fruit=I[I.fruit_flag].copy()
Q=fruit[fruit.strict_binomial].copy()
require(len(Q)>0,"literal fruit flags and exact binomials")
R=member("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz")
require(sha(R)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range cache member")
with np.load(io.BytesIO(R),allow_pickle=False) as r:
    names=np.array([norm(v) for v in r["names"]]); fam=r["family"]; gen=r["genus"]; M=np.unpackbits(r["packed"],axis=1,count=51120)
require(len(names)==1141 and len(set(names))==1141 and M.shape==(1141,51120),"range roster")
fmap=dict(zip(names,map(str,fam)));gmap=dict(zip(names,map(str,gen)))
Q["range_family"]=Q.bat.map(fmap).fillna("");Q["range_genus"]=Q.bat.map(gmap).fillna("")
Q["bat_range_match"]=Q.range_family.str.casefold().eq("pteropodidae")
pins={"wcvp_names.rda":(50703420,"f86957610091162870dfce97b5686d06e0f9b488"),"wcvp_distributions.rda":(8592108,"6c5fcbdf42590e87e10db204e548712fdbc04769"),"level3.geojson":(1846370,"91104e5159e31f88154833a51d3b0d1c9271083f")}
for n,(size,h) in pins.items():
    b=(ROOT/n).read_bytes();require(len(b)==size and blob(b)==h,n+" source pin")
    del b
N=pyreadr.read_r(str(ROOT/"wcvp_names.rda"))["wcvp_names"]
need=["plant_name_id","taxon_rank","taxon_status","family","taxon_name","accepted_plant_name_id"]
N=N[need].copy();N["id"]=N.plant_name_id.map(ident);N["aid"]=N.accepted_plant_name_id.map(ident)
require(N.id.is_unique and (N.id!="").all(),"WCVP unique IDs")
N["rank"]=N.taxon_rank.astype(str).str.strip().str.casefold()
N["status"]=N.taxon_status.astype(str).str.strip().str.casefold()
N["key"]=N.taxon_name.map(norm)
acc=N[N.status.eq("accepted")&N["rank"].eq("species")].set_index("id")
require(acc.index.is_unique,"accepted species unique")
P=N[N["rank"].eq("species")&N.key.isin(set(Q.plant))]
resolved=[]
for nm in sorted(set(Q.plant)):
    a=P[P.key==nm];ids=set()
    for r in a.itertuples():
        if r.status=="accepted":ids.add(r.id)
        elif r.aid and r.aid in acc.index:ids.add(r.aid)
    ids=sorted(x for x in ids if x in acc.index)
    d={"plant":nm,"name_status":"matched" if len(ids)==1 else ("ambiguous" if len(ids)>1 else "unmatched"),"accepted_id":"","accepted_name":"","accepted_family":"","candidates":";".join(ids)}
    if len(ids)==1:
        t=acc.loc[ids[0]];d.update(accepted_id=ids[0],accepted_name=str(t.taxon_name),accepted_family=str(t.family))
    resolved.append(d)
P=pd.DataFrame(resolved);P.to_csv(OUT/"plant_resolution.csv",index=False)
del N,acc
T=pyreadr.read_r(str(ROOT/"wcvp_distributions.rda"))["wcvp_distributions"]
T=T[["plant_name_id","area_code_l3","introduced","extinct","location_doubtful"]].copy()
T["accepted_id"]=T.plant_name_id.map(ident)
T=T[T.accepted_id.isin(set(P.loc[P.name_status=="matched","accepted_id"]))].copy()
for k in ["introduced","extinct","location_doubtful"]:T[k]=pd.to_numeric(T[k],errors="coerce")
T["area"]=T.area_code_l3.astype(str).str.strip().str.upper()
valid=T.extinct.eq(0)&T.location_doubtful.eq(0)&T.introduced.isin([0,1])&T.area.str.fullmatch("[A-Z]{3}")
current=T[valid][["accepted_id","area"]].drop_duplicates();native=T[valid&T.introduced.eq(0)][["accepted_id","area"]].drop_duplicates()
require(set(map(tuple,native.to_numpy()))<=set(map(tuple,current.to_numpy())),"native subset")
current.to_csv(OUT/"plant_current_areas.csv",index=False);native.to_csv(OUT/"plant_native_areas.csv",index=False)
L=Q.merge(P,on="plant",validate="many_to_one")
L["has_native"]=L.accepted_id.isin(set(native.accepted_id))&L.name_status.eq("matched")
L["has_current"]=L.accepted_id.isin(set(current.accepted_id))&L.name_status.eq("matched")
L.to_csv(OUT/"fruit_resource_ledger.csv",index=False)
I[["source_row","reference","country_region","Reference","Country/ Region"]].to_csv(OUT/"all_reference_region_rows.csv",index=False)
geo=json.loads((ROOT/"level3.geojson").read_bytes())
polys=[];codes=[];props=[]
for f in geo["features"]:
    c=f["properties"]["LEVEL3_COD"];g=shape(f["geometry"])
    if not g.is_valid:g=make_valid(g)
    require(not g.is_empty and g.is_valid,"polygon "+c)
    codes.append(c);polys.append(g);props.append(f["properties"])
require(len(set(codes))==len(codes),"unique botanical areas")
pd.DataFrame(props).to_csv(OUT/"botanical_area_properties.csv",index=False)
tree=STRtree(polys)
A=member("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65","h1_parent_results.csv")
D=pd.read_csv(io.BytesIO(A));require(len(D)==3774 and D.parent_id.is_unique,"original environmental parents")
require(np.array_equal(M[:,D.parent_id.to_numpy(int)].sum(0),D.richness),"richness replay")
# Old World region set = all original windows other than North/South America, not species outcome selection.
D=D[~D.region.isin(["North_America","South_America"])].copy()
lon=D.lon.to_numpy(float);lat=D.lat.to_numpy(float);ok=np.isfinite(lon)&np.isfinite(lat)&(abs(lon)<=180)&(abs(lat)<=90)
z=np.full(len(D),"",dtype="U8");st=np.full(len(D),"INVALID",dtype="U20");ix=np.flatnonzero(ok);st[ix]="UNMAPPED"
hit=tree.query(points(lon[ix],lat[ix]),predicate="within")
for i,j in zip(hit[0],hit[1]):
    k=ix[i]
    if st[k]=="AMBIGUOUS":continue
    if z[k]:z[k]="";st[k]="AMBIGUOUS"
    else:z[k]=codes[j];st[k]="UNIQUE"
D["area"]=z;D["area_status"]=st;D.to_csv(OUT/"old_world_parent_areas.csv",index=False)
unique=D[D.area_status=="UNIQUE"]
B=[]
for bat,a in L.groupby("bat"):
    good=a[a.has_native];total=a.plant.nunique()
    B.append({"bat":bat,"mapped_pteropodid":bool(a.bat_range_match.iloc[0]),"source_binomial_plants":total,"native_original_names":good.plant.nunique(),"native_ids":good.accepted_id.nunique(),"native_coverage":good.plant.nunique()/total,"refs":a.reference.nunique(),"literal_regions":a.country_region.nunique()})
B=pd.DataFrame(B);B.to_csv(OUT/"fruit_bat_coverage.csv",index=False)
region=I.groupby("country_region",dropna=False).agg(rows=("source_row","size"),refs=("reference","nunique")).reset_index()
region.to_csv(OUT/"literal_region_counts.csv",index=False)
out={"stage":"B59B","status":"SOURCE_CENSUS_DONE_REGION_CROSSWALK_REQUIRED","effect_scoring":False,"source_rows":len(I),"merged_data_ranges":merges,"fruit_flags":flag_counts,"fruit_rows":len(fruit),"fruit_strict_binomial_rows":len(Q),"fruit_bats_raw":fruit["Pteropodid species"].nunique(),"fruit_bats_binomial":Q.bat.nunique(),"fruit_plants_binomial":Q.plant.nunique(),"fruit_pairs_binomial":len(Q[["bat","plant"]].drop_duplicates()),"plant_name_resolution":P.name_status.value_counts().to_dict(),"native_accepted_ids":native.accepted_id.nunique(),"mapped_bat_count":L.loc[L.bat_range_match,"bat"].nunique(),"mapped_rows":int(L.bat_range_match.sum()),"eligible_full_list_bats":int((B.mapped_pteropodid&(B.native_ids>=3)&(B.native_coverage>=.8)).sum()),"reference_count":I.reference.nunique(),"missing_reference_rows":int(I.reference.eq("").sum()),"missing_region_rows":int(I.country_region.eq("").sum()),"old_world_parent_regions":D.region.value_counts().to_dict(),"old_world_area_status":D.area_status.value_counts().to_dict(),"unique_areas":unique.area.nunique(),"level2_groups":len(set(unique.area.map(dict(zip(codes,[p["LEVEL2_COD"] for p in props]))))),"literal_region_counts":region.to_dict("records"),"raw_example_rows":I.head(4).to_dict("records"),"bat_coverage":B.to_dict("records"),"source_aspect_labels":I["Aspect studied/recorded/observed"].value_counts().to_dict()}
(OUT/"result.json").write_text(json.dumps(out,indent=2,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B59B_CENSUS",json.dumps(out,ensure_ascii=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
