"""B61B frozen full-grid geography support audit; no effect scoring."""
import hashlib,io,json,sys,zipfile,math
from pathlib import Path
import numpy as np,pandas as pd
from shapely.geometry import shape
from shapely import points,make_valid
from shapely.strtree import STRtree
from pyproj import Transformer
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def load(n,pin):
    b=(ROOT/n).read_bytes();req(sha(b)==pin,n+" hash");z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,n+" CRC");return z
def member(z,n):
    a=[s for s in z.namelist() if s.endswith(n)];req(len(a)==1,n+" unique");return z.read(a[0])
def csv(z,n,**kw):return pd.read_csv(io.BytesIO(member(z,n)),**kw)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def boolv(s):
    v=s.astype(str).str.casefold();req(v.isin(["true","false"]).all(),"boolean");return v.eq("true")
R=load("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f")
raw=member(R,"all_bat_range_cache.npz");req(sha(raw)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(raw),allow_pickle=False) as a:
    names=np.array([norm(v) for v in a["names"]]);fam=a["family"];gen=a["genus"];M=np.unpackbits(a["packed"],axis=1,count=51120).astype(bool);tr=a["transform"];rs=tuple(a["shape"]);req(int(a["epsg"])==6933,"range CRS")
req(rs==(142,360) and M.shape==(1141,51120) and M.sum()==335117 and len(set(names))==1141,"range roster")
idx={s:i for i,s in enumerate(names)};fmap=dict(zip(names,fam));gmap=dict(zip(names,gen))
u=np.flatnonzero(M.any(0));req(len(u)==15206,"positive range cells")
r,c=u//rs[1],u%rs[1];x=tr[2]+(c+.5)*tr[0];y=tr[5]+(r+.5)*tr[4]
lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(x,y)
geo=(ROOT/"level3.geojson").read_bytes();req(hashlib.sha1(b"blob "+str(len(geo)).encode()+b"\0"+geo).hexdigest()=="91104e5159e31f88154833a51d3b0d1c9271083f","geometry pin")
fs=json.loads(geo)["features"];codes=[str(f["properties"]["LEVEL3_COD"]) for f in fs];req(len(set(codes))==len(codes),"unique area codes")
l2={str(f["properties"]["LEVEL3_COD"]):str(int(float(f["properties"]["LEVEL2_COD"]))) for f in fs}
polys=[]
for f in fs:
    g=shape(f["geometry"])
    if not g.is_valid:g=make_valid(g)
    req(not g.is_empty and g.is_valid,"geometry valid");polys.append(g)
tree=STRtree(polys);z=np.full(len(u),"",dtype="U8");st=np.full(len(u),"INVALID",dtype="U20")
ok=np.isfinite(lon)&np.isfinite(lat)&(abs(lon)<=180)&(abs(lat)<=90);ii=np.flatnonzero(ok);st[ii]="UNMAPPED"
hit=tree.query(points(lon[ii],lat[ii]),predicate="within")
for i,j in zip(*hit):
    k=ii[i]
    if st[k]=="AMBIGUOUS":continue
    if z[k]:z[k]="";st[k]="AMBIGUOUS"
    else:z[k]=codes[j];st[k]="UNIQUE"
D0=pd.DataFrame({"parent_id":u,"lon":lon,"lat":lat,"area":z,"status":st})
D=D0[D0.status=="UNIQUE"].copy();ar=sorted(D.area.value_counts().loc[lambda q:q>=5].index);D=D[D.area.isin(ar)].copy();D["group"]=D.area.map(l2)
req(D.group.notna().all() and D.parent_id.is_unique,"area joins")
D0.to_csv(OUT/"global_parent_area_audit.csv",index=False);D.to_csv(OUT/"eligible_global_parents.csv",index=False)
# Old World source reference replay, exact previous B61A definitions.
B=load("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
Q=load("b59c.zip","91a1ad349c8185155aba6c8db1a341923adc9f191b4ba9f44959dc2a25d05450")
L=csv(B,"fruit_resource_ledger.csv",dtype=str,keep_default_na=False);A=csv(B,"all_reference_region_rows.csv",dtype=str,keep_default_na=False)
refs=csv(Q,"reference_geography_ledger.csv",dtype=str,keep_default_na=False);C=csv(Q,"reference_components.csv",dtype=str,keep_default_na=False)
req(len(A)==len(refs)==3843 and len(C)==311 and len(L)==1993 and refs.source_row.is_unique and C.ref_id.is_unique,"old source census")
cols=["source_row","reference","country_region"]
req(A.sort_values("source_row")[cols].reset_index(drop=True).equals(refs.sort_values("source_row")[cols].reset_index(drop=True)),"reference replay")
unsafe=set(C.loc[boolv(C.unsafe),"ref_id"]);groupmap={r:set(g.split(";"))-{""} for r,g in zip(C.ref_id,C.level2)}
L=L.merge(refs[["source_row","ref_id"]],on="source_row",validate="one_to_one")
L=L[boolv(L.bat_range_match)&~L.ref_id.isin(unsafe)].copy();L["matched"]=L.name_status.eq("matched")
old=csv(B,"plant_native_areas.csv",dtype=str,keep_default_na=False)
# New World exact source reference replay as B58G/B58R.
F=load("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e")
N=load("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1")
NW=csv(F,"resource_source_ledger.csv",dtype=str,keep_default_na=False);S=csv(F,"site_botanical_area.csv",dtype=str,keep_default_na=False)
raw=csv(N,"NeoBat_Interactions_Records.csv",dtype=str,keep_default_na=False,encoding="latin-1")
req(len(raw)==2571 and len(NW)==1840 and len(S)==200 and S.SiteCode.is_unique,"new source census")
rr=pd.concat([raw[["RefCode","SiteCode"]],S[["RefCode","SiteCode"]]],ignore_index=True).drop_duplicates()
rr=rr.merge(S[["SiteCode","area","area_status"]],on="SiteCode",validate="many_to_one",how="left")
req(rr.area_status.notna().all(),"new reference geography")
un=set(rr.loc[rr.area_status!="UNIQUE","RefCode"])
ng={r:{l2[a] for a in v.area} for r,v in rr[rr.area_status=="UNIQUE"].groupby("RefCode")}
NW=NW[NW.Interaction.eq("Frugivory")&~NW.RefCode.isin(un)].copy()
NW["bat"]=NW.bat.map(norm);NW=NW[NW.bat.map(fmap).eq("Phyllostomidae")].copy()
NW["ref_id"]=NW.RefCode;NW["matched"]=NW.status.eq("matched")
new=csv(F,"plant_native_areas.csv",dtype=str,keep_default_na=False)
def native_map(p):
    req(not p.duplicated(["accepted_id","area"]).any(),"unique plant areas")
    return {k:set(v.area) for k,v in p.groupby("accepted_id")}
rows=[];audit=[]
def build(tag,L,native,gm,unsafe):
    req(set(L.ref_id)<=set(gm),"known safe reference keys "+tag)
    for g,q in D.groupby("group"):
        ban=unsafe|{k for k,v in gm.items() if g in v};ext=L[~L.ref_id.isin(ban)]
        req(not any(g in gm[r] for r in ext.ref_id),"whole level2 holdout")
        lists={}
        for bat,t in ext.groupby("bat"):
            good=t[t.matched&t.accepted_id.isin(native)];ids=set(good.accepted_id);cov=good.plant.nunique()/t.plant.nunique();refn=good.ref_id.nunique()
            ok=len(ids)>=3 and cov>=.8 and refn>=2
            audit.append({"lineage":tag,"group":g,"bat":bat,"list_size":len(ids),"coverage":cov,"external_refs":refn,"admitted":ok})
            if ok:lists[bat]=ids
        bats=sorted(lists)
        if len(bats)<2:continue
        for area,t in q.groupby("area"):
            m=M[[idx[s] for s in bats]][:,t.parent_id.to_numpy(int)].astype(np.int64);n=m@m.T
            av={s:{p for p in lists[s] if area in native[p]} for s in bats}
            for i,j in zip(*np.triu_indices(len(bats),1)):
                if n[i,j]==0:continue
                a,b=bats[i],bats[j];p,s=lists[a],lists[b];v,w=av[a],av[b];I=p&s;J=p|s;K=v&w;U=v|w
                rows.append({"lineage":tag,"group":g,"area":area,"a":a,"b":b,"co_parent_count":int(n[i,j]),"a_list":len(p),"b_list":len(s),"shared_list":len(I),"a_native_present":len(v),"b_native_present":len(w),"shared_present":len(K),"union_present":len(U),"full_jaccard":len(I)/len(J),"regional_jaccard":len(K)/len(U) if U else np.nan,"both_nonempty":bool(v and w),"one_nonempty":bool(v)^bool(w),"neither_nonempty":not bool(v or w)})
build("new_world",NW,native_map(new),ng,un)
build("old_world",L,native_map(old),groupmap,unsafe)
d=pd.DataFrame(rows);req(len(d)>0 and not d.duplicated(["lineage","group","area","a","b"]).any(),"pair identity")
d["genus_a"]=d.a.map(gmap);d["genus_b"]=d.b.map(gmap);d["same_genus"]=d.genus_a.eq(d.genus_b)
rr={}
for a,b in d[["a","b"]].drop_duplicates().itertuples(index=False):
    aa,bb=M[idx[a]],M[idx[b]];rr[(a,b)]=float(np.sum(aa&bb)/np.sum(aa|bb))
d["range_jaccard"]=[rr[(a,b)] for a,b in zip(d.a,d.b)]
T=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213")
t=csv(T,"fine_trait_mapping.csv");t["name"]=t.species.map(norm);t=t.set_index("name").loc[names].reset_index()
req(np.array_equal(t.family,fam) and np.array_equal(t.genus,gen),"trait taxonomy")
for tag,axes,n in [("wing",["AR","WL_N_m2"],264),("bone",["LD3_FL","LD5_FL"],76)]:
    x=t[axes].to_numpy(float);good=np.isfinite(x).all(1)&(x>0).all(1);req(good.sum()==n,tag+" frozen roster")
    zz=np.full(x.shape,np.nan);v=np.log(x[good]);zz[good]=(v-v.mean(0))/v.std(0);t[tag+"_1"]=zz[:,0];t[tag+"_2"]=zz[:,1]
    d[tag+"_supported"]=d.a.isin(set(names[good]))&d.b.isin(set(names[good]))
t.to_csv(OUT/"trait_vectors.csv",index=False);d.to_csv(OUT/"pair_area.csv",index=False);pd.DataFrame(audit).to_csv(OUT/"external_list_support.csv",index=False)
both=d[d.both_nonempty].copy()
def counts(q):
    return {"rows":len(q),"bats":len(set(q.a)|set(q.b)),"pairs":len(q[["a","b"]].drop_duplicates()),"areas":q.area.nunique(),"groups":q.group.nunique()}
def gates(q):
    a={k:counts(v) for k,v in q.groupby("lineage")}
    for v in a.values():v["broad_gate"]=v["groups"]>=8 and v["areas"]>=24 and v["bats"]>=15 and v["pairs"]>=50
    comb=set(a)=={"new_world","old_world"} and sum(v["groups"] for v in a.values())>=8 and all(v["groups"]>=4 and v["areas"]>=10 and v["bats"]>=10 and v["pairs"]>=20 for v in a.values())
    return {"combined_gate":comb,"lineages":a}
support={"all":gates(both),"wing":gates(both[both.wing_supported]),"bone":gates(both[both.bone_supported])}
oldbase=load("b61a.zip","3bd00a20822c6f92109c5d8db8204824e6525238eec7bb3e173476010b203635")
base=csv(oldbase,"pair_area.csv",dtype={"group":str,"area":str});req(len(base)==1533,"B61A rows")
targets=[]
for tag,q in both.groupby("lineage"):
    act=sorted(set(q.a)|set(q.b));wing=t.set_index("name")[["wing_1","wing_2"]].notna().all(axis=1)
    bq=base[(base.lineage==tag)&boolv(base.both_nonempty)]
    for s in act:
        if wing.loc[s]:continue
        a=q[(q.a==s)|(q.b==s)];others=set(a.a)|set(a.b);others.discard(s)
        b=bq[(bq.a==s)|(bq.b==s)]
        targets.append({"lineage":tag,"species":s,"pair_area_rows":len(a),"partner_species":len(others),"partners_with_wing":sum(bool(wing.loc[v]) for v in others),"areas":a.area.nunique(),"groups":a.group.nunique(),"in_previous_support":len(b)>0})
target=pd.DataFrame(targets).sort_values(["lineage","partners_with_wing","partner_species","species"],ascending=[True,False,False,True]);target.to_csv(OUT/"missing_wing_targets.csv",index=False)
act=sorted(set(both.loc[both.wing_supported,"a"])|set(both.loc[both.wing_supported,"b"]))
pools=[]
for g in sorted({gmap[s] for s in act}):
    p=[s for s in act if gmap[s]==g]
    if len(p)>1 and np.max(np.ptp(t.set_index("name").loc[p,["wing_1","wing_2"]].to_numpy(float),axis=0))>1e-12:pools.append(p)
out={"stage":"B61B_SUPPORT","effect_scoring":False,"global_cells":len(D0),"cell_status":D0.status.value_counts().to_dict(),"eligible_cells":len(D),"eligible_areas":D.area.nunique(),"eligible_groups":D.group.nunique(),"all_pair_counts":{k:counts(v) for k,v in d.groupby("lineage")},"support":support,"wing_permutation":{"movable":sum(map(len,pools)),"groups":len(pools),"assignments":str(math.prod(math.factorial(len(p)) for p in pools))},"missing_wing_targets":target.to_dict("records"),"pair_sha":sha((OUT/"pair_area.csv").read_bytes()),"traits_sha":sha((OUT/"trait_vectors.csv").read_bytes()),"limits":"Full mapped native grid, unique center area only; documented potential shared native plants, not true local consumption. Geography-only new estimand, no effect fitting; no vertical calibration."}
(OUT/"result.json").write_text(dump(out));print("B61B_SUPPORT",dump(out),flush=True)
