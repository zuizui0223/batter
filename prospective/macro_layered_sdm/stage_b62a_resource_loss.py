"""B62A documented food portfolio loss stress test; no ecological fit."""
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

# Reuse B61B geographic assignments rather than recompute them.
G=load("b61b.zip","47c8c9b602ba65e91621fbcffc42da5231812c2423ddee76c3f199cabad13899")
receipt=json.loads(member(G,"result.json"));req(receipt["effect_scoring"] is False,"frozen B61B")
D=csv(G,"eligible_global_parents.csv",dtype={"area":str,"group":str})
req(len(D)==12888 and D.area.nunique()==231 and D.group.nunique()==44 and D.parent_id.is_unique,"B61B geographic support")
req(set(D.parent_id)<=set(u) and D.area.map(l2).eq(D.group).all(),"area source keys")
rawpair=member(G,"pair_area.csv");req(sha(rawpair)==receipt["pair_sha"],"pair hash")
prior=pd.read_csv(io.BytesIO(rawpair),dtype={"area":str,"group":str})
old_audit=csv(G,"external_list_support.csv",dtype={"group":str})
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

import itertools
PSET=[.25,.5,.75]
# Exact probability for loss of every resource of a bat under independent
# Bernoulli deletion of each documented plant, same p for every plant.
# These are scenario probabilities, not estimated environmental loss rates.
def metrics(lists,p):
    sets=[set(v) for v in lists];n=len(sets)
    req(n>0 and all(sets),"nonempty portfolios")
    d=np.array([len(v) for v in sets],int);prob=np.power(p,d)
    union=np.array([[len(a|b) for b in sets] for a in sets],int)
    cov=np.power(p,union)-np.outer(prob,prob)
    req(np.min(cov)>=-1e-12 and np.allclose(np.diag(cov),prob*(1-prob)),"covariance identity")
    v=float(cov.sum()/n**2);vi=float(np.diag(cov).sum()/n**2)
    req(v>=vi-1e-12 and 0<=v<=.25+1e-12,"variance bound")
    return dict(mean_loss=float(prob.mean()),variance=v,independent_variance=vi,shared_variance=max(0.,v-vi),shared_variance_fraction=max(0.,v-vi)/v if v>1e-15 else 0.)
def census(sets):
    from collections import Counter
    plants=Counter(p for s in sets for p in s);sing=Counter(next(iter(s)) for s in sets if len(s)==1)
    n=len(sets);nplant=len(plants)
    return {"bats":n,"plants":nplant,"links":sum(plants.values()),"mean_breadth":sum(plants.values())/n,"single_resource_bats":sum(sing.values()),"single_resource_fraction":sum(sing.values())/n,"critical_plants":len(sing),"worst_one_plant_loss":max(sing.values(),default=0)/n,"max_plant_degree_fraction":max(plants.values())/n,"private_plant_fraction":sum(v==1 for v in plants.values())/n}
# Independent exact enumeration of all binary deletion states.
def exact_enum(sets,p):
    ids=sorted(set.union(*sets));n=len(ids);req(n<=12,"enum cap")
    E=E2=0.
    for k in range(1<<n):
        gone={ids[j] for j in range(n) if k&(1<<j)}
        z=sum(s<=gone for s in sets)/len(sets);w=p**len(gone)*(1-p)**(n-len(gone));E+=w*z;E2+=w*z*z
    return E,E2-E*E
for a in [[{1}],[{1},{2}],[{1},{1}],[{1,2},{2,3},{1}],[{1,2,3},{3,4},{4,5}]]:
    for p in PSET:
        z=metrics(a,p);b=exact_enum(a,p);req(np.allclose([z["mean_loss"],z["variance"]],b,atol=1e-12),"enumeration")
rows=[];support=[];edges=[];pairs=[];audit=[];pattern_rows=[];enum_count=0
def build(tag,L,native,gm,unsafe):
    global enum_count
    req(set(L.ref_id)<=set(gm),"safe reference keys")
    roster=sorted(set(L.bat));ri=[idx[s] for s in roster]
    for g,q in D.groupby("group"):
        ban=unsafe|{k for k,v in gm.items() if g in v};ext=L[~L.ref_id.isin(ban)]
        req(not any(g in gm[r] for r in ext.ref_id),"held reference leak")
        lists={}
        for bat,t in ext.groupby("bat"):
            good=t[t.matched&t.accepted_id.isin(native)];ids=set(good.accepted_id);cov=good.plant.nunique()/t.plant.nunique();refn=good.ref_id.nunique()
            ok=len(ids)>=3 and cov>=.8 and refn>=2
            audit.append({"lineage":tag,"group":g,"bat":bat,"list_size":len(ids),"coverage":cov,"external_refs":refn,"admitted":ok})
            if ok:lists[bat]=ids
        bats=sorted(lists);bi=[idx[s] for s in bats]
        for area,t in q.groupby("area"):
            cells=t.parent_id.to_numpy(int);mapped=M[ri][:,cells];nsource=mapped.sum(0)
            if not nsource.any():continue
            m=M[bi][:,cells];av={s:{p for p in lists[s] if area in native[p]} for s in bats}
            n=m.astype(np.int64)@m.astype(np.int64).T
            for i,j in zip(*np.triu_indices(len(bats),1)):
                if n[i,j]==0:continue
                a,b=bats[i],bats[j];p,s=lists[a],lists[b];v,w=av[a],av[b]
                I=p&s;J=p|s;K=v&w;U=v|w
                pairs.append({"lineage":tag,"group":g,"area":area,"a":a,"b":b,"co_parent_count":int(n[i,j]),"a_list":len(p),"b_list":len(s),"shared_list":len(I),"a_native_present":len(v),"b_native_present":len(w),"shared_present":len(K),"union_present":len(U),"full_jaccard":len(I)/len(J),"regional_jaccard":len(K)/len(U) if U else np.nan,"both_nonempty":bool(v and w)})
            for i,s in enumerate(bats):
                if not m[i].any():continue
                for plant in sorted(lists[s]):
                    edges.append({"lineage":tag,"group":g,"area":area,"bat":s,"plant_id":plant,"native_present":plant in av[s],"mapped_cells":int(m[i].sum())})
            # Same eligible taxon roster for unfiltered and native-filtered arms.
            # Group identical mapped-admitted membership vectors within area.
            patterns={}
            for j,k in enumerate(cells):
                if nsource[j]==0:continue
                a=tuple(np.flatnonzero(m[:,j]));p=tuple(i for i in a if av[bats[i]])
                support.append({"lineage":tag,"group":g,"area":area,"parent_id":int(k),"source_roster_mapped":int(nsource[j]),"admitted":len(a),"documented_positive":len(p),"admitted_no_native":len(a)-len(p),"unknown":int(nsource[j])-len(a)})
                if p:patterns.setdefault(p,[]).append(int(k))
            for p,cc in patterns.items():
                sp=[bats[i] for i in p];loc=[av[s] for s in sp];full=[lists[s] for s in sp];req(all(a<=b for a,b in zip(loc,full)),"local subset")
                desc=census(loc);fd=census(full)
                pat={"lineage":tag,"group":g,"area":area,"pattern_id":len(pattern_rows),"cells":len(cc),"species":"|".join(sp),"local_plants":desc["plants"]}
                pattern_rows.append(pat)
                z={**{k:v for k,v in pat.items() if k!="species"},**{"local_"+k:v for k,v in desc.items()},**{"full_"+k:v for k,v in fd.items()}}
                for prob in PSET:
                    nm=str(int(prob*100));a=metrics(loc,prob);b=metrics(full,prob)
                    req(a["mean_loss"]>=b["mean_loss"]-1e-12,"nested diet risk")
                    if len(set.union(*loc))<=10 and enum_count<120:
                        e=exact_enum(loc,prob);req(np.allclose([a["mean_loss"],a["variance"]],e,atol=1e-11),"observed enumeration");enum_count+=1
                    for k in a:z[f"local_{k}_{nm}"]=a[k];z[f"full_{k}_{nm}"]=b[k]
                    z[f"delta_mean_loss_{nm}"]=a["mean_loss"]-b["mean_loss"]
                    z[f"delta_shared_variance_fraction_{nm}"]=a["shared_variance_fraction"]-b["shared_variance_fraction"]
                for cell in cc:rows.append({**z,"parent_id":cell})
build("new_world",NW,native_map(new),ng,un)
build("old_world",L,native_map(old),groupmap,unsafe)
# Reproduce the previously frozen source eligibility and all pair-level counts exactly.
A0=pd.DataFrame(audit);keys=["lineage","group","bat"]
A0=A0.sort_values(keys).reset_index(drop=True);A1=old_audit.sort_values(keys).reset_index(drop=True)
req(len(A0)==len(A1) and A0[keys].equals(A1[keys]),"external list identity")
for k in ["list_size","coverage","external_refs"]:req(np.allclose(A0[k],A1[k],rtol=0,atol=1e-12),"external "+k)
req(np.array_equal(A0.admitted,boolv(A1.admitted)),"external gate replay")
P0=pd.DataFrame(pairs);keys=["lineage","group","area","a","b"];P0=P0.sort_values(keys).reset_index(drop=True);P1=prior.sort_values(keys).reset_index(drop=True)
req(P0[keys].equals(P1[keys]) and len(P0)==1620,"pair key replay")
for k in ["co_parent_count","a_list","b_list","shared_list","a_native_present","b_native_present","shared_present","union_present","full_jaccard","regional_jaccard"]:
    req(np.allclose(P0[k],P1[k],rtol=0,atol=1e-12,equal_nan=True),"pair replay "+k)
req(np.array_equal(P0.both_nonempty,boolv(P1.both_nonempty)),"both replay")
S=pd.DataFrame(support);T=pd.DataFrame(rows);E=pd.DataFrame(edges)
req(not S.duplicated(["lineage","parent_id"]).any() and not T.duplicated(["lineage","parent_id"]).any(),"cell identity")
req((S.admitted+S.unknown==S.source_roster_mapped).all() and (S.documented_positive+S.admitted_no_native==S.admitted).all(),"support decomposition")
T=T.merge(S,on=["lineage","group","area","parent_id"],validate="one_to_one");req((T.local_bats==T.documented_positive).all(),"positive roster")
S.to_csv(OUT/"cell_support.csv",index=False);T.to_csv(OUT/"cell_resource_loss_scenarios.csv",index=False);E.to_csv(OUT/"area_bat_resource_edges.csv",index=False);pd.DataFrame(pattern_rows).to_csv(OUT/"cell_patterns.csv",index=False)
def weights(q):
    w=np.zeros(len(q))
    for _,a in q.groupby("group"):
        for _,v in a.groupby("area"):w[v.index]=1/len(v)/a.area.nunique()/q.group.nunique()
    req(np.isclose(w.sum(),1),"equal group area cell weight")
    return w
metrics_cols=["local_mean_breadth","full_mean_breadth","local_single_resource_fraction","local_worst_one_plant_loss","local_max_plant_degree_fraction","local_private_plant_fraction"]
for p in PSET:
    n=str(int(p*100));metrics_cols.extend([f"{a}_{k}_{n}" for a in ["local","full"] for k in ["mean_loss","variance","independent_variance","shared_variance","shared_variance_fraction"]]);metrics_cols.extend([f"delta_mean_loss_{n}",f"delta_shared_variance_fraction_{n}"])
def summary(q):
    q=q.reset_index(drop=True);w=weights(q);X=q[metrics_cols].to_numpy(float);req(np.isfinite(X).all(),"finite metrics")
    z={k:float(v) for k,v in zip(metrics_cols,w@X)}
    return {"cells":len(q),"areas":q.area.nunique(),"groups":q.group.nunique(),"patterns":q.pattern_id.nunique(),"mean_documented_bats":float(w@q.local_bats),"weighted_trait_source_coverage":float(w@(q.admitted/q.source_roster_mapped)),"weighted_positive_source_coverage":float(w@(q.documented_positive/q.source_roster_mapped)),"worst_single_plant_positive_cell_fraction":float(w@(q.local_worst_one_plant_loss>0)),"mean":z,"cell_equal":{k:float(v) for k,v in zip(metrics_cols,X.mean(0))}}
out={"stage":"B62A","effect_fitting":False,"source_pair_replay":len(P0),"source_list_replay":len(A0),"observed_enum_checks":enum_count,"scenarios":{}}
by=[]
for tag,q in T.groupby("lineage"):
    a=S[S.lineage==tag];w=weights(a.reset_index(drop=True));a=a.reset_index(drop=True)
    sup={"mapped_source_cells":len(a),"areas":a.area.nunique(),"groups":a.group.nunique(),"cells_with_any_admitted":int((a.admitted>0).sum()),"cells_with_any_documented":int((a.documented_positive>0).sum()),"cells_with_two_documented":int((a.documented_positive>=2).sum()),"weighted_admitted_fraction":float(w@(a.admitted/a.source_roster_mapped)),"weighted_documented_fraction":float(w@(a.documented_positive/a.source_roster_mapped))}
    multi=q[q.local_bats>=2];res={"support":sup,"all_positive_cells":summary(q)}
    if len(multi):
        res["multi_bat_primary"]=summary(multi)
        leave=[]
        for g,v in multi.groupby("group"):
            z=summary(v);by.append({"lineage":tag,"group":g,"cells":z["cells"],"areas":z["areas"],**z["mean"]})
            if multi.group.nunique()>1:
                y=summary(multi[multi.group!=g]);leave.append({"omitted_group":g,"delta_mean_loss_50":y["mean"]["delta_mean_loss_50"],"local_shared_variance_fraction_50":y["mean"]["local_shared_variance_fraction_50"],"delta_shared_variance_fraction_50":y["mean"]["delta_shared_variance_fraction_50"]})
        res["leave_group"]=leave
    out["scenarios"][tag]=res
pd.DataFrame(by).to_csv(OUT/"group_scenarios.csv",index=False)
out["limits"]="Conditional documented-resource portfolios; equal independent hypothetical plant loss probabilities, not observed plant decline or bat survival; full lists are counterfactual geography-unrestricted comparator, same positive species; no extrapolation to unsupported species or local plants, no p-values. Resource redundancy cannot identify actual functional replacement."
(OUT/"result.json").write_text(dump(out));print("B62A_RESULT",dump(out),flush=True)
