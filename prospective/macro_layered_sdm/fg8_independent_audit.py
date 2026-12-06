"""Independent FG8 audit: standard library only, no source re-fetch or bat data."""
import csv,io,zipfile,hashlib,json,sys,math,statistics as st
from pathlib import Path
from collections import defaultdict
src,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
raw=src.read_bytes()
assert hashlib.sha256(raw).hexdigest()=="8a5ab30ccb1d7dcf1997dc82a4489cc2fcdeba1e21b56e3abffeb2f9fa070976"
z=zipfile.ZipFile(io.BytesIO(raw));assert z.testzip() is None
def read(name):
    paths=[n for n in z.namelist() if Path(n).name==name];assert len(paths)==1
    return z.read(paths[0])
def rows(n):return list(csv.DictReader(io.StringIO(read(n).decode())))
q=json.loads(read("result.json"))
S=rows("species_area_trait_support.csv");P=rows("paired_area_contrasts.csv");F=rows("common_family_contrasts.csv");L=rows("plant_trait_ledger.csv");T=rows("tallo_local_support.csv");FF=rows("fold_food_list_support.csv")
assert len(L)==170 and len(S)==(24+29)*7 and len(FF)==77
assert sum(bool(r["height_m"]) for r in L)==112
assert sum(int(r["size"]) for r in T)==2097 and sum(int(r["size"])>=5 for r in T)==45
assert len({(r["frame"],r["fold"],r["area"],r["bat"]) for r in S})==len(S)
groups=defaultdict(list)
for r in S:groups[(r["frame"],r["fold"],r["area"])].append(r)
maps={(r["frame"],r["fold"],r["area"],r["endpoint"],r["weight"],r["omit"]):r for r in P}
assert len(maps)==len(P)
maxerr=0;verified=0
for key,r in maps.items():
    frame,fold,area,col,weight,omit=key
    v=[a for a in groups[(frame,fold,area)] if a[col] and a["genus"]!=omit]
    means=[]
    for g in ("canopy","understory"):
        u=[a for a in v if a["guild"]==g];assert len(u)==int(r[g+"_bats"])
        by=defaultdict(list)
        for a in u:by[a["genus"]].append(float(a[col]))
        assert len(by)==int(r[g+"_genera"])
        val=st.mean(float(a[col]) for a in u) if weight=="species" else st.mean(st.mean(b) for b in by.values())
        means.append(val);maxerr=max(maxerr,abs(val-float(r[g])))
    maxerr=max(maxerr,abs(means[0]-means[1]-float(r["contrast"])));verified+=1
assert maxerr<1e-12
# Independently reconstruct all eligible area summaries for common family comparator and each saved endpoint.
a=defaultdict(list)
for r in F:
    if r["eligible_area"]=="True":a[(r["frame"],r["fold"],r["area"])].append(float(r["contrast"]))
assert all(len(v)>=2 for v in a.values())
for (f,fold,area),v in a.items():
    P.append({"frame":f,"fold":fold,"area":area,"endpoint":"common_family_only","weight":"family_equal","omit":"none","contrast":str(st.mean(v))})
agg=defaultdict(list)
for r in P:agg[(r["endpoint"]+"|"+r["weight"]+"|"+r["omit"],r["frame"],r["fold"])].append(float(r["contrast"]))
for k,fr in q["paired"].items():
    for f,v in fr.items():
        a2={fold:st.mean(a) for (kk,ff,fold),a in agg.items() if kk==k and ff==f}
        assert len(a2)==v["folds"] and sum(len(a) for (kk,ff,fold),a in agg.items() if kk==k and ff==f)==v["areas"]
        for fold,s in a2.items():maxerr=max(maxerr,abs(s-v["fold_gains"][fold]))
        if a2:
            vals=list(a2.values());maxerr=max(maxerr,abs(st.mean(vals)-v["mean_contrast"]))
            assert sum(x>0 for x in vals)==v["positive_folds"]
            if len(vals)>1:
                loo=[st.mean(vals[:i]+vals[i+1:]) for i in range(len(vals))]
                maxerr=max(maxerr,abs(min(loo)-v["loo_min"]),abs(max(loo)-v["loo_max"]))
        verified+=1
assert maxerr<1e-12
# Describe which common plant families contribute; use the same eligible areas, no new scoring arm.
families=defaultdict(list)
for r in F:
    if r["eligible_area"]=="True":families[(r["frame"],r["family"],r["fold"])].append(float(r["contrast"]))
fam=[]
for f in ("core","broad"):
    for family in sorted({a for (ff,a,k) in families if ff==f}):
        folds={k:st.mean(v) for (ff,a,k),v in families.items() if ff==f and a==family}
        fam.append({"frame":f,"family":family,"areas":sum(len(v) for (ff,a,k),v in families.items() if ff==f and a==family),"folds":len(folds),"mean":st.mean(folds.values()),"positive_folds":sum(x>0 for x in folds.values())})
# A fixed source-only coverage census; report Tallo support explicitly including zero paired areas.
support={}
for f in ("core","broad"):
    ss=[r for r in S if r["frame"]==f];support[f]={}
    for col in ("height_pass","life_pass","tallo_pass"):
        support[f][col]={g:sum(r[col]=="True" for r in ss if r["guild"]==g) for g in ("canopy","understory")}
    support[f]["tallo_paired_areas"]=sum(r["frame"]==f and r["endpoint"]=="tallo_log_height" and r["weight"]=="species" and r["omit"]=="none" for r in P)
res={"status":"PASS","source_zip_sha256":hashlib.sha256(raw).hexdigest(),"verified_aggregates_and_rows":verified,"max_abs_error":maxerr,"family_descriptive":fam,"trait_coverage":support,"limitations":"Independent arithmetic only; source identities inherited; family descriptions conditional on eligible common-family areas."}
(out/"audit.json").write_text(json.dumps(res,indent=2)+"\n")
print("FG8_AUDIT",json.dumps(res),flush=True)
