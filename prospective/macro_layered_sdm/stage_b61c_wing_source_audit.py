"""B61C no model fit: raw trait census and paired descriptive geographic readout."""
import hashlib,io,json,sys,zipfile,re
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def load(n,p):
    b=(ROOT/n).read_bytes();req(sha(b)==p,n+" hash");z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC");return z
def member(z,n):
    a=[s for s in z.namelist() if s.endswith(n)];req(len(a)==1,n+" unique");return z.read(a[0])
def csv(z,n,**kw):return pd.read_csv(io.BytesIO(member(z,n)),**kw)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def boolv(s):
    a=s.astype(str).str.casefold();req(a.isin(["true","false"]).all(),"boolean");return a.eq("true")
G=load("b61b.zip","47c8c9b602ba65e91621fbcffc42da5231812c2423ddee76c3f199cabad13899")
P=load("b61a.zip","3bd00a20822c6f92109c5d8db8204824e6525238eec7bb3e173476010b203635")
s=json.loads(member(G,"result.json"));req(s["effect_scoring"] is False and not s["support"]["all"]["combined_gate"],"frozen support gate")
raw=member(G,"pair_area.csv");req(sha(raw)==s["pair_sha"],"global pair hash")
d=pd.read_csv(io.BytesIO(raw),dtype={"group":str,"area":str});b=csv(P,"pair_area.csv",dtype={"group":str,"area":str})
targets=csv(G,"missing_wing_targets.csv");req(len(targets)==19 and len(targets[targets.lineage=="old_world"])==4,"target roster")
C=load("crane.zip","692b1d7b3556769bb670e0cc1b88e0e51138e319303d711cdc496d2c5d21ccac")
cr=member(C,"wingReview_wm_data_raw.csv");meta=member(C,"wingReview_metadata.csv")
req(sha(cr)=="f1d0f91bdc71e75de77ebaed50fc7263d93a08a3a4bcde37bc924ed569f52eff","raw source pin")
req(sha(meta)=="5a47b44432d9f452b7c5c1ca20204b947f5d6630a67db423a9b9362458145e1a","metadata pin")
def read(b):
    for e in ("utf-8-sig","cp1252","iso-8859-1"):
        try:return pd.read_csv(io.StringIO(b.decode(e)),dtype=str,keep_default_na=False)
        except UnicodeDecodeError:continue
r=read(cr);m=read(meta);N="scientificName.iucn"
req(len(r)==968 and r[N].nunique()==464 and m.loc[m.fieldTitle.eq("areaDefinition"),"dataDesc"].str.contains("lifting surface area",case=False).any(),"original source schema")
r["key"]=r[N].map(norm);r["source_row"]=np.arange(2,len(r)+2)
def pos(v):
    x=pd.to_numeric(v,errors="coerce");return x.where(np.isfinite(x)&x.gt(0))
for k in ["mass_g","wingSpan_cm","wingArea_cm2"]:r[k+"_p"]=pos(r[k])
r["AR_calc"]=r.wingSpan_cm_p**2/r.wingArea_cm2_p;r["WL_calc_SI"]=98.1*r.mass_g_p/r.wingArea_cm2_p
for k,cl in [("aspectRatio","AR_calc"),("wingLoading_Nm2","WL_calc_SI")]:
    present=~r[k].str.strip().str.lower().isin(["","na","nan","n/a"]);val=pos(r[k]);r[k+"_conflict"]=present&(~val.notna()|~(val/r[cl]).between(.8,1.2))
r["explicit_LSA"]=r.areaDefinition.str.strip().eq("LSA");r["valid_ref"]=r.refID.str.strip().ne("")
r["complete_primitives"]=r[["mass_g_p","wingSpan_cm_p","wingArea_cm2_p"]].notna().all(1)
r["strict_candidate"]=r.explicit_LSA&r.valid_ref&r.complete_primitives&~r.aspectRatio_conflict&~r.wingLoading_Nm2_conflict
target_names=set(targets.species);sel=r[r.key.isin(target_names|{"pteropus medius"})].copy()
fields=["source_row",N,"key","refID","year","areaDefinition","methodMeasurement","sex","sampleSize","mass_g","wingSpan_cm","wingArea_cm2","aspectRatio","wingLoading_Nm2","AR_calc","WL_calc_SI","explicit_LSA","valid_ref","complete_primitives","aspectRatio_conflict","wingLoading_Nm2_conflict","strict_candidate"]
sel[fields].to_csv(OUT/"target_raw_crane_rows.csv",index=False)
summary=[]
for q in targets.itertuples(index=False):
    a=sel[sel.key==q.species];summary.append({"lineage":q.lineage,"species":q.species,"partners_with_wing":q.partners_with_wing,"raw_rows":len(a),"references":a.refID.nunique(),"area_definitions":a.areaDefinition.value_counts().to_dict(),"complete_primitives":int(a.complete_primitives.sum()),"explicit_LSA":int(a.explicit_LSA.sum()),"strict_candidates":int(a.strict_candidate.sum())})
pd.DataFrame(summary).to_csv(OUT/"missing_trait_source_audit.csv",index=False)
alias=sel[sel.key=="pteropus medius"];req(not r.loc[r.key.isin(target_names),"strict_candidate"].any(),"unexpected exact eligible source row; inspect before proceeding")
def stats(q):
    q=q.reset_index(drop=True);w=np.zeros(len(q))
    for g,a in q.groupby("group"):
        for k,t in a.groupby("area"):
            w[t.index]=t.co_parent_count/t.co_parent_count.sum()/a.area.nunique()/q.group.nunique()
    req(abs(w.sum()-1)<1e-12,"weight sum")
    h=boolv(q.both_nonempty).to_numpy();w=w[h]/w[h].sum();q=q[h];a=q.full_jaccard.to_numpy(float);b=q.regional_jaccard.to_numpy(float)
    req(np.isfinite(a).all() and np.isfinite(b).all(),"both-side finite")
    return {"rows":len(q),"bats":len(set(q.a)|set(q.b)),"pairs":len(q[["a","b"]].drop_duplicates()),"areas":q.area.nunique(),"groups":q.group.nunique(),"full":float(w@a),"regional":float(w@b),"delta":float(w@(b-a)),"zero":float(w@(b==0)),"lost_given_original_sharing":float(w@((a>0)&(b==0))/(w@(a>0))) if w@(a>0)>0 else None,"positive_groups":sum(float(w[q.group.to_numpy()==g]@(b-a)[q.group.to_numpy()==g])>0 for g in q.group.unique())}
previous={k:stats(q) for k,q in b.groupby("lineage")};global_={k:stats(q) for k,q in d.groupby("lineage")}
req(abs(previous["new_world"]["regional"]-.12495263911771233)<1e-10 and abs(previous["old_world"]["regional"]-.13072829492235633)<1e-10,"B61A replay")
out={"stage":"B61C","model_refits":0,"new_admitted_wings":0,"old_world_source_audit":[q for q in summary if q["lineage"]=="old_world"],"new_world_missing_count":sum(q["lineage"]=="new_world" for q in summary),"new_world_raw_covered_count":sum(q["lineage"]=="new_world" and q["raw_rows"]>0 for q in summary),"unresolved_medius_label_rows":len(alias),"unresolved_medius_strict_candidates":int(alias.strict_candidate.sum()),"previous":previous,"full_global":global_,"limits":"No new inferred traits, no model fit, no p-value; full geographic coverage is changed estimand, not independent replication. Source labels and definitions retained."}
(OUT/"result.json").write_text(dump(out));print("B61C_RESULT",dump(out),flush=True)
