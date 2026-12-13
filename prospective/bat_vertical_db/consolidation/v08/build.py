#!/usr/bin/env python3
"""Internal structural join; no ecological fit, accepted-concept claim, or imputation."""
import csv, json, sqlite3, hashlib, pathlib, subprocess, urllib.request, io, re, math, shutil
from collections import Counter, defaultdict
import numpy as np
root=pathlib.Path.cwd(); here=pathlib.Path(__file__).resolve().parent
out=root/"bat_vertical_db_v08";out.mkdir(exist_ok=True)
pins=json.loads((here/"sources.json").read_text()); checks=0
def ck(x,msg):
    global checks
    checks+=1
    if not x: raise ValueError(msg)
def readcsv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def rawcsv(b):return list(csv.DictReader(io.StringIO(b.decode("utf-8-sig"),newline="")))
def gitsha(p):
    b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def path(k):
    p=root/pins[k]["path"];ck(gitsha(p)==pins[k]["blob"],"pin "+k);return p
def src(k):return readcsv(path(k))
def js(k):return json.loads(path(k).read_text())
def norm(s):
    return re.sub(r"[\s_]+","_",str(s or "").strip().lower())
def clean(s):return re.sub(r"[^a-z0-9]","",str(s).lower())
def binomial(s):return re.fullmatch(r"[a-z-]+_[a-z-]+",s or "") and not any(x in s.split("_") for x in ("sp","spp","cf","aff"))
def finite(x):
    try:
        z=float(x)
        return z if math.isfinite(z) else None
    except (TypeError,ValueError):return None
def positive(x):return finite(x) is not None and finite(x)>0
def idx(rows,col):
    x={r[col]:r for r in rows};ck(len(x)==len(rows),"unique key "+col);return x
def write(name,rows):
    if not rows:return
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with (out/name).open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def table(con,name,rows,cols=None,unique=()):
    fields=cols or list(dict.fromkeys(k for r in rows for k in r))
    q=lambda x:'"'+x.replace('"','""')+'"'
    con.execute("CREATE TABLE "+q(name)+" ("+",".join(q(k) for k in fields)+")")
    con.executemany("INSERT INTO "+q(name)+" VALUES ("+",".join("?" for _ in fields)+")",[[r.get(k) if r.get(k)!="" else None for k in fields] for r in rows])
    if unique:con.execute("CREATE UNIQUE INDEX "+q(name+"_key")+" ON "+q(name)+"("+",".join(map(q,unique))+")")
    ck(con.execute("SELECT COUNT(*) FROM "+q(name)).fetchone()[0]==len(rows),"SQL row replay "+name)
# Recreate and preserve prior observation tables exactly.
subprocess.run(["python3",str(here.parent/"v07/build.py")],check=True)
prior=root/"bat_vertical_db_v07/BatVerticalDB_v0.7_internal.sqlite"
db=out/"BatVerticalDB_v0.8_internal.sqlite";shutil.copyfile(prior,db)
with sqlite3.connect(db) as con:
    con.row_factory=sqlite3.Row
    binary=[dict(r) for r in con.execute("SELECT * FROM binary_observations")]
    native=[dict(r) for r in con.execute("SELECT * FROM native_observations")]
ck(len(binary)==1458 and len(native)==2960,"v07 observations")
keys=sorted({r["taxon_key"] for r in binary if r["taxon_key"]})
ck(len(keys)==208,"binary roster")
obslabels=sorted({(r["taxon_key"] or "",r["taxon_original"] or "") for r in binary})
labelset={norm(k) for k in keys}|{norm(n) for k,n in obslabels}
# Download versioned taxonomy: no fuzzy or geographic allocation. Receipt on any unavailable schema.
mdd_cfg=[
("accepted","MDD_v2.5_6904species.csv","533e662fd5b8f66a5f56c191e7efac44",15_000_000),
("synonyms","Species_Syn_v2.5.csv","018ab2df0e2f18b7aa032965511e3e11",85_000_000)]
mdd_receipt={}; mdd_rows={}
for role,name,md5,cap in mdd_cfg:
    url="https://zenodo.org/records/21654811/files/"+name+"?download=1"
    rec={"url":url,"expected_md5":md5}
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"BatVerticalDB research taxonomy audit v0.8"})
        with urllib.request.urlopen(req,timeout=60) as resp:b=resp.read(cap+1)
        if len(b)>cap:raise ValueError("download cap")
        rec.update(bytes=len(b),md5=hashlib.md5(b).hexdigest(),sha256=hashlib.sha256(b).hexdigest())
        if rec["md5"]!=md5:raise ValueError("published checksum mismatch")
        rr=rawcsv(b);rec.update(rows=len(rr),headers=list(rr[0]));mdd_rows[role]=rr
    except Exception as e:rec["error"]=type(e).__name__+": "+str(e)[:250]
    mdd_receipt[role]=rec
def col(rows,candidates,required=True):
    lookup={clean(k):k for k in rows[0]}
    for name in candidates:
        if clean(name) in lookup:return lookup[clean(name)]
    if required:raise ValueError("missing schema field "+str(candidates)+" headers "+str(list(rows[0])))
    return None
accepted={}; accepted_ids={}; syn=defaultdict(set); syn_schema=None
if "accepted" in mdd_rows:
    try:
        ar=mdd_rows["accepted"]
        name=col(ar,["sciName","scientificName","binomial","speciesName"])
        idc=col(ar,["id","MDD_ID","species_id"])
        order=col(ar,["order"]);fam=col(ar,["family"]); notes=col(ar,["taxonomyNotes"],False)
        country=col(ar,["countryDistribution"],False)
        for r in ar:
            if r[order].lower()!="chiroptera":continue
            k=norm(r[name])
            if k in accepted:raise ValueError("duplicate accepted name "+k)
            a=dict(mdd_id=r[idc],accepted_name=r[name],family=r[fam],has_taxonomy_note=bool(r.get(notes,"").strip()) if notes else False,country_distribution=r.get(country,"") if country else "")
            accepted[k]=a;accepted_ids[r[idc]]=k
        ck(len(ar)==6904 and len(accepted)>1000,"MDD release scope")
        mdd_receipt["accepted"]["bat_rows"]=len(accepted)
    except Exception as e:
        accepted={};accepted_ids={};mdd_receipt["accepted"]["schema_error"]=str(e)[:400]
if accepted and "synonyms" in mdd_rows:
    try:
        sr=mdd_rows["synonyms"]
        # v2.5 exact fields confirmed in executed receipt, no guessed schema.
        target=col(sr,["MDD_species_id"])
        targetname=col(sr,["MDD_species"])
        syncol=col(sr,["MDD_normalized_original_combination"])
        original=col(sr,["MDD_original_combination"])
        ordercol=col(sr,["MDD_order"])
        syn_schema={"synonym":syncol,"original_combination":original,"target_id":target,"target_name":targetname,"scope":"exact binomial combinations only; no fuzzy, root-name-only or name-usages parsing"}
        sr_hits=0;target_conflict=0;unresolved_target=0
        for r in sr:
            if norm(r.get(ordercol))!="chiroptera":continue
            kk={norm(r.get(syncol)),norm(r.get(original))}
            kk={sk for sk in kk if sk in labelset and binomial(sk)}
            if not kk:continue
            t=accepted_ids.get(str(r.get(target,"")).strip())
            tn=norm(r.get(targetname));tn=tn if tn in accepted else None
            if t and tn and t!=tn:target_conflict+=1;continue
            t=t or tn
            if not t:unresolved_target+=1;continue
            for sk in kk:syn[sk].add(t)
            sr_hits+=1
        mdd_receipt["synonyms"].update(schema_used=syn_schema,matched_source_rows=sr_hits,conflicting_id_name_rows=target_conflict,unresolved_target_rows=unresolved_target,matched_label_keys=len(syn))
        ck(len(sr)==66616,"MDD synonym release scope")
    except Exception as e:mdd_receipt["synonyms"]["schema_error"]=str(e)[:400];syn.clear()
def candidates(name):
    k=norm(name)
    return ({k} if k in accepted else set())|syn.get(k,set()) if binomial(k) else set()
tax=[];tax_candidates=[]
for k in keys:
    valid=binomial(k); cand=candidates(k)
    state=("reference_unavailable" if not accepted else "non_binomial_or_qualified" if not valid else "accepted_name_exact" if k in accepted and len(cand)==1 else "multiple_name_candidates" if len(cand)>1 else "synonym_candidate_only" if cand else "unmatched_name")
    v=accepted.get(k,{}) if state=="accepted_name_exact" else {}
    tax.append(dict(taxon_key=k,name_match_status=state,mdd_id_exact=v.get("mdd_id"),mdd_accepted_name_exact=v.get("accepted_name"),mdd_family_exact=v.get("family"),candidate_count=len(cand),candidate_names=";".join(sorted(accepted[x]["accepted_name"] for x in cand)),concept_gate="historical_concept_not_certified",automatic_rekey="false"))
    for t in sorted(cand):tax_candidates.append(dict(taxon_key=k,candidate_id=accepted[t]["mdd_id"],candidate_name=accepted[t]["accepted_name"],candidate_family=accepted[t]["family"],relation="exact_accepted_name" if t==k else "nomenclatural_synonym_candidate",automatic_rekey="false"))
raw_tax=[]
for k,n in obslabels:
    a,b=candidates(k),candidates(n)
    raw_tax.append(dict(taxon_key=k,taxon_original=n,literal_name_differs=int(norm(n)!=norm(k)),original_candidate_names=";".join(sorted(accepted[x]["accepted_name"] for x in b)),key_candidate_names=";".join(sorted(accepted[x]["accepted_name"] for x in a)),shared_candidate_count=len(a&b),name_conflict=int(bool(a and b and not(a&b))),concept_gate="manual_review_required"))
# Pinned source-specific traits. Preserve values and distinct scales, never infer missing values.
F=idx(src("functional"),"species"); C=idx(src("conenna"),"species"); D=idx(src("digits"),"species"); J=js("jdf"); JT=idx(J["traits"],"species"); MA=idx(src("mass"),"species"); CT=idx(src("climate_traits"),"species")
ck(len(JT)==29,"JDF29 roster")
dietcols=["det_inv","det_vend","det_vect","det_vfish","det_vunk","det_scav","det_fruit","det_nect","det_seed","det_plantother"]
trait_sources=[]; coverage=[]
for k in keys:
    f,c,d,j,m,ct=[x.get(k,{}) for x in (F,C,D,JT,MA,CT)]
    for source,r,variables in [
        ("functional",f,["adult_mass_g","analysis_mass_g","AR","regional_AR","WL_N_m2","PF","duration","Band","basilar_mm","cochlear_turns","guild",*dietcols]),
        ("conenna",c,["body.mass","forearm.length","aspect.ratio","wing.loading","peak.f","duration"]),
        ("digits",d,["n","FL","LD3","LD4","LD5"]),
        ("jdf",j,["FL","LD3","LD5","vouchers","AR","PF"]),
        ("mass",m,["Mass.g","Mass.Method","ratio","flag"]),
        ("climate_traits",ct,["climate_cells","temp_mean","temp_sd","lograin_mean","lograin_sd"])]:
        for var in variables:
            if r.get(var) is not None and r.get(var)!="":
                trait_sources.append(dict(taxon_key=k,source=source,source_blob=pins[source]["blob"],source_field=var,value=str(r[var]),numeric_value=finite(r[var]),source_flag=str(r.get("flag","")),match="exact_archive_key",concept_gate="unreviewed",unit_policy="source_native_no_conversion"))
    dv=[finite(f.get(x)) for x in dietcols]
    diet=all(x is not None and 0<=x<=100 for x in dv) and abs(sum(dv)-100)<0.01
    dig=bool(d and d.get("flag")=="ok" and all(positive(d.get(x)) for x in ("FL","LD3","LD5")))
    coverage.append(dict(taxon_key=k,mdd_status=next(t["name_match_status"] for t in tax if t["taxon_key"]==k),
        functional_mass=int(positive(f.get("analysis_mass_g"))),conenna_mass=int(positive(c.get("body.mass"))),
        functional_AR=int(positive(f.get("AR"))),conenna_AR=int(positive(c.get("aspect.ratio"))),
        functional_PF=int(positive(f.get("PF"))),conenna_PF=int(positive(c.get("peak.f"))),
        functional_WL=int(positive(f.get("WL_N_m2"))),diet_complete=int(diet),
        digits_unflagged=int(dig),digits_flagged=int(bool(d and d.get("flag")!="ok")),
        jdf_joint=int(bool(j and all(positive(j.get(x)) for x in ("FL","LD3","LD5","AR","PF")))),
        functional_mass_AR_PF_diet=int(positive(f.get("analysis_mass_g")) and positive(f.get("AR")) and positive(f.get("PF")) and diet),
        source_any_AR=int(positive(f.get("AR")) or positive(c.get("aspect.ratio")) or positive(j.get("AR"))),
        source_any_PF=int(positive(f.get("PF")) or positive(c.get("peak.f")) or positive(j.get("PF"))),
        source_any_mass=int(positive(f.get("analysis_mass_g")) or positive(c.get("body.mass"))),
        range_climate=int(all(finite(ct.get(x)) is not None for x in ("temp_mean","temp_sd","lograin_mean","lograin_sd"))),
        primary_eligible="false"))
# Keep archived matrices separate, no zero-fill across different rosters.
with np.load(path("phylo"),allow_pickle=False) as z:
    names=[str(x) for x in z["names"]]; K=np.asarray(z["cov"],float)
ck(len(set(names))==len(names) and K.shape==(len(names),len(names)),"phylo shape")
ck(np.max(abs(K-K.T))<1e-8 and np.max(abs(K.diagonal()-1))<1e-8 and np.linalg.eigvalsh(K).min()>-1e-9,"phylo covariance")
with np.load(path("ages"),allow_pickle=False) as z:
    an=[str(x) for x in z["names"]]; ages=np.asarray(z["ages_ma"],float)
ck(ages.ndim==3 and ages.shape[1:]==(len(an),len(an)) and len(an)==len(set(an)),"node age shape")
ck(np.isfinite(ages).all() and (ages>=-1e-9).all() and np.max(abs(ages-ages.transpose(0,2,1)))<1e-8,"node ages")
nix={k:i for i,k in enumerate(names)};aix={k:i for i,k in enumerate(an)}
for r in coverage:
    r["phylogeny_cov_exact"]=int(r["taxon_key"] in nix)
    r["phylogeny_age_exact"]=int(r["taxon_key"] in aix)
    r["full_functional_plus_phylo"]=int(r["functional_mass_AR_PF_diet"] and r["phylogeny_cov_exact"])
phylo_index=[dict(matrix_id="phylacine_bm_archived",taxon_key=k,matrix_index=nix[k]) for k in keys if k in nix]+[dict(matrix_id="phylacine_20_age_archived",taxon_key=k,matrix_index=aix[k]) for k in keys if k in aix]
for s,name in [("phylo","phylogeny_archived.npz"),("ages","node_ages_archived.npz")]:shutil.copyfile(root/pins[s]["path"],out/name)
# Forest environment values at their existing spatial and temporal support.
forests=sorted({r["landscape_id"] for r in binary})
FR=idx(src("forest"),"forest"); GE=idx(js("gedi")["sites"],"forest")
coords=src("coords"); fc=src("forest_climate"); IN=src("intake"); RE=src("recovery")
env=[];coord=[]
for k in forests:
    r=FR.get(k);g=GE.get(k)
    if r: 
        env.append(dict(landscape_id=k,source="forest",source_blob=pins["forest"]["blob"],canopy_m=finite(r["canopy"]),wood_fraction=finite(r["wood_fraction"]),grid_row=r["row"],grid_col=r["column"],support="archived coarse landscape grid; not local net plot"))
        coord.append(dict(landscape_id=k,source="forest",lat=finite(r["lat"]),lon=finite(r["lon"]),scope="archived coarse grid reference",source_blob=pins["forest"]["blob"]))
    if g:env.append(dict(landscape_id=k,source="gedi",source_blob=pins["gedi"]["blob"],grid_row=g["row"],grid_col=g["col"],pavd_profile=json.dumps(g["profile"]),pavd_integral=g["integral"],foliage_centroid_m=g["centroid"],low_0_10_fraction=g["low_0_10"],min_count=g["min_count"],support="12 km GEDI landscape cell, 2019–2023; no local calibration"))
    for r in coords:
        if r["forest"]==k:coord.append(dict(landscape_id=k,source="coords",lat=finite(r["lat"]),lon=finite(r["lon"]),scope=r["precision"],source_blob=pins["coords"]["blob"],source_detail=r["source"]))
    # Source's method-specific site reference and climate, deduplicate identical metadata not records.
    values={(r["method"],r["lat"],r["lon"],r["coord_grain"],r["temp"],r["rain"]) for r in fc if r["forest"]==k}
    for method,lat,lon,scope,temp,rain in sorted(values):
        coord.append(dict(landscape_id=k,source="forest_climate",method=method,lat=finite(lat),lon=finite(lon),scope=scope,source_blob=pins["forest_climate"]["blob"]))
        env.append(dict(landscape_id=k,source="forest_climate",method=method,source_blob=pins["forest_climate"]["blob"],temperature_source_native=finite(temp),rain_source_native=finite(rain),support="WorldClim archived site reference; no new raster extraction"))
    for r in IN:
        if r["landscape"]==k and r["layer"]=="lower":coord.append(dict(landscape_id=k,source="intake",lat=finite(r["latitude"]),lon=finite(r["longitude"]),scope=r["coordinate_scope"],source_blob=pins["intake"]["blob"]))
    for r in RE:
        if r["site"]==k and r["layer"]=="lower":coord.append(dict(landscape_id=k,source="recovery",lat=finite(r["latitude"]),lon=finite(r["longitude"]),scope=r["coordinate_scope"],source_blob=pins["recovery"]["blob"]))
for r in coord:ck(r["lat"] is not None and r["lon"] is not None and -90<=r["lat"]<=90 and -180<=r["lon"]<=180,"coordinate range")
env_cov=[]
for k in forests:
    cc=[r for r in coord if r["landscape_id"]==k]; ec=[r for r in env if r["landscape_id"]==k]
    env_cov.append(dict(landscape_id=k,coordinate_reference=int(bool(cc)),coordinate_candidates=len(cc),coarse_canopy=int(k in FR and finite(FR[k]["canopy"]) is not None),gedi_profile=int(k in GE),archived_climate=int(any(r["source"]=="forest_climate" for r in ec)),local_matched_structure=0,environment_gate="landscape_support_only_not_local"))
# Coverage audit by taxon, observed pair, and landscape. Never interpret as admission.
cv=idx(coverage,"taxon_key");ev=idx(env_cov,"landscape_id")
pairs=defaultdict(list)
for r in binary:pairs[r["pair_id"]].append(r)
ck(len(pairs)==729 and all(len(v)==2 for v in pairs.values()),"pair cardinality")
support=[]
for p,rr in sorted(pairs.items()):
    x=rr[0];k=x["taxon_key"];f=x["landscape_id"];c=cv.get(k,{});e=ev[f]
    known=all(r["count"] is not None for r in rr)
    n=sum(r["count"] or 0 for r in rr) if known else None
    goodratio=all(positive(r["effort_upper_lower_ratio"]) for r in rr)
    abs_eff=all(positive(r["effort_m2h"]) for r in rr)
    support.append(dict(pair_id=p,taxon_key=k,landscape_id=f,campaign_id=x["campaign_id"],condition=x["condition"],method=x["method"],analysis_gate=x["analysis_gate"],known_counts=int(known),count_total=n,effort_ratio_present=int(goodratio),absolute_area_effort_present=int(abs_eff),mdd_exact_name=int(c.get("mdd_status")=="accepted_name_exact"),any_mass=c.get("source_any_mass",0),any_AR=c.get("source_any_AR",0),any_PF=c.get("source_any_PF",0),diet=c.get("diet_complete",0),digits=c.get("digits_unflagged",0),joint_JDF=c.get("jdf_joint",0),phylo=c.get("phylogeny_age_exact",0),functional_complete=c.get("full_functional_plus_phylo",0),coarse_canopy=e["coarse_canopy"],gedi=e["gedi_profile"],primary_eligible="false"))
def stat(z):
    return dict(pairs=len(z),keys=len({r["taxon_key"] for r in z if r["taxon_key"]}),landscapes=len({r["landscape_id"] for r in z}),campaigns=len({r["campaign_id"] for r in z}))
groups={}
for method in ("capture","acoustic"):
    rows=[r for r in support if r["method"]==method]
    for cut in (0,5,10):
        z=[r for r in rows if r["known_counts"] and r["count_total"]>=cut and r["taxon_key"]]
        groups[method+"_"+str(cut)]={"paired_known":stat(z),"with_effort_ratio":stat([r for r in z if r["effort_ratio_present"]]),"with_absolute_area_effort":stat([r for r in z if r["absolute_area_effort_present"]]),"joint_JDF":stat([r for r in z if r["joint_JDF"] and r["phylo"] and r["effort_ratio_present"]]),"joint_JDF_GEDI":stat([r for r in z if r["joint_JDF"] and r["phylo"] and r["effort_ratio_present"] and r["gedi"]]),"functional_complete":stat([r for r in z if r["functional_complete"] and r["effort_ratio_present"]]),"functional_complete_GEDI":stat([r for r in z if r["functional_complete"] and r["effort_ratio_present"] and r["gedi"]])}
for r in coverage:
    r["observed_landscapes"]=len({x["landscape_id"] for x in support if x["taxon_key"]==r["taxon_key"] and x["known_counts"] and x["count_total"]>0})
summary=dict(status="STRUCTURAL_JOIN_ONLY_NO_ECOLOGICAL_FIT",binary_keys=len(keys),binary_landscapes=len(forests),taxonomy_counts=dict(Counter(r["name_match_status"] for r in tax)),taxonomy_synonym_schema_succeeded=bool(syn_schema and not mdd_receipt.get("synonyms",{}).get("schema_error")),original_key_pairs=len(raw_tax),original_key_name_conflicts=sum(r["name_conflict"] for r in raw_tax),original_key_literal_differences=sum(r["literal_name_differs"] for r in raw_tax),trait_coverage={k:sum(r[k] for r in coverage) for k in coverage[0] if isinstance(coverage[0][k],int) and k!="observed_landscapes"},environment_coverage={k:sum(r[k] for r in env_cov) for k in ("coordinate_reference","coarse_canopy","gedi_profile","archived_climate","local_matched_structure")},phylo_matrices={"bm_species":len(names),"age_species":len(an),"age_draws":ages.shape[0]},support=groups,mdd_receipt=mdd_receipt,independent_holdouts=0,limitations=["Exact name matches not verified historical taxonomic concepts. No automatic rekey, no synonym merge.","Traits retained as archived source values, flags and units, no gap-filling or cross-source averaging.","Forest context is coarse or regional, not contemporary local vertical measurements.","Counts are source records, not true height occupancy. Coverage is not final modeling eligibility."])
with sqlite3.connect(db) as con:
    table(con,"taxonomy_name_audit",tax,unique=["taxon_key"])
    table(con,"taxonomy_candidate_links",tax_candidates,cols=["taxon_key","candidate_id","candidate_name","candidate_family","relation","automatic_rekey"])
    table(con,"taxonomy_original_label_audit",raw_tax,unique=["taxon_key","taxon_original"])
    table(con,"trait_source_values",trait_sources,unique=["taxon_key","source","source_field"])
    table(con,"species_feature_coverage",coverage,unique=["taxon_key"])
    table(con,"phylogeny_matrix_index",phylo_index,unique=["matrix_id","taxon_key"])
    table(con,"forest_coordinate_candidates",coord)
    table(con,"forest_environment_sources",env)
    table(con,"forest_feature_coverage",env_cov,unique=["landscape_id"])
    table(con,"pair_join_coverage",support,unique=["pair_id"])
    con.execute("CREATE VIEW binary_observation_feature_index AS SELECT b.*, t.mdd_id_exact,t.name_match_status,s.jdf_joint,s.full_functional_plus_phylo,s.digits_unflagged,s.phylogeny_age_exact,e.coordinate_reference,e.coarse_canopy,e.gedi_profile FROM binary_observations b LEFT JOIN taxonomy_name_audit t ON b.taxon_key=t.taxon_key LEFT JOIN species_feature_coverage s ON b.taxon_key=s.taxon_key LEFT JOIN forest_feature_coverage e ON b.landscape_id=e.landscape_id")
    ck(con.execute("SELECT COUNT(*) FROM binary_observation_feature_index").fetchone()[0]==1458,"join cardinality")
    ck(con.execute("SELECT COUNT(*) FROM independent_holdout").fetchone()[0]==0,"no promotion")
    ck(con.execute("PRAGMA integrity_check").fetchone()[0]=="ok","db integrity")
for name,rows in [("taxonomy_name_audit.csv",tax),("taxonomy_candidate_links.csv",tax_candidates),("taxonomy_original_label_audit.csv",raw_tax),("trait_source_values.csv",trait_sources),("species_feature_coverage.csv",coverage),("phylogeny_matrix_index.csv",phylo_index),("forest_coordinate_candidates.csv",coord),("forest_environment_sources.csv",env),("forest_feature_coverage.csv",env_cov),("pair_join_coverage.csv",support)]:write(name,rows)
summary["checks"]=checks;summary["source_blobs_verified"]=len(pins)
(out/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n")
(out/"README.txt").write_text("Internal research use only. v0.8 preserves v0.7 observation tables, adds source-specific features and name-audit tables. Exact string matches do not certify taxonomic concepts. No imputation or ecology fit. NPZ matrices have separate indices. Native and auxiliary observations are retained without merging and are not part of binary coverage counts. See summary and pair_join_coverage.csv. Do not redistribute underlying data until rights reviewed.\n")
print("V08_JOIN_SUMMARY "+json.dumps(summary,ensure_ascii=False),flush=True)
