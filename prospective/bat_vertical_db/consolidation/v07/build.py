#!/usr/bin/env python3
"""Build internal versioned database with separate, nonadditive observation representations."""
import csv,json,sqlite3,hashlib,subprocess
from pathlib import Path
from collections import Counter,defaultdict
root=Path.cwd(); here=Path(__file__).resolve().parent; out=root/"bat_vertical_db_v07";out.mkdir(exist_ok=True)
manifest=json.loads((here/"source_manifest.json").read_text())
checks=0
def check(x,msg):
    global checks
    checks+=1
    if not x:raise ValueError(msg)
def readcsv(p):
    with p.open(encoding="utf8",newline="") as f:return list(csv.DictReader(f))
def sha(p):
    b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def src(k):
    p=root/manifest[k]["path"];check(sha(p)==manifest[k]["blob"],"pin "+k)
    return json.loads(p.read_text(encoding="utf8")) if p.suffix==".json" else readcsv(p)
def norm(x):return x.lower().replace(" ","_")
def number(x):
    if x is None or x=="":return None
    y=float(x);return int(y) if y.is_integer() else y
def writecsv(p,rows):
    fields=list(dict.fromkeys(k for x in rows for k in x))
    with p.open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def unique(rows,cols,msg):
    check(len({tuple(r.get(k) for k in cols) for r in rows})==len(rows),msg)
def sumcols(rows,cols):return [sum(int(r[c]) for r in rows) for c in cols]
# Replay previous version; old files and main branch untouched.
subprocess.run(["python3",str(here.parent/"v06_1/adjudicate.py")],check=True)
binary=readcsv(root/"consolidation_receipt/observations_internal.csv")
check(len(binary)==1254,"v061 row count")
for r in binary:
    for k in ("count","recaptures","first_capture_count_known","effort_m2h","effort_upper_lower_ratio","height_min_m","height_max_m"):
        if k in r:r[k]=number(r[k])
    r.update(view_id="binary_working",source_origin="v0.6.1 pinned build",source_blob=None,
        effort_quality="archive_original",count_unit="capture_record" if r["method"]=="capture" else "archive_acoustic_unit",
        analysis_gate="development_only",prior_analysis_exposure=r.get("prior_analysis_exposure","historical_or_not_reaudited"))
# Bring in only efforts with matching existing panel, record totals and prior ratios.
effort=json.loads((here/"effort_metadata.json").read_text())
for m in effort["rows"]:
    z=[r for r in binary if r["forest"]==m["forest"] and r["method"]=="capture" and r["condition"]=="pooled"]
    check(len(z)==2*m["raw_rows"],"effort panel size "+m["forest"])
    check(sum(r["count"] or 0 for r in z)==m["raw_counts"],"effort count "+m["forest"])
    check(all(abs(r["effort_upper_lower_ratio"]-m["e"][1]/m["e"][0])<1e-8 for r in z),"effort ratio "+m["forest"])
    for r in z:
        r["effort_m2h"]=m["e"][0 if r["layer"]=="lower" else 1];r["effort_quality"]=m["quality"]
        r["effort_source_url"]=m["source"];r["effort_registry_blob"]=effort["source_blob"]
        r["effort_registry_note"]=m["note"]
basekeys={r["taxon_key"] for r in binary if r.get("taxon_key")}
baseforests={r["landscape_id"] for r in binary}
# Existing data recovered from other branches, never new holdout.
added=[]
def add_pair(f,camp,condition,name,k,lo,hi,e,height,source,url,gate,quality,unit="capture_record"):
    check(all(type(x)==int and x>=0 for x in (lo,hi)),"nonnegative integer source count")
    pair="|".join([f,"capture",condition,k or name])
    for i,layer in enumerate(("lower","upper")):
        v=(lo,hi)[i]
        row=dict(view_id="binary_working",pair_id=pair,campaign_id=camp,landscape_id=f,forest=f,condition=condition,method="capture",layer=layer,taxon_original=name,taxon_key=k,taxon_resolution="archive_literal_binomial_unvalidated" if k else "unresolved",taxonomy_gate="not_reaudited",count=v,count_status="source_table_zero_record" if v==0 else "source_table_count",recaptures=None,first_capture_count_known=None,capture_count_type="source_reported_unit_recapture_status_not_verified",count_unit=unit,effort_m2h=e[i] if e else None,effort_upper_lower_ratio=e[1]/e[0] if e else None,effort_quality=quality,effort_m2h_alternatives=None,effort_ratio_alternatives=None,height_min_m=None,height_max_m=None,native_height_note=height[i],source_url=url,source_locator=source,source_origin="archived prior extraction",source_blob=manifest["madre" if camp=="Madre_Selva_2012" else "external"]["blob"],unit_note="Not calibrated detection, published pooled observations",role=gate,primary_admission="not_reaudited",analysis_gate=gate,prior_analysis_exposure="prior_analysis_confirmed",independent_holdout_eligible="false",rights="Source rights not reverified")
        added.append(row)
M=src("madre")
check(len(M["rows"])==41,"Madre row count")
check([sum(r[i] for r in M["rows"]) for i in range(1,5)]==M["printed_totals"]==[129,132,189,142],"Madre printed margins")
check([sum(r[i]>0 for r in M["rows"]) for i in range(1,5)]==M["printed_richness"],"Madre richness")
for row in M["rows"]:
    for cond,i in (("flooded2012",1),("nonflooded2012",3)):
        add_pair("Madre_Selva","Madre_Selva_2012",cond,row[0],norm(row[0]),row[i],row[i+1],[14400,21600],["0.5–approximately 6 m","16–25 m"],M["source"],M["url"],"development_same_landscape_separate_campaign","scheduled_m2h")
E=src("external")
for name,forest,cond,n,expected in [("Morro_do_Elefante","Morro_do_Elefante","pooled",9,[76,18]),("Tolima","Tolima","pooled",11,[140,157])]:
    x=next(r for r in E["candidate_sources"] if r["forest"]==name);p=x["provenance"]
    check(len(x["rows"])==n,"external n")
    check([sum(r[k] for r in x["rows"]) for k in ("low","high")]==expected,"external margins "+name)
    check([[r["species"],r["low"],r["high"]] for r in x["rows"]]==p["rows"],"external source replay")
    for t in x["rows"]:
        add_pair(forest,("Weber_2005" if name=="Morro_do_Elefante" else "Garcia_Herrera_Tolima"),cond,t["species"],t["species"],t["low"],t["high"],p["effort"],["0.5–2 m","approximately 15 m; above-canopy wording, exact geometry unresolved"] if p["effort"] else ["source lower band not verified","source upper band not verified"],p["source"],"https://doi.org/"+p["doi"],"development_effort_review" if p["effort"] else "auxiliary_effort_unverified","reported_m2h" if p["effort"] else "unknown")
check(len(added)==204 and sum(r["count"] for r in added)==983,"new binary totals")
binary+=added
unique(binary,["pair_id","layer"],"binary keys")
check(len(binary)==1458 and len({r["pair_id"] for r in binary})==729,"binary totals")
check(len({r["landscape_id"] for r in binary})==28,"binary landscapes")
# Original/native observations are distinct representations; no additive union with binary.
native=[]; registry=[]
def reg(view,land,camp,relation,unit,note,source,gate):
    registry.append(dict(view_id=view,landscape_id=land,campaign_id=camp,relationship_to_binary=relation,record_unit=unit,source=source,source_blob=manifest[source]["blob"] if source in manifest else None,analysis_gate=gate,notes=note,add_to_binary="false",independent_holdout_eligible="false"))
def native_row(view,land,camp,panel,layer,taxon,count,unit,source,*,key=None,effort=None,effort_unit=None,date="",hour="",station="",note="",status=None,quality=""):
    check(type(count)==int and count>=0,"native count "+view)
    native.append(dict(view_id=view,landscape_id=land,campaign_id=camp,panel_id=panel,station=station,date=date,hour=hour,layer=layer,taxon_original=taxon,taxon_key=key,count=count,count_status=status or ("source_table_zero_record" if count==0 else "source_table_count"),record_unit=unit,effort=effort,effort_unit=effort_unit,effort_quality=quality,source=source,source_blob=manifest[source]["blob"],note=note,prior_analysis_exposure="prior_archive",independent_holdout_eligible="false"))
S=src("san")
check(len(S["rows"])==29 and [sum(r[i] for r in S["rows"]) for i in range(1,5)]==S["printed_totals"]==[100,153,111,84],"San Rafael margins")
check([sum(r[i]>0 for r in S["rows"]) for i in range(1,5)]==S["printed_richness"],"San richness")
reg("san_rafael_4","San_Rafael","Celis_Hidalgo_2017_2018","native_only_landscape","capture_record","All four layers are understory; headings differ by 0.5m from figure, ordinal only; exact effort unknown.","san","auxiliary_ordinal_only")
for name,*vals in S["rows"]:
    for l,v in zip("ABCD",vals):
        native_row("san_rafael_4","San_Rafael","Celis_Hidalgo_2017_2018","pooled",l,name,v,"capture_record","san",key=None if name.endswith("sp.") else norm(name),note="Ordinal understory stratum; no numerical height assigned")
# Amana captured seasonal strata: no unobserved wet upper cells inserted.
A=src("amana")
check(len(A)==60,"Amana table n")
cols=list(A[0])[1:]
check(sumcols(A,cols)==[180,88,138,49,231,217,72,106,110,51],"Amana margins")
reg("amana_capture_annex","Amana","capture_Amana","overlaps_binary_capture","capture_record","Original 10 observed forest-season-layer columns; wet varzea and igapo upper not sampled in table. Do not combine with pooled binary. Dry effort schedule only.","amana","alternative_representation")
for r in A:
    for c in cols:
        hab,season,l=c.split("_")
        e=([31680,9504] if hab=="tf" else [23760,7128])[l=="high"] if season=="dry" else None
        native_row("amana_capture_annex","Amana","capture_Amana",hab+"_"+season,l,r["source_taxon"],int(r[c]),"capture_record","amana",key=None,effort=e,effort_unit="m2h" if e else None,quality="scheduled_m2h" if e else "",note="Original label retained; not added to pooled capture totals")
P=src("profiles")
check(len(P)==34,"profile rows")
for forest,ns,tot,unit,effs,camp in [("Amana",22,[185,544,1191],"acoustic_pass",[4175,4506,4649],"acoustic_Amana"),("Bavarian",12,[114,95,76],"detection_minute",[100,100,100],"acoustic_Bavarian")]:
    z=[r for r in P if r["forest"]==forest];check(len(z)==ns and sumcols(z,["ground","subcanopy","canopy"])==tot,"profile margins "+forest)
    view="profiles_"+forest
    reg(view,forest,camp,"overlaps_binary_acoustic",unit,"Three observed forest positions; Amana minutes of recording, Bavarian nominal scheduled tree-nights; groups not inferred.","profiles","alternative_representation")
    for r in z:
        for l,e in zip(("ground","subcanopy","canopy"),effs):
            native_row(view,forest,camp,"pooled",l,r["original_name"],int(r[l]),unit,"profiles",key=r["species"],effort=e,effort_unit="recording_minute" if forest=="Amana" else "tree_night",quality="reported" if forest=="Amana" else "nominal_scheduled")
B=src("belarus")
taxa=list(B[0])[7:]
check(len(B)==42 and len(taxa)==18,"Belarus schema")
check(len({(r["date"],r["structure"],r["height"]) for r in B})==42,"Belarus matched cube")
reg("belarus_matched_nights","Belarus_E1","acoustic_Belarus_E1","overlaps_binary_acoustic","active_minute_as_archived","Seven selected matched nights, two structures, three heights; retain source taxon/group codes, do not interpret absent rows beyond published preview.","belarus","alternative_representation")
for r in B:
    for t in taxa:
        native_row("belarus_matched_nights","Belarus_E1","acoustic_Belarus_E1",r["structure"],r["height"],t,int(r[t]),"active_minute_as_archived","belarus",date=r["date"],station=r["plot"],note="Original code/group; no species mapping inferred")
N=src("nouragues")
check(len(N)==509 and sumcols(N,["low","high"])==[1604,9636],"Nouragues source margins")
reg("nouragues_hourly","Nouragues","acoustic_Nouragues","overlaps_binary_acoustic","acoustic_pass_as_archived","Sparse archived paired rows; no missing species-hour filled; exact operational effort not joined.","nouragues","alternative_representation")
for r in N:
    for l in ("low","high"):
        native_row("nouragues_hourly","Nouragues","acoustic_Nouragues","hourly",l,r["species"],int(r[l]),"acoustic_pass_as_archived","nouragues",key=r["species"],date=r["date"],hour=r["hour"],station=r["station"],note="Sparse source, zeros only as printed")
D=src("silva")
check(len(D)==46,"Silva rows")
silva_conflicts=[]
for prefix in ("cf","f"):
    view="bdffp_2020_"+prefix
    reg(view,"BDFFP","Silva2020_BDFFP_capture","same_landscape_alternative_campaign","capture_record","Prior archived four-height table; raw column/printed total discrepancy; retain all source values without repairing or fitting.","silva","quarantine_margin_conflict")
    for r in D:
        vals=[int(r[prefix+"_"+l]) for l in ("u","lm","um","sc")]
        if sum(vals)!=int(r[prefix+"_total"]):silva_conflicts.append(dict(condition=prefix,taxon=r["species"],layer_sum=sum(vals),printed_total=int(r[prefix+"_total"])))
        for l,v in zip(("u","lm","um","sc"),vals):
            native_row(view,"BDFFP","Silva2020_BDFFP_capture",prefix,l,r["species"],v,"capture_record","silva",key=None,note="Native layer codes; no geometry or effort assumed; printed row total stored in quarantine audit")
check(len(silva_conflicts)==1,"Silva discrepancy expected")
# Prior auxiliary sources: keep original form, not append to exact-count view.
aux={k:src(k) for k in ("francis","andreozzi_composition","andreozzi_effort","andreozzi_bounds","whybird","menzel","yurubi","yurubi_metadata")}
check(len(aux["francis"])==55 and sum(int(r["count"]) for r in aux["francis"])==244,"Francis margins")
check(len(aux["yurubi"])==7 and sumcols(aux["yurubi"],["lower_count","upper_count"])==[109,187],"Yurubi margins")
check(len(aux["andreozzi_composition"])==len(aux["andreozzi_bounds"])==130 and len(aux["andreozzi_effort"])==10,"rounded schema")
check(len(aux["whybird"])==14 and len(aux["menzel"])==5,"presence/rates schema")
unique(native,["view_id","panel_id","station","date","hour","layer","taxon_original"],"native keys")
check(len(native)==2960,"native rows")
for k,z in aux.items():reg("aux_"+k,"multiple_or_source_specific","see_source_table","auxiliary_separate","not_harmonized", "Original staged table; no additive use or exact count imputation.",k,"auxiliary_not_admitted")
# Standalone database. Store precise units and separate representations, no cross-view total exposed.
def save_table(con,name,rows,numeric=(),index=None):
    fields=list(dict.fromkeys(k for r in rows for k in r))
    quote=lambda s:'"'+s.replace('"','""')+'"'
    con.execute("CREATE TABLE "+quote(name)+" ("+",".join(quote(k)+(" REAL" if k in numeric else " TEXT") for k in fields)+")")
    con.executemany("INSERT INTO "+quote(name)+" VALUES ("+",".join("?" for _ in fields)+")",[[r.get(k) if r.get(k)!="" else None for k in fields] for r in rows])
    if index:con.execute("CREATE UNIQUE INDEX "+quote(name+"_key")+" ON "+quote(name)+"("+",".join(map(quote,index))+")")
    check(con.execute("SELECT COUNT(*) FROM "+quote(name)).fetchone()[0]==len(rows),"SQL row replay "+name)
def stats(z):
    return dict(cells=len(z),pairs=len({r["pair_id"] for r in z}),landscapes=len({r["landscape_id"] for r in z}),nonempty_matching_keys=len({r["taxon_key"] for r in z if r.get("taxon_key")}),record_sum=sum(r["count"] or 0 for r in z),unresolved_cells=sum(not r.get("taxon_key") for r in z),missing_count_cells=sum(r["count"] is None for r in z))
method={m:stats([r for r in binary if r["method"]==m]) for m in ("capture","acoustic")}
check(method["capture"]["record_sum"]==13756 and method["acoustic"]["record_sum"]==182191,"binary unit margins")
db=out/"BatVerticalDB_v0.7_internal.sqlite"
if db.exists():db.unlink()
with sqlite3.connect(db) as con:
    save_table(con,"binary_observations",binary,("count","recaptures","first_capture_count_known","effort_m2h","effort_upper_lower_ratio","height_min_m","height_max_m"),["pair_id","layer"])
    save_table(con,"native_observations",native,("count","effort"),["view_id","panel_id","station","date","hour","layer","taxon_original"])
    save_table(con,"representation_registry",registry,index=["view_id"])
    save_table(con,"source_manifest",[dict(source_id=k,**v) for k,v in manifest.items()],index=["source_id"])
    save_table(con,"quarantine_silva_discrepancies",silva_conflicts,("layer_sum","printed_total"))
    for k,z in aux.items():save_table(con,"aux_"+k,z)
    con.execute("CREATE VIEW binary_capture_working AS SELECT * FROM binary_observations WHERE method='capture'")
    con.execute("CREATE VIEW binary_acoustic_working AS SELECT * FROM binary_observations WHERE method='acoustic'")
    con.execute("CREATE VIEW native_nonquarantined AS SELECT n.* FROM native_observations n JOIN representation_registry r USING(view_id) WHERE r.analysis_gate!='quarantine_margin_conflict'")
    con.execute("CREATE VIEW independent_holdout AS SELECT * FROM binary_observations WHERE independent_holdout_eligible='true'")
    check(con.execute("SELECT COUNT(*) FROM independent_holdout").fetchone()[0]==0,"holdout")
    check(con.execute("PRAGMA integrity_check").fetchone()[0]=="ok","sqlite integrity")
    check(con.execute("SELECT SUM(count) FROM binary_capture_working").fetchone()[0]==13756,"SQL count replay")
writecsv(out/"binary_observations.csv",binary);writecsv(out/"native_observations.csv",native);writecsv(out/"representation_registry.csv",registry)
writecsv(out/"source_manifest.csv",[dict(source_id=k,**v) for k,v in manifest.items()])
for k,z in aux.items():writecsv(out/("aux_"+k+".csv"),z)
viewstats={v:{"cells":sum(r["view_id"]==v for r in native),"record_sum_within_view":sum(r["count"] for r in native if r["view_id"]==v)} for v in dict.fromkeys(r["view_id"] for r in native)}
summary=dict(status="INTERNAL_UNIFIED_DATABASE_NO_NEW_INDEPENDENT_ADMISSION",binary={"cells":len(binary),"pairs":729,"landscapes":28,"matching_keys":len({r["taxon_key"] for r in binary if r.get("taxon_key")}),"by_method":method},added_binary={"pairs":102,"records":983,"source_counts":{"Madre_Selva_2012":592,"Morro_do_Elefante":94,"Tolima":297}},native={"cells":len(native),"views":viewstats,"native_only_landscapes":["San_Rafael"],"overlap_views_not_additive":True,"quarantined_silva":silva_conflicts},auxiliary_rows={k:len(z) for k,z in aux.items()},effort_restored_existing_panels=len(effort["rows"]),source_blobs_verified=len(manifest),checks=checks,new_independent_campaigns=0,sqlite_integrity="ok",limitations=["All data historical/outcome-exposed or not reaudited; no new ecological analysis.","Binary view contains mixed admission states and effort units; not a final modeling roster.","Native and auxiliary views overlap binary and must not be summed.","No taxonomic concept reconciliation or redistribution rights verification; no new original PDF double extraction.","Not exhaustive across every branch and file."])
(out/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2)+"\n")
(out/"README.txt").write_text("INTERNAL DEVELOPMENT DATA ONLY. Start with summary.json and representation_registry.csv. SQLite: binary_capture_working and binary_acoustic_working separate; native_observations contains native-height/time views, overlapping representations; auxiliary tables preserve rounded/presence/rate/marginal data. Do not sum counts across views or methods. independent_holdout is intentionally empty. No main/atlas change. Rights and taxonomy review pending.\n")
print("UNIFIED_DB_SUMMARY "+json.dumps(summary,ensure_ascii=False),flush=True)
