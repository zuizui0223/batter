#!/usr/bin/env python3
import csv,json,subprocess,pathlib,hashlib
root=pathlib.Path.cwd()
here=pathlib.Path(__file__).resolve().parent
subprocess.run(["python3",str(here.parent/"v06/build.py")],check=True)
out=root/"consolidation_receipt"
p=out/"observations_internal.csv"
with p.open(encoding="utf8",newline="") as f:
    reader=csv.DictReader(f); fields=list(reader.fieldnames); rows=list(reader)
prior=json.loads((here/"prior_literal_counts.json").read_text())
assert prior["source_blob"]=="a4d54b2be27f42b6bfe032cf52ccfe0a94ae1589"
def key(s):return s.lower().replace(" ","_").replace(".","")
lookup={(x[0],key(x[1])):x for x in prior["rows"]}
fields += ["prior_analysis_exposure","independent_holdout_eligible","first_capture_count_known","capture_count_type"]
checked=0
for r in rows:
    r["prior_analysis_exposure"]="historical_or_not_reaudited"
    r["independent_holdout_eligible"]="false"
    r["first_capture_count_known"]=""
    r["capture_count_type"]="archive_original_unit"
    f={"Guaribas_SEMA3":"Guaribas","MorroSaoPedro":"Morro_Sao_Pedro"}.get(r["forest"])
    if not f:continue
    v=lookup[(f,key(r["taxon_original"]))]
    i=2 if r["layer"]=="lower" else 3
    assert int(r["count"])==v[i]
    r["prior_analysis_exposure"]="JDF29_20261205_and_later"
    r["role"]="development_prior_exposed_not_independent"
    r["primary_admission"]="campaign_known_prior_exposure_rights_taxonomy_pending"
    r["first_capture_count_known"]=str(v[i]-v[i+2])
    r["capture_count_type"]="author_excluded_recaptures" if f=="Guaribas" else "capture_events_including_recaptures"
    checked+=1
assert checked==62
with p.open("w",encoding="utf8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
j=json.loads((out/"summary.json").read_text())
j.update(status="INTERNAL_CONSOLIDATION_PRIOR_EXPOSED_NOT_NEW_HOLDOUT",prior_exact_count_cells_checked=checked,prior_exposed_source_pairs=31,new_independent_campaigns=0,known_first_capture_counts={s:sum(int(r["first_capture_count_known"]) for r in rows if r["forest"]==s) for s in ["Guaribas_SEMA3","MorroSaoPedro"]},branch_scan_receipt=json.loads((here/"campaign_adjudication.json").read_text())["branch_scan"],limitations=["26 landscapes in consolidated working inventory, not 26 newly certified eligible or independent holdouts","Guaribas and Morro previously analyzed; 25-landscape baseline had omitted Guaribas","Catuaba preferred effort supported by thesis but contradictory printed values retained","taxonomic concepts and redistribution rights not resolved; all records development only","no new ecological fit"])
assert j["known_first_capture_counts"]=={"Guaribas_SEMA3":1648,"MorroSaoPedro":78}
(out/"summary.json").write_text(json.dumps(j,ensure_ascii=False,indent=2)+"\n")
print("ADJUDICATED_SUMMARY "+json.dumps(j,ensure_ascii=False),flush=True)
