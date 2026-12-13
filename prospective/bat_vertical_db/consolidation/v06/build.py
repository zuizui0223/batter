#!/usr/bin/env python3
"""Build versioned INTERNAL candidate view; never overwrite archive or claim primary admission."""
import csv,json,pathlib,subprocess,tempfile,hashlib
from collections import Counter
root=pathlib.Path.cwd(); here=pathlib.Path(__file__).resolve().parent; out=root/"consolidation_receipt";out.mkdir(exist_ok=True)
base=root/"prospective/bat_vertical_db"
def read(p):return list(csv.DictReader(p.open(encoding="utf8",newline="")))
def git_blob(p):
    b=p.read_bytes();return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
npath=base/"original_recovery/v05/nunes2013_counts.csv"
assert git_blob(npath)=="5fec90903b18f01d2181b6eb079661bf8ac818ef"
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run(["node",str(base/"build.cjs"),tmp],check=True,stdout=subprocess.DEVNULL)
    obs=[json.loads(s) for s in (pathlib.Path(tmp)/"observations.jsonl").read_text().splitlines()]
assert len(obs)==1210
old_keys={x["taxon_key"] for x in obs if x["taxon_key"]}
orig_forest_count=len({x["landscape_id"] for x in obs})
assert orig_forest_count==25
for x in obs:
    x["effort_m2h_alternatives"]=None;x["effort_ratio_alternatives"]=None
    x["taxonomy_gate"]="not_reaudited";x["primary_admission"]="not_reaudited"
    if x["forest"]=="Catuaba":
        x["effort_m2h"]=13824 if x["layer"]=="lower" else 8640
        x["effort_upper_lower_ratio"]=8640/13824
        x["effort_m2h_alternatives"]=[] if x["layer"]=="lower" else [3456]
        x["effort_ratio_alternatives"]=[3456/13824]
        x["effort_note"]="Silva 2016 thesis results and Table I corroborate 8640 upper and 13824 lower; 2020 Table 1 conflicts, retain 3456 alternative. Height bounds not independently resolved."
        x["role"]="development_preferred_effort_sensitivity_required"
        x["effort_source_url"]="https://ppbio.inpa.gov.br/sites/default/files/Dissertacao_Richarlly_da_Costa_Silva_2016.pdf"
n=read(npath);v=json.loads((here/"visual_readback.json").read_text())
assert len(n)==len(v["cells"])==22
for r,q in zip(n,v["cells"]):
    assert r["taxon_original"]==q["taxon"] and int(r["lower_count"])==q["lower"] and int(r["upper_count"])==q["upper"]
    name=r["taxon_original"]; key=name.lower().replace(" ","_") if r["taxon_resolution"]=="binomial_as_printed" else None
    pair="Guaribas_SEMA3|capture|pooled|"+(key or name)
    for layer in ("lower","upper"):
        count=int(r[layer+"_count"])
        obs.append(dict(pair_id=pair,campaign_id="Nunes_2012_2013",landscape_id="Guaribas_SEMA3",forest="Guaribas_SEMA3",condition="pooled",method="capture",layer=layer,taxon_original=name,taxon_key=key,taxon_resolution=r["taxon_resolution"],taxonomy_gate=("archive_exact_key_unvalidated" if key in old_keys else "new_binomial_unvalidated") if key else "genus_only",count=count,recaptures=None,count_status="printed_count" if count else "printed_dash_zero_supported_by_margins",effort_m2h=45360 if layer=="lower" else 38880,effort_m2h_alternatives=[38880,54432] if layer=="lower" else [],effort_upper_lower_ratio=38880/45360,effort_ratio_alternatives=[1,38880/54432],native_height_note="ground up to 2.5 m" if layer=="lower" else "15 +/- 0.44 m nominal, stacked nets; exact bounds unspecified",height_min_m=0 if layer=="lower" else None,height_max_m=2.5 if layer=="lower" else None,effort_note="Nunes thesis methods + printed efforts; Sales 2018 repeats 7x2.5; Figure 5 caption 7x3 and 2014 abstract 6x2.5 differ; 36 concurrent 12h nights",unit_note="capture records, author excludes recaptures and 22 unknown capture-method individuals",source_url="https://repositorio.ufpb.br/jspui/bitstream/tede/4132/1/arquivototal.pdf",source_locator="Table 2 p32 (PDF index 33); visual readback",role="development_visual_verified_campaign_rights_taxonomy_pending",primary_admission="pending_campaign_rights_taxonomy",rights="Publicly readable thesis; redistribution terms not verified"))
def stat(z):
    return dict(cells=len(z),pairs=len({r["pair_id"] for r in z}),landscapes=len({r["landscape_id"] for r in z}),nonempty_matching_keys=len({r["taxon_key"] for r in z if r["taxon_key"]}),count_sum=sum(r["count"] or 0 for r in z),unresolved_cells=sum(not r["taxon_key"] for r in z),missing_count_cells=sum(r["count"] is None for r in z))
assert len(obs)==1254 and len({(x["pair_id"],x["layer"]) for x in obs})==1254
assert all(v==2 for v in Counter(x["pair_id"] for x in obs).values())
g=[x for x in obs if x["forest"]=="Guaribas_SEMA3"]
assert [sum(x["count"] for x in g if x["layer"]==s) for s in ("lower","upper")]==[383,1265]
assert len({x["landscape_id"] for x in obs})==26
assert sum(x["count"] or 0 for x in obs if x["method"]=="capture")==12773
fields=list(dict.fromkeys(k for r in obs for k in r))
with (out/"observations_internal.csv").open("w",encoding="utf8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
    for r in obs:w.writerow({k:json.dumps(z) if isinstance(z,list) else z for k,z in r.items()})
receipt=dict(status="INTERNAL_CONSOLIDATION_NOT_PRIMARY_ADMISSION",total=stat(obs),by_method={m:stat([r for r in obs if r["method"]==m]) for m in ("capture","acoustic")},new_candidate=stat(g),visual_cells_equal=44,new_binomial_matching_keys=sorted({r["taxon_key"] for r in g if r["taxon_key"] and r["taxon_key"] not in old_keys}),matching_keys_already_in_baseline=len({r["taxon_key"] for r in g if r["taxon_key"] in old_keys}),primary_archive_landscapes_unchanged=25,limitations=["internal development only; old archive flags not reaudited","no global accepted-name validation","novelty across all branch source aliases and reuse still requires review","no publication rights determination, no independent holdout or ecological fit"])
(out/"summary.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n");print("CONSOLIDATION_SUMMARY "+json.dumps(receipt,ensure_ascii=False),flush=True)
