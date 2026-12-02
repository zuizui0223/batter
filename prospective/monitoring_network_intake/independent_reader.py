"""Independent reader and label census: no raw rows in output."""
import base64,collections as C,csv,hashlib,json,re,subprocess
from pathlib import Path
import requests
OUT=Path("independent_reader_results");OUT.mkdir(exist_ok=True)
TMP=Path("reader_private");TMP.mkdir(exist_ok=True)
R={"status":"START","design":"f4f2631404ed98abad14d94981fe928e7b856395","source":{"url":"https://irma.nps.gov/DataStore/DownloadFile/636745?Reference=2271992","expected_bytes":908894208,"expected_sha256":"c4331dbcb3d8a2e885325b17ea366bdbb30c91471f87a1b38afc2048b4901c00"},"limits":["Independent selected-field audit, not complete database recovery or a validated classifier.","No raw records or identifiers in artifact."]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n");print("READER_STAGE",R["status"],flush=True)
def need(ok,msg):
    if not ok:raise ValueError(msg)
def normalize(v):
    v=str(v or "").strip()
    if re.fullmatch(r"\{?[0-9a-fA-F]{8}(?:-[0-9a-fA-F]{4}){3}-[0-9a-fA-F]{12}\}?",v):return v.strip("{}").lower()
    return v
def canon(v):return normalize(v).casefold()
def digest(row):
    return hashlib.sha256(json.dumps(row,ensure_ascii=False,separators=(",",":")).encode()).digest()
def csvrows(p,t,fields):
    q=subprocess.Popen(["mdb-export","-b","strip",str(p),t],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,encoding="utf8",errors="strict")
    try:
        it=csv.DictReader(q.stdout);need(set(fields)<=set(it.fieldnames or []),"CSV schema")
        for row in it:
            need(None not in row and all(row[k] is not None for k in fields),"CSV row")
            yield tuple(normalize(row[k]) for k in fields)
        need(q.wait()==0,"mdb-export exit")
    finally:
        if q.poll() is None:q.kill();q.wait()
def jrows(t,fields):
    with (TMP/(t+".b64.tsv")).open(encoding="utf8") as f:
        for line in f:
            row=line.rstrip("\r\n").split("\t");need(len(row)==len(fields),"Java schema")
            yield tuple(normalize(base64.b64decode(x,validate=True).decode("utf8")) for x in row)
def labelmap(rows):
    aliases=C.defaultdict(set)
    for i,c,s in rows:
        n=canon(s)
        if not re.fullmatch(r"[a-z]+ [a-z-]+",n):n=None
        for k in {canon(i),canon(c),canon(s)}-{""}:aliases[k].add(n)
    return {k:next(iter(v)) for k,v in aliases.items() if len(v)==1 and None not in v}
FLAGS={"noise","noid","no id","unknown","unkn","unidentified","unclassified","none","na","n/a"}
def safe_label(x,m):
    k=canon(x)
    if not k:return ("empty","empty")
    if k in m:return ("matched_binomial",m[k])
    if k in FLAGS:return ("explicit_flag",k)
    if re.fullmatch(r"[a-z]{4}",k):return ("unmapped_four_letter",k.upper())
    if re.fullmatch(r"[a-z]{4}(?:[,;/ +_-]+[a-z]{4})+",k):return ("unmapped_compound_codes",str(len(re.findall(r"[a-z]{4}",k)))+" codes")
    if re.fullmatch(r"[0-9]+",k):return ("unmapped_numeric","length_"+str(len(k)))
    if re.fullmatch(r"[a-z]+ [a-z-]+",k):return ("unmapped_binomial_like","not exported")
    return ("other_unmapped","length_"+str(len(k)))
def audit(p):
    t="tluSpecies";fields=["ID","Code","ScientificName"]
    l=list(csvrows(p,t,fields));j=list(jrows(t,fields));m=labelmap(l);m2=labelmap(j)
    R["lookup"]={"csv_rows":len(l),"java_rows":len(j),"selected_multiset_equal":C.Counter(l)==C.Counter(j),"alias_mapping_equal":m==m2,"mapped_aliases":len(m)}
    need(m==m2,"lookup disagreement")
    t="tblDeploymentDetection1";fields=["ID","DeploymentID","AutoID","ManualIDSpp1","ManualIDSpp2"]
    records={};report={};catalog=int(subprocess.check_output(["mdb-count",str(p),t]).decode().strip())
    R["stationary"]={"mdb_count":catalog,"readers":report}
    for engine,it in [("mdb_csv",csvrows(p,t,fields)),("jackcess",jrows(t,fields))]:
        R["status"]="AUDIT_"+engine;save()
        info=C.Counter();labels={x:C.Counter() for x in fields[2:]};seen=set()
        for row in it:
            info["rows"]+=1
            id=row[0]
            if not id:info["missing_pk"]+=1
            if id in seen:info["duplicate_pk"]+=1
            seen.add(id)
            h=digest(row[1:])
            if engine=="mdb_csv":
                records[id]=h
            elif id not in records:info["reader_only_ids"]+=1
            elif records.pop(id)==h:info["shared_exact_selected_fields"]+=1
            else:info["shared_different_selected_fields"]+=1
            for k,x in zip(fields[2:],row[2:]):labels[k][safe_label(x,m)]+=1
        report[engine]={"counts":dict(info),"unique_ids":len(seen),"labels":{k:[{"category":a,"label":b,"rows":n} for (a,b),n in sorted(x.items())] for k,x in labels.items()}}
        for k,z in labels.items():need(sum(z.values())==info["rows"],"label count")
        save()
    R["stationary"]["mdb_only_ids"]=len(records)
    a=report["mdb_csv"]["counts"];b=report["jackcess"]["counts"]
    R["stationary"]["same_rows_and_selected_fields"]=bool(not len(records) and not b.get("reader_only_ids") and not b.get("shared_different_selected_fields") and not a.get("duplicate_pk") and not b.get("duplicate_pk") and not a.get("missing_pk") and not b.get("missing_pk") and a["rows"]==b["rows"]==b.get("shared_exact_selected_fields"))
    R["status"]="COMPLETE_DIAGNOSTIC";save()
def main():
    p=TMP/"midn.accdb"
    try:
        R["status"]="DOWNLOAD";save()
        h=hashlib.sha256();n=0;s=R["source"]
        with requests.get(s["url"],stream=True,timeout=(15,90),headers={"Accept-Encoding":"identity","User-Agent":"batter-public-research/1.0"}) as q:
            s["http"]=q.status_code;q.raise_for_status();need(int(q.headers.get("Content-Length",0))==s["expected_bytes"],"declared size")
            with p.open("wb") as f:
                for b in q.iter_content(4*1024**2):
                    n+=len(b);need(n<=s["expected_bytes"],"byte cap");h.update(b);f.write(b)
        need(n==s["expected_bytes"] and h.hexdigest()==s["expected_sha256"],"source hash")
        s.update(bytes=n,sha256=h.hexdigest())
        R["status"]="INDEPENDENT_READ";save()
        subprocess.run(["java","-Xmx5g","-cp","reader_classes:reader_lib/*","IndependentReader",str(p),str(TMP)],check=True)
        audit(p)
    finally:
        p.unlink(missing_ok=True)
        for q in TMP.glob("*.b64.tsv"):q.unlink()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(status="STOP",error_type=type(e).__name__,validation=str(e)[:120] if isinstance(e,ValueError) else None);save();raise
