"""Read exact historical result sources, without rerunning analyses.

This is file/content inventory and extracted evidence for manual review, not a
semantic assertion that any positive result is valid or included.
"""
import csv, collections, hashlib, json, pathlib, re, subprocess
from urllib.parse import unquote
p=pathlib.Path("prospective/canopy_reference_height/integrated_synthesis_20261206/broad_synthesis")
out=pathlib.Path("/tmp/batter-historical-readback")
out.mkdir(exist_ok=True)
rows=list(csv.DictReader((p/"HISTORICAL_STAGE_ROUTING.csv").open()))
assert len(rows)==207
targets=collections.defaultdict(list)
for r in rows:
    m=re.fullmatch(r"https://github.com/zuizui0223/batter/blob/([0-9a-f]{40})/(.+)",r["source"])
    assert m, r["source"]
    targets[m.group(1),unquote(m.group(2))].append(r)
assert len(targets)==204
def git(*args):
    return subprocess.check_output(["git",*args],stderr=subprocess.PIPE)
receipt=[]
brief=[]
for (ref,path), rs in targets.items():
    ids=[r["series"]+":"+r["stage"] for r in rs]
    record={"ref":ref,"path":path,"stages":ids}
    try:
        blob=git("rev-parse",ref+":"+path).decode().strip()
        raw=git("cat-file","blob",blob)
        sha=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
        assert sha==blob
        s=raw.decode("utf-8")
        record.update(status="READ",blob=blob,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
        if path.endswith(".json"):
            j=json.loads(s)
            record["format"]="json"
            record["top_keys"]=list(j) if isinstance(j,dict) else []
            # Scalar decision/support fields only: never interpret a generic PASS as biological evidence.
            found=[]
            def walk(x, prefix="",depth=0):
                if depth>4 or len(found)>=30:return
                if isinstance(x,dict):
                    for k,v in x.items():
                        q=prefix+"."+k if prefix else k
                        if isinstance(v,(str,bool,int,float)) and re.search(r"decision|conclusion|status|gate|pass|primary|claim",k,re.I):
                            found.append([q,str(v)[:220]])
                        elif isinstance(v,dict):walk(v,q,depth+1)
            walk(j)
            record["selected_decision_fields"]=found
            desc="; ".join(k+"="+v for k,v in found[:8])[:650]
        else:
            record["format"]="md"
            lines=s.splitlines()
            record["headings"]=[l for l in lines if l.startswith("#")][:40]
            cand=[]
            for i,l in enumerate(lines):
                if re.search(r"decision|conclusion|判定|結論|gate|screen|支持|不成立|肯定|pass|fail",l,re.I) and not re.search(r"sha256|artifact|receipt|reproduc|hash|workflow|audit",l,re.I):
                    cand.append({"line":i+1,"text":l[:850]})
            record["selected_decision_lines"]=cand[:10]+cand[-5:] if len(cand)>15 else cand
            desc=(" | ".join(x["text"] for x in cand[-3:]))[:650] or "No decision keyword excerpt; manual review required."
        brief.append({"ids":ids,"status":"READ","path":path,"blob":blob,"excerpt":desc})
    except Exception as e:
        record.update(status="ERROR",error=str(e)[:350])
        brief.append({"ids":ids,"status":"ERROR","path":path,"error":record["error"]})
    receipt.append(record)
(out/"source_readback.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2))
(out/"source_brief.json").write_text(json.dumps(brief,ensure_ascii=False,indent=2))
counts=collections.Counter(x["status"] for x in receipt)
summary={"stage_rows":len(rows),"unique_source_files":len(targets),"source_status":dict(counts),"covered_stage_rows":sum(len(x["stages"]) for x in receipt if x["status"]=="READ"),"scope":"exact Git object read and parse; not complete manual semantic review or refit"}
(out/"summary.json").write_text(json.dumps(summary,indent=2))
print("SOURCE_AUDIT_SUMMARY "+json.dumps(summary))
for b in brief:print("SOURCE_AUDIT_ROW "+json.dumps(b,ensure_ascii=False))
