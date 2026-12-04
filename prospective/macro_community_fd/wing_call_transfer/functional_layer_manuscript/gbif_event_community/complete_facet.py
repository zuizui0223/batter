#!/usr/bin/env python3
"""Complete bounded occurrence-facet paging and registry cross-reference; audit unseen sources only."""
import argparse,io,json,zipfile,concurrent.futures as cf
from pathlib import Path
from collections import Counter
import event_admission as a

PRIOR="28cedd51f75ee47bc0cf228f9cf127767c5c69a0d9b8dccd8d0302e6147e6606"
def old_read(path):
    b=path.read_bytes();a.need(a.sha(b)==PRIOR,"prior archive hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        a.need(z.testzip() is None,"prior CRC")
        v=z.read("admission.json");a.need(a.sha(v)=="df5d07efea2ce2796bf7ec51cb498c88aab094815454e2aa7a0fb032abc6faa4","prior result hash")
        return json.loads(v)
def facets(out):
    s=a.session();p={"taxonKey":734,"eventDate":f"{a.START},{a.END}","limit":0,"facet":"datasetKey","facetLimit":1000}
    counts={};pages=[];total=None;off=0
    for _ in range(20):
        j=a.get(s,"occurrence/search",{**p,"facetOffset":off})
        n=int(j["count"])
        if total is None:total=n
        a.need(n==total,"occurrence count changed during paging")
        rows=next(x["counts"] for x in j["facets"] if x["field"].replace("_","").lower()=="datasetkey")
        for r in rows:
            k=r["name"];a.need(k not in counts,"duplicate facet key / ignored offset")
            counts[k]=int(r["count"])
        pages.append({"offset":off,"keys":len(rows),"row_sum":sum(int(x["count"]) for x in rows)})
        off+=len(rows)
        if sum(counts.values())==total:break
        if not rows or len(rows)<1000:break
    complete=sum(counts.values())==total
    return counts,{"count":total,"pages":pages,"keys":len(counts),"sum":sum(counts.values()),"complete":complete}
def registry():
    p={"type":"SAMPLING_EVENT","limit":1000,"offset":0}
    j=a.get(a.session(),"dataset/search",p);n=int(j["count"]);rows=j["results"];size=len(rows)
    a.need(0<size<=1000 and n<=20000,"registry page budget")
    def page(off):
        z=a.get(a.session(),"dataset/search",{**p,"limit":size,"offset":off})
        a.need(z["count"]==n,"registry total changed")
        return z["results"]
    with cf.ThreadPoolExecutor(max_workers=3) as pool:
        for page_rows in pool.map(page,range(size,n,size)):rows+=page_rows
    keys={r["key"]:r for r in rows}
    complete=len(rows)==len(keys)==n and all(r.get("type")=="SAMPLING_EVENT" for r in rows)
    return keys,{"count":n,"rows":len(rows),"unique_keys":len(keys),"complete":complete,"page_size":size}
def get_meta(row,k,n):
    try:
        z=a.session();d=a.get(z,"dataset/"+k)
        ep=d.get("endpoints") or a.get(z,"dataset/"+k+"/endpoint")
        if isinstance(ep,dict):ep=ep.get("results",[])
        urls=sorted({x["url"] for x in ep if x.get("type")=="DWC_ARCHIVE" and x.get("url")})
        c=d.get("citation")
        return {"key":k,"title":d.get("title"),"doi":d.get("doi"),"publisher_key":d.get("publishingOrganizationKey"),
                "license":d.get("license"),"type":d.get("type"),"modified":d.get("modified"),"indexed_bats_in_period":n,
                "citation":c.get("text") if isinstance(c,dict) else c,"archive_urls":urls,"description":str(d.get("description",""))[:4000],
                "sampling_description":str(d.get("samplingDescription",{}))[:4000],"project":str(d.get("project",{}))[:1500],"status":"CANDIDATE"}
    except Exception as e:return {"key":k,"title":row.get("title"),"indexed_bats_in_period":n,"status":"REGISTRY_OR_COUNT_STOP","error_type":type(e).__name__}
def main():
    p=argparse.ArgumentParser();p.add_argument("--stage",choices=["discover","audit"],required=True)
    for k in ["prior","metadata","environment","out"]:p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args();out=args.out;out.mkdir(exist_ok=True,parents=True)
    prior=old_read(args.prior);oldkeys={r["key"] for r in prior["rows"]};a.need(len(oldkeys)==35,"prior roster")
    if args.stage=="discover":
        report={"status":"START"}
        try:
            c,fr=facets(out);report["facet"]=fr;a.write(report,out/"completion_discovery.json")
            if not fr["complete"]:
                report["status"]="FACET_SUPPORT_STOP";a.write(report,out/"completion_discovery.json");print("COMPLETE_FACET_RESULT "+json.dumps(report),flush=True);return
            r,rr=registry();report["registry"]=rr
            a.need(rr["complete"],"registry incomplete")
            match=sorted(set(r)&set(c));new=sorted(set(match)-oldkeys)
            report.update(status="DISCOVERY_COMPLETE",confirmed_event_keys=len(match),confirmed_event_index_rows=sum(c[k] for k in match),
                          previous_overlap_keys=len(set(match)&oldkeys),new_confirmed_keys=len(new),
                          previous_not_in_complete_intersection=sorted(oldkeys-set(match)),new_rows=[])
            # Metadata acquisition bounded to the remaining original 60-source budget.
            if len(new)+len(oldkeys)>60:report["status"]="CANDIDATE_BUDGET_STOP"
            else:
                with cf.ThreadPoolExecutor(max_workers=3) as pool:
                    report["new_rows"]=list(pool.map(lambda k:get_meta(r[k],k,c[k]),new))
            a.write(report,out/"completion_discovery.json")
            print("COMPLETE_FACET_RESULT "+json.dumps({k:v for k,v in report.items() if k!="new_rows"}),flush=True)
        except Exception as e:
            report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
            if isinstance(e,ValueError):report["reason"]=str(e)[:160]
            a.write(report,out/"completion_discovery.json");print("COMPLETE_FACET_RESULT "+json.dumps(report),flush=True)
    else:
        r=json.loads((out/"completion_discovery.json").read_text());result={"status":r["status"],"new_rows":[]}
        if r["status"]=="DISCOVERY_COMPLETE":
            refs=a.source_meta(args);rows=[]
            for z in r["new_rows"]:
                if z["status"]!="CANDIDATE":rows.append(z);continue
                v=a.audit_one(z,refs);rows.append(v)
                a.write({"status":"PARTIAL","new_rows":rows},out/"completion_audit.json")
            result={"status":"AUDIT_COMPLETE","new_rows":rows,"new_status_counts":dict(Counter(v["status"] for v in rows)),
                    "cumulative_status_counts":dict(Counter(v["status"] for v in prior["rows"]+rows)),
                    "new_native_candidates":[v["key"] for v in rows if v.get("native_candidate_strata",0)>0],
                    "new_coarse_candidates":[v["key"] for v in rows if v.get("coarse_candidate_strata",0)>0]}
        a.write(result,out/"completion_audit.json");print("COMPLETION_AUDIT_RESULT "+json.dumps({k:v for k,v in result.items() if k!="new_rows"}),flush=True)
if __name__=="__main__":main()
