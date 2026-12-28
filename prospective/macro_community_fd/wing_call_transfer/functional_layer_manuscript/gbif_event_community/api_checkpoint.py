#!/usr/bin/env python3
"""Small independently retrievable API-only checkpoint; no raw archive or inferred event support."""
import argparse,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import event_admission as a

def main(out):
    out.mkdir(exist_ok=True,parents=True)
    s=a.session()
    m=a.get(s,"species/match",{"name":"Chiroptera","rank":"ORDER"})
    a.need(m.get("rank")=="ORDER" and m.get("matchType")=="EXACT" and m.get("canonicalName","").lower()=="chiroptera","exact order")
    p={"taxonKey":m["usageKey"],"eventDate":f"{a.START},{a.END}","limit":0}
    f=a.get(s,"occurrence/search",{**p,"facet":"datasetKey","facetLimit":1000})
    v=next(z["counts"] for z in f["facets"] if z["field"].replace("_","").lower()=="datasetkey")
    def reg(term):
        try:
            j=a.get(a.session(),"dataset/search",{"type":"SAMPLING_EVENT","q":term,"limit":1})
            return {"term":term,"count":j["count"]}
        except Exception as e:return {"term":term,"error_type":type(e).__name__}
    def one(k):
        try:
            z=a.session();d=a.get(z,"dataset/"+k)
            n=a.get(z,"occurrence/search",{**p,"datasetKey":k})
            return {"key":k,"title":d.get("title"),"doi":d.get("doi"),"license":d.get("license"),"type":d.get("type"),"indexed_bat_occurrences_in_period":n["count"]}
        except Exception as e:return {"key":k,"error_type":type(e).__name__}
    with ThreadPoolExecutor(max_workers=3) as pool:
        counts=list(pool.map(reg,a.TERMS))
        sources=list(pool.map(one,a.EXPLICIT))
    registry=a.get(s,"dataset/search",{"type":"SAMPLING_EVENT","limit":1})
    o={"status":"API_CHECKPOINT_COMPLETE","period":[str(a.START),str(a.END)],"order_key":m["usageKey"],"indexed_bat_occurrences":f["count"],"facet_keys":len(v),
       "facet_count_sum":sum(x["count"] for x in v),"registry_event_datasets":registry["count"],"keyword_counts":counts,"explicit_sources":sources,
       "limit":"Indexed occurrence rows only, not independent events or admitted community surveys."}
    a.write(o,out/"result.json");print("EVENT_API_CHECKPOINT "+json.dumps(o,ensure_ascii=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);main(p.parse_args().out)
