#!/usr/bin/env python3
"""V53A metadata/source discovery only; no ecological response analysis."""
import concurrent.futures as cf
import json
import time
from pathlib import Path
import requests

BASE = "https://api.gbif.org/v1"
OUT = Path("macro_fd_v53a_result.json")
SEED = "ee4df7bb-706e-4ea3-9fdb-ce2ac20ee6f9"
TERMS = ("Chiroptera", "bat", "bats", "bat monitoring")
WINDOWS = ("2010,2025", "2019,2025")
result = {"stage": "V53A", "status": "IN_PROGRESS",
          "scope": "Live GBIF API discovery; no biological effect, no exhaustive census.",
          "windows": list(WINDOWS), "dataset_search": [], "occurrence_facets": [],
          "registry_errors": [], "count_errors": [], "event_sources": []}

def save():
    OUT.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")

def get(path, params=None):
    # Retry transient server/rate-limit responses only, never access denials.
    for attempt in range(3):
        try:
            r = requests.get(BASE + path, params=params, timeout=(10,30),
                             headers={"User-Agent": "batter-V53A-research-source-audit/1.0"})
            if r.status_code in (429,500,502,503,504) and attempt < 2:
                time.sleep(2**attempt)
                continue
            r.raise_for_status()
            return r.json()
        except (requests.Timeout, requests.ConnectionError):
            if attempt == 2:
                raise
            time.sleep(2**attempt)

def facet(j, name):
    for f in j.get("facets", []):
        if str(f.get("field", "")).replace("_","").lower() == name.replace("_","").lower():
            return f.get("counts", [])
    return []

def err(e):
    return str(e)[:250]

def registry(key):
    try:
        j = get("/dataset/"+key)
        return key, j, None
    except Exception as e:
        return key, None, err(e)

def counts(item):
    key, meta = item
    row = {"key": key, "title": meta.get("title"), "type": meta.get("type"),
           "doi": meta.get("doi"), "license": meta.get("license"),
           "version": meta.get("version"), "modified": meta.get("modified"),
           "description_excerpt": str(meta.get("description") or "")[:800],
           "endpoints": [{"type": x.get("type"), "url": x.get("url")}
                         for x in meta.get("endpoints", [])
                         if x.get("type") == "DWC_ARCHIVE"],
           "count_by_window": {}, "errors": []}
    for w in WINDOWS:
        p = {"taxonKey": taxon, "datasetKey": key, "year": w, "limit": 0}
        if w == WINDOWS[1]:
            p.update({"facet": ["speciesKey","country"], "facetLimit": 100})
        try:
            j = get("/occurrence/search", p)
            row["count_by_window"][w] = int(j["count"])
            if w == WINDOWS[1]:
                row["recent_species_facets"] = facet(j, "speciesKey")
                row["recent_country_facets"] = facet(j, "country")
        except Exception as e:
            row["errors"].append({"window": w, "error": err(e)})
    return row

try:
    m = get("/species/match", {"name":"Chiroptera", "rank":"ORDER"})
    assert m.get("rank") == "ORDER" and m.get("matchType") == "EXACT" and m.get("order") == "Chiroptera", m
    taxon = int(m["usageKey"])
    result["taxon_match"] = m
    keys = {SEED}
    known = {}
    for w in WINDOWS:
        try:
            j = get("/occurrence/search", {"taxonKey":taxon, "year":w, "limit":0,
                     "facet":"datasetKey","facetLimit":200})
            f = facet(j, "datasetKey")
            result["occurrence_facets"].append({"window":w, "total":j.get("count"),
                "returned":len(f), "possible_truncation":len(f)>=200, "counts":f})
            keys.update(x["name"] for x in f if x.get("name"))
        except Exception as e:
            result["occurrence_facets"].append({"window":w,"error":err(e)})
    for q in TERMS:
        try:
            for page in range(3):
                j=get("/dataset/search", {"type":"SAMPLING_EVENT","q":q,"limit":100,"offset":page*100})
                rows=j.get("results",[])
                for x in rows:
                    if x.get("key"):
                        keys.add(x["key"])
                        # Search hits do not guarantee archive endpoint or current type.
                result["dataset_search"].append({"query":q,"page":page,"total":j.get("count"),
                     "returned":len(rows),"endOfRecords":j.get("endOfRecords"),
                     "keys":[x["key"] for x in rows if x.get("key")]})
                if j.get("endOfRecords") or not rows:
                    break
        except Exception as e:
            result["dataset_search"].append({"query":q,"error":err(e)})
    result["candidate_keys"] = len(keys)
    save()
    by_type = {}
    with cf.ThreadPoolExecutor(max_workers=8) as ex:
        for key, j, e in ex.map(registry, sorted(keys)):
            if e:
                result["registry_errors"].append({"key":key,"error":e})
            else:
                t = j.get("type","UNKNOWN")
                by_type[t] = by_type.get(t,0)+1
                if t=="SAMPLING_EVENT":
                    known[key]=j
    result["registry_types"]=by_type
    result["verified_event_registry_keys"]=len(known)
    save()
    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        for row in ex.map(counts, sorted(known.items())):
            result["event_sources"].append(row)
            if row["errors"]:
                result["count_errors"].append({"key":row["key"],"errors":row["errors"]})
    def rank(row):
        c=row["count_by_window"]
        return (-c.get(WINDOWS[1],-1),-c.get(WINDOWS[0],-1),row["key"])
    result["event_sources"].sort(key=rank)
    recent=[r for r in result["event_sources"] if r["count_by_window"].get(WINDOWS[1],0)>0]
    historical=[r for r in result["event_sources"] if r["count_by_window"].get(WINDOWS[0],0)>0]
    priority=[r for r in recent if r["count_by_window"].get(WINDOWS[1],0)>=500][:6]
    result["recent_nonzero_event_sources"]=len(recent)
    result["historical_nonzero_event_sources"]=len(historical)
    result["priority_keys"]=[r["key"] for r in priority]
    result["positive_control_registry_verified"]=SEED in known
    result["status"]="DISCOVERY_COMPLETE" if not result["registry_errors"] and not result["count_errors"] and all("error" not in x for x in result["dataset_search"]+result["occurrence_facets"]) else "DISCOVERY_PARTIAL"
except Exception as e:
    result["status"]="SOURCE_DISCOVERY_STOP"
    result["error"]=err(e)
    raise
finally:
    save()
