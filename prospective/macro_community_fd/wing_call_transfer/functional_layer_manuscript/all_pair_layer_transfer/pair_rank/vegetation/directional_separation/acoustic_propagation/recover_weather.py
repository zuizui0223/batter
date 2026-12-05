"""ACP1 intake recovery only; no capture-response fitting.
Preserve original ERA5-Land responses, diagnose missing pressure.
Retrieve *all* required variables from ERA5 as the prespecified separate sensitivity.
A single ERA5-Land probe tests whether default elevation changes pressure availability.
"""
import datetime as dt
import hashlib
import json
import math
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlencode
import time
import argparse
from fetch_weather import validate, make_plan, API

BASE = Path(__file__).resolve().parent
FIELDS = ["temperature_2m", "relative_humidity_2m", "surface_pressure", "precipitation", "wind_speed_10m"]

def download(url, retries=2):
    last = None
    for i in range(retries):
        try:
            with urlopen(Request(url,headers={"User-Agent":"batter-ACP1-research"}),timeout=35) as response:
                return response.read()
        except Exception as e:
            last=e
            if i+1<retries:
                time.sleep(3)
    raise last

def diagnostics(raw, fields):
    d=json.loads(raw); h=d["hourly"]
    n=len(h["time"])
    return {f: {"n":n, "valid":sum(isinstance(v,(int,float)) and math.isfinite(v) for v in h[f])} for f in fields}

def run_job(job,out):
    job=dict(job)
    try:
        raw=download(job["url"])
        info=validate(raw,job)
        (out/(job["key"]+".json")).write_bytes(raw)
        job.update(info)
        job["variables"]=diagnostics(raw,job["fields"])
        job["status"]="validated_raw" if info["valid_fraction"]>=.90 else "low_raw_coverage"
    except Exception as e:
        job["status"]="failed"; job["error"]=str(e)
    print(json.dumps({k:job.get(k) for k in ("key","status","valid_fraction","variables","error")}),flush=True)
    return job

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args(); out=args.out
    out.mkdir(parents=True,exist_ok=True)
    registry=json.loads((BASE/"ACP1_SURVEY_INTAKE.json").read_text())
    jobs=[]
    bysite={r["site"]:r for r in registry["records"]}
    for original in make_plan(registry):
        if original["model"]!="era5":
            continue
        r=bysite[original["site"]]
        q=dict(latitude=r["lat"],longitude=r["lon"],start_date=original["start_date"],end_date=original["end_date"],models="era5",
               hourly=",".join(FIELDS),daily="sunset",timezone="GMT",temperature_unit="celsius",wind_speed_unit="ms",precipitation_unit="mm",elevation="nan")
        jobs.append(dict(original,fields=FIELDS,url=API+"?"+urlencode(q),key=original["key"]+"_full"))
    assert len(jobs)==12
    # Small controlled request, not a new sampling date or a substitution for the study period.
    r=bysite["Amana"]; probes=[]
    for model in ["era5_land","era5"]:
        for elevation in ["nan","default"]:
            q=dict(latitude=r["lat"],longitude=r["lon"],start_date="2007-04-01",end_date="2007-04-02",models=model,
                   hourly="temperature_2m,relative_humidity_2m,surface_pressure",daily="sunset",timezone="GMT")
            if elevation=="nan":
                q["elevation"]="nan"
            probes.append(dict(site="Amana",model=model,fields=FIELDS[:3],start_date=q["start_date"],end_date=q["end_date"],
                key=f"probe_{model}_{elevation}",url=API+"?"+urlencode(q)))
    with ThreadPoolExecutor(max_workers=2) as pool:
        results=list(pool.map(lambda j:run_job(j,out),probes))
    (out/"probes.json").write_text(json.dumps(results,indent=2)+"\n")
    with ThreadPoolExecutor(max_workers=3) as pool:
        result=list(pool.map(lambda j:run_job(j,out),jobs))
    (out/"manifest.json").write_text(json.dumps(result,indent=2)+"\n")
    eligible=[]
    for r in registry["records"]:
        g=[j for j in result if j["site"]==r["site"]]
        if g and all(j["status"]=="validated_raw" for j in g):
            eligible.append(r["site"])
    summary={"status":"ERA5_SENSITIVITY_ONLY","complete_forests_raw":eligible,"n_complete_forests_raw":len(eligible),
        "n_requests_valid":sum(j["status"]=="validated_raw" for j in result),"n_requests":len(result),
        "primary_era5_land":"blocked pending valid surface pressure; no pressure imputation",
        "candidate_night_window_gate":"not yet evaluated","ecological_fit":"not run"}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)
if __name__=="__main__":
    main()
