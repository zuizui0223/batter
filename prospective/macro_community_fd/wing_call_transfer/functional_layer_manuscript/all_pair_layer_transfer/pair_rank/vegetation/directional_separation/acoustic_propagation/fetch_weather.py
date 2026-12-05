"""ACP1 raw reanalysis intake. Candidate month windows, NOT sampled nights.
No acoustic or ecological fitting. Network opt-in via --fetch.
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen

BASE = Path(__file__).resolve().parent
API = "https://archive-api.open-meteo.com/v1/archive"
MODELS = {
    "era5_land": ["temperature_2m", "relative_humidity_2m", "surface_pressure"],
    "era5": ["precipitation", "wind_speed_10m"],
}
UNITS = {"temperature_2m": "°C", "relative_humidity_2m": "%",
         "surface_pressure": "hPa", "precipitation": "mm", "wind_speed_10m": "m/s"}

def make_plan(registry):
    jobs = []
    for rec in registry["records"]:
        for first, last in rec["periods"]:
            start = dt.date.fromisoformat(first) - dt.timedelta(days=1)
            end = dt.date.fromisoformat(last) + dt.timedelta(days=2)
            for model, fields in MODELS.items():
                q = dict(latitude=rec["lat"], longitude=rec["lon"],
                         start_date=start.isoformat(), end_date=end.isoformat(),
                         models=model, hourly=",".join(fields), timezone="GMT",
                         temperature_unit="celsius", wind_speed_unit="ms",
                         precipitation_unit="mm", elevation="nan")
                if model == "era5_land":
                    q["daily"] = "sunset"
                jobs.append(dict(site=rec["site"], first=first, last=last,
                                 model=model, fields=fields, start_date=q["start_date"],
                                 end_date=q["end_date"],
                                 url=API+"?"+urlencode(q),
                                 key=f'{rec["site"]}_{first}_{last}_{model}'))
    assert len({j["key"] for j in jobs}) == len(jobs)
    return jobs

def validate(raw, job):
    d = json.loads(raw)
    if d.get("error"):
        raise ValueError(d.get("reason", "API error"))
    h = d["hourly"]
    units = d["hourly_units"]
    expected = dt.datetime.fromisoformat(job["start_date"])
    n = (dt.date.fromisoformat(job["end_date"])-expected.date()).days*24+24
    times = [dt.datetime.fromisoformat(t) for t in h["time"]]
    assert d["utc_offset_seconds"] == 0
    assert len(times) == n
    assert all(t == expected+dt.timedelta(hours=i) for i,t in enumerate(times))
    for field in job["fields"]:
        assert units[field] == UNITS[field], (field, units[field])
        assert len(h[field]) == n
    valid = sum(all(h[f][i] is not None for f in job["fields"]) for i in range(n))
    if job["model"] == "era5_land":
        assert len(d["daily"]["sunset"]) == n//24
    return dict(hours=n, valid_hours=valid, valid_fraction=valid/n,
                grid_latitude=d.get("latitude"), grid_longitude=d.get("longitude"),
                elevation=d.get("elevation"), sha256=hashlib.sha256(raw).hexdigest())

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--output", type=Path, default=BASE/"weather_raw")
    args=p.parse_args()
    registry=json.loads((BASE/"ACP1_SURVEY_INTAKE.json").read_text())
    jobs=make_plan(registry)
    assert len(jobs)==24, len(jobs)
    assert len({j["site"] for j in jobs})==10
    assert all(j["site"]!="Paracou" for j in jobs)
    args.output.mkdir(parents=True, exist_ok=True)
    manifest=args.output/"manifest.json"
    def save():
        manifest.write_text(json.dumps(jobs, indent=2)+"\n")
    save()
    print(f"{len(jobs)} requests across 10 forests; fetch={args.fetch}")
    if not args.fetch:
        return
    failed=0
    for j in jobs:
        path=args.output/(j["key"]+".json")
        try:
            if path.exists():
                raw=path.read_bytes()
            else:
                req=Request(j["url"],headers={"User-Agent":"batter-ACP1-research"})
                with urlopen(req, timeout=60) as r:
                    raw=r.read()
                info=validate(raw,j)
                path.write_bytes(raw)
                time.sleep(1)
            j.update(validate(raw,j))
            j["status"]="validated_raw" if j["valid_fraction"]>=.90 else "low_raw_coverage"
            failed+=j["status"]!="validated_raw"
        except Exception as e:
            j["status"]="failed"
            j["error"]=str(e)
            failed+=1
        save()
        print(j["key"],j["status"],flush=True)
    # Raw all-hour coverage is not the candidate-night coverage gate.
    if failed:
        raise SystemExit(f"{failed} raw requests failed validation")

if __name__=="__main__":
    main()
