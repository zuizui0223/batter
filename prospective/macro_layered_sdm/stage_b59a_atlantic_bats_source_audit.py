#!/usr/bin/env python3
"""Reproduce B59A metadata-only census; no guild/environment effect scoring."""
import csv, hashlib, io, json, urllib.request
from collections import defaultdict
from pathlib import Path

REF = "136aa78f49e14a4160b40b4456f21b7677c625c4"
ROOT = f"https://raw.githubusercontent.com/LEEClab/Atlantic_series/{REF}/ATLANTIC_BATS/DATASET/2018_02_d21/"
BLOBS = {
    "Study_site": "b16f12a538ba92b8455905ab16a7a72f3f19a528",
    "Reference": "cee57b2287a1aabe8241f0c671de5ea76bd88524",
    "Capture": "ef1af2d4f2a3ead54bdef403c05eca6bd5fdb6b8",
}
def source(key):
    with urllib.request.urlopen(ROOT + f"ATLANTIC_BATS_{key}.csv", timeout=60) as r:
        b = r.read()
    sha = hashlib.sha1(f"blob {len(b)}\0".encode() + b).hexdigest()
    if sha != BLOBS[key]:
        raise ValueError(f"Source blob mismatch {key}: {sha}")
    # Preserve source bytes; try UTF-8 first, then ISO-8859-1 without lossy substitution.
    try:
        s = b.decode("utf-8-sig")
    except UnicodeDecodeError:
        s = b.decode("latin-1")
    rows = list(csv.reader(io.StringIO(s)))
    if key == "Capture":
        if any(len(x) != 1 for x in rows):
            raise ValueError("Unexpected double CSV schema")
        rows = [next(csv.reader([x[0]])) for x in rows]
    return rows

def positive(x):
    try:
        return float(x) > 0
    except (TypeError, ValueError):
        return False

def known_year(x):
    try:
        return int(x) > 1900
    except (TypeError, ValueError):
        return False

def main():
    S, R, C = (source(k) for k in ("Study_site","Reference","Capture"))
    assert S[0][0] == R[0][0] == C[0][0] == "ID"
    sites = {x[0]: dict(zip(S[0],x)) for x in S[1:]}
    refs = {x[0]: dict(zip(R[0],x)) for x in R[1:]}
    assert len(sites) == len(S)-1 and len(refs) == len(R)-1
    grouped = defaultdict(list)
    for row in C[1:]:
        assert len(row) == len(C[0]) == 20
        d = dict(zip(C[0],row))
        assert d["ID"] in sites and d["ID"] in refs
        grouped[d["ID"]].append(d)
    def values(i,k):
        return {r[k] for r in grouped[i]}
    def summarize(ids):
        return {"sites":len(ids),
                "references":len({refs[i]["References"] for i in ids}),
                "countries":sorted({sites[i]["Country"] for i in ids}),
                "start":min(int(x) for i in ids for x in values(i,"Year_start") if known_year(x)),
                "finish":max(int(x) for i in ids for x in values(i,"Year_finish") if known_year(x))}
    ids = list(grouped)
    out = {"all":summarize(ids)}
    for name,predicate in [
        ("precise",lambda i:sites[i]["Precision"]=="Precise"),
        ("precise_mist_net_only",lambda i:values(i,"Method")=={"mist nets"}),
        ("precise_understory_mist_net_only",lambda i:values(i,"Strata_sampling")=={"U"}),
        ("precise_understory_all_community",lambda i:values(i,"Community")=={"all"}),
        ("positive_single_effort",lambda i:len(values(i,"effort_straube_bianconi"))==1 and all(positive(x) for x in values(i,"effort_straube_bianconi"))),
        ("known_dates",lambda i:all(known_year(x) for k in ("Year_start","Year_finish") for x in values(i,k))),
    ]:
        ids = [i for i in ids if predicate(i)]
        out[name] = summarize(ids)
    original = json.loads(Path(__file__).with_name("STAGE_B59A_ATLANTIC_BATS_SOURCE_AUDIT.json").read_text())
    for key,val in out.items():
        expected = original["filters"][key].copy()
        expected["countries"] = sorted(expected["countries"])
        assert val == expected, (key,val,expected)
    assert set(ids) == set(original["eligible_historical_ids"])
    assert len(C)-1 == original["rows"]
    assert sum(float(r["Capture_number"]) for rows in grouped.values() for r in rows if positive(r["Capture_number"])) == original["capture_total"]
    print(json.dumps({"filters":out,"eligible_historical_ids":ids,"replay":"PASS"},indent=2))

if __name__ == "__main__":
    main()
