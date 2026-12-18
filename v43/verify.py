"""Reconstruct all primary contrasts directly from source rows, independent of design matrices."""
import csv
from collections import defaultdict
from itertools import product
from math import isclose
from pathlib import Path
from statistics import mean

BASE=Path(__file__).resolve().parent
def read(name):
    with (BASE/name).open(newline="", encoding="utf8") as file:
        return list(csv.DictReader(file))

def same(a,b):
    assert isclose(float(a),float(b),abs_tol=1e-8), (a,b)

obs=defaultdict(dict)
for r in read("../v42/data/capture.csv"):
    if r["use"]!="True":
        continue
    u,l,ratio=map(float,[r["U"],r["L"],r["r"]])
    obs[r["sp"],r["forest"]][r["panel"]]=100*u/(u+l*ratio)
eligible_forests={f for _,f in obs}
found={(r["taxon_key"],r["landscape_id"]) for r in read("../v42/data/pair_decisions_v09.csv")
       if r["method"]=="capture" and r["landscape_id"] in eligible_forests and float(r["count_total"])>0}
record={}
for r in read("results/comparisons.csv"):
    key=tuple(r[k] for k in ["focal","partner","joint","control"])
    assert key not in record
    record[key]=r

def paired(s,t,f):
    common=obs[s,f].keys() & obs[t,f].keys()
    return mean(obs[s,f][p] for p in sorted(common))

by_genus=defaultdict(list)
all_keys=set()
for r in read("results/eligibility.csv"):
    if r["legacy"]=="True" or int(r["both"])<2:
        continue
    joint=set(r["joint"].split("|"))
    sides=[]
    for side,other in [("a","b"),("b","a")]:
        s,t=r[side],r[other]
        if not r["controls_"+side]:
            continue
        controls=r["controls_"+side].split("|")
        assert joint.isdisjoint(controls)
        deltas=[]
        for f,c in product(sorted(joint),controls):
            assert (t,c) not in found and (s,c) in found
            row=record[s,t,f,c]
            donors=sorted(joint-{f})
            assert set(donors)==set(row["donors"].split("|")) and f not in donors and c not in donors
            gap=mean(paired(s,t,h)-paired(t,s,h) for h in donors)
            case=paired(s,t,f)
            control=mean(obs[s,c].values())
            delta=(case-control)*((gap>1e-10)-(gap< -1e-10))
            for val,key in [(gap,"reference_gap"),(case,"y_joint"),(control,"y_control"),(delta,"away_pp")]:
                same(val,row[key])
            all_keys.add((s,t,f,c))
            deltas.append(delta)
        sides.append(mean(deltas))
    if sides:
        by_genus[r["genus"]].append(mean(sides))
assert set(record)==all_keys and len(record)==253
assert len(by_genus)==7 and sum(map(len,by_genus.values()))==13
primary=mean(mean(values) for values in by_genus.values())
same(primary,-8.47710319169)
same(primary,read("results/sensitivity.csv")[0]["away_pp"])
same(primary,sum(float(r["weight"])*(float(r["product_pp"])+float(r["covariance_pp"]))
                 for r in read("results/sides.csv")))
flow={(r["group"],r["filter"]):r for r in read("results/flow.csv")}
for label,expected in [("wings",[7,4,3,2]),("all",[14,10,6,5])]:
    assert [int(flow[label,m]["reciprocal"]) for m in ("threshold","binary","main","cautious")]==expected
    assert int(flow[label,"binary"]["reciprocal_replicated"])==0
for r in read("results/reference.csv"):
    assert int(r["B"])==19999
    assert float(r["q025"])<float(r["q975"])
p=read("results/predict_audit.csv")[0]
assert int(p["rows"])==105 and int(p["unique_focal_forest"])==57
same(p["mae_base"],24.9677647163)
same(p["mae_cond"],31.2060965016)
print("PASS: eligibility cascade, 253 directed contrasts, forest exclusions, components and prediction errors")
