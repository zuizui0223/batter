"""Read and independently aggregate the frozen V1 output. No refit."""
import csv,gzip,hashlib,io,json,math,sys,zipfile
from collections import defaultdict
from pathlib import Path
p=Path(sys.argv[1]); raw=p.read_bytes()
expected="343ebb8e2eb693555e98a4755f5a5294aae6c965c4d56f5943ab88ecae4b02fa"
assert hashlib.sha256(raw).hexdigest()==expected
def mean(a):return math.fsum(a)/len(a)
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    names={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    r=json.loads(z.read(names["receipt.json"]))
    assert r["status"]=="COMPLETE"
    audit={"source_run":46871445702,"artifact_sha256":expected,"source_replay_error":r["max_replay_error"],"primary_pass":r["primary_pass"],"analyses":{}}
    for tag, a in r["analyses"].items():
        rows=list(csv.DictReader(io.StringIO(gzip.decompress(z.read(names[tag+"_pairs.csv.gz"])).decode()))) if tag+"_pairs.csv.gz" in names else []
        counts=defaultdict(list); used=set()
        for x in rows:
            assert x["high"] not in used and x["low"] not in used
            used.update((x["high"],x["low"]))
            assert float(x["rms"])<=.35+1e-10
            assert float(x["max_std_diff"])<=.75+1e-10
            assert float(x["distance_km"])<=96+1e-10
            assert float(x["pavd_difference"])>=.05-1e-10
            counts[x["region"]].append(x)
        for region,s in a["support"].items():
            assert len(counts[region])==s["pairs"]
            assert len({x["block"] for x in counts[region]})==s["blocks"]
        out={k:a[k] for k in ["status","pass","support","admitted_regions"]}
        if a["status"]=="SCORED":
            endpoints=["WL_q10","WL_q50","WL_q90","WL_q100","WL_mean","WL_upper_spread","WL_mass_residual_q90","WL_mass_residual_upper_spread","AR_q90","mass_q90"]
            for key in endpoints:
                region_means=[]
                for region in a["admitted_regions"]:
                    b=defaultdict(list)
                    for x in counts[region]:b[x["block"]].append(float(x[key]))
                    v=mean([mean(x) for x in b.values()])
                    assert abs(v-a["regional_effects"][region][key])<1e-10
                    region_means.append(v)
                assert abs(mean(region_means)-a["effect"][key])<1e-10
            for k in ["effect","block_bootstrap_95","fraction_negative_regions"]:
                out[k]={j:a[k][j] for j in endpoints}
            out["regional_effects"]={k:{j:v[j] for j in ["WL_q90","WL_upper_spread","WL_q50"]} for k,v in a["regional_effects"].items()}
            out["matching"]={k:a[k] for k in ["median_richness","median_distance_km","median_rms","median_pavd_difference","positive_lower_pai_proxy_fraction"]}
        audit["analyses"][tag]=out
Path("wing_ceiling_audit").mkdir(exist_ok=True)
Path("wing_ceiling_audit/audit.json").write_text(json.dumps(audit,indent=2)+"\n")
print("AUDIT_JSON="+json.dumps(audit,separators=(",",":")),flush=True)
