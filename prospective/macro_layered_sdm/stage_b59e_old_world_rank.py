"""Exploratory two-forest cross-site rank check, using the pinned Git input.
Run from a clone with the source commit available:
  python prospective/macro_layered_sdm/stage_b59e_old_world_rank.py
No earlier model is refitted.
"""
import csv, io, itertools, json, math, subprocess, hashlib
SHA = "b792b9c4d3e28f3ba68c22305b9fb1af9ceb7580"
PATH = "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/field_inventory.csv"
GENERA = set("cynopterus eonycteris haplonycteris macroglossus ptenochirus pteropus desmalopex rousettus".split())
raw = subprocess.check_output(["git", "show", f"{SHA}:{PATH}"])
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"
rows = [r for r in csv.DictReader(io.StringIO(raw.decode())) if r["method"]=="capture" and r["tree_match"]=="True" and r["species"].split("_")[0] in GENERA]
assert len(rows)==14
assert set(r["forest"] for r in rows)=={"Makiling","Palanan"}
assert len(set(r["species"] for r in rows))==9
assert sum(int(r["records"]) for r in rows)==2494
out=[]
for cut in (0,5,10):
    for pc in (.25,.5,1):
        def values(site):
            return {r["species"]: math.log((float(r["high"])+pc)/(float(r["low"])+pc)/float(r["effort_ratio"])) for r in rows if r["forest"]==site and int(r["records"])>=cut}
        x,y=values("Makiling"),values("Palanan")
        species=sorted(x.keys()&y.keys())
        a,b=[x[s] for s in species],[y[s] for s in species]
        pairs=list(itertools.combinations(range(len(species)),2))
        assert all(a[i]!=a[j] and b[i]!=b[j] for i,j in pairs)
        score=lambda v: sum((a[i]-a[j])*(v[i]-v[j])>0 for i,j in pairs)
        obs=score(b)
        null=[score(v) for v in itertools.permutations(b)]
        out.append(dict(cut=cut,pseudocount=pc,species=species,n_pairs=len(pairs),concordant=obs,p_exact=sum(z>=obs for z in null)/len(null),makiling=a,palanan=b))
print(json.dumps(out,indent=2))
