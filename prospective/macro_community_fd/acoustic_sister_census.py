"""Acoustic sister-pair feasibility census. No trait-distance or effect fitting."""
from collections import Counter, defaultdict
from pathlib import Path
import hashlib, io, json, math
import numpy as np
import pandas as pd
from Bio import Phylo
from combine_v6b_coverage import norm
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges, wing
from macro_fd_v10_phylo import tree_source, INDICES

OUT = Path("acoustic_sister_census.json")
MIN_STABILITY = 16
SYM = 0.2

def save(o):
    OUT.write_text(json.dumps(o, indent=2, allow_nan=False) + "\n")
    print("SISTER_CENSUS_STAGE", o["status"], flush=True)

def tip_name(c):
    assert c.name is not None
    return norm(str(c.name).strip("'\""))

def full_cherries(tree):
    # Never prune to the trait or range roster: a sampled cousin is not a sister.
    tips = [tip_name(c) for c in tree.get_terminals()]
    assert len(tips) == len(set(tips))
    out = {}
    used = set()
    for clade in tree.get_nonterminals():
        cs = clade.clades
        if len(cs) != 2 or not all(c.is_terminal() for c in cs):
            continue
        pair = tuple(sorted(tip_name(c) for c in cs))
        assert pair not in out and not (set(pair) & used)
        used.update(pair)
        lengths = [c.branch_length for c in cs]
        assert all(v is not None and math.isfinite(v) and v >= 0 for v in lengths)
        out[pair] = float(sum(lengths) / 2)
    return set(tips), out

def geography(a, b):
    na, nb = int(a.sum()), int(b.sum())
    assert min(na, nb) > 0
    inter = int(np.count_nonzero(a & b))
    overlap = inter / min(na, nb)
    jac = inter / (na + nb - inter)
    label = "allopatric" if inter == 0 else ("sympatric" if overlap >= SYM else "partial")
    return label, overlap, jac

def quant(xs):
    return [float(v) for v in np.quantile(xs, [0, .25, .5, .75, 1])] if xs else None

def summarize(pairs, eligible, geo, family):
    p = sorted(pair for pair in pairs if set(pair) <= eligible)
    counts = Counter(geo[pair][0] for pair in p)
    f = defaultdict(Counter)
    for pair in p:
        if pair[0] in family and pair[1] in family:
            fam = family[pair[0]] if family[pair[0]] == family[pair[1]] else "mixed_family"
            f[fam][geo[pair][0]] += 1
    return {"pairs": len(p), "allopatric": counts["allopatric"],
            "partial": counts["partial"], "sympatric": counts["sympatric"],
            "any_overlap": counts["partial"] + counts["sympatric"],
            "overlap_quantiles": quant([geo[k][1] for k in p]),
            "jaccard_quantiles": quant([geo[k][2] for k in p]),
            "family_support": {k: dict(v) for k, v in sorted(f.items())},
            "pair_ids_sha256": hashlib.sha256(
                "\n".join("|".join(k) for k in p).encode()).hexdigest()}

def selftest():
    t = Phylo.read(io.StringIO("(((A_a:1,B_b:1):1,C_c:2):1,(D_d:1,E_e:1):2);"), "newick")
    tips, pairs = full_cherries(t)
    assert len(tips) == 5 and len(pairs) == 2
    assert tuple(sorted([norm("A_a"),norm("C_c")])) not in pairs
    a, b, c = np.array([1,1,0],bool), np.array([0,1,1],bool), np.array([0,0,1],bool)
    assert geography(a,b) == ("sympatric", .5, 1/3)
    assert geography(a,c) == ("allopatric", 0., 0.)

def main():
    o = {"stage":"acoustic sister pair support census", "status":"START",
         "design":{"strict_full_tree_terminal_cherries":True, "trees":20,
                   "stable_support_min_trees":MIN_STABILITY,
                   "sympatry_min_intersection_over_smaller_range":SYM,
                   "no_trait_distance_calculated":True}}
    try:
        selftest()
        a = source(o)
        names, X, shape, crs, T = read_ranges(o)
        w = wing(o)
        mapped = set(names)
        ac = mapped & set(a.index)
        joint = ac & set(w.index)
        mass = pd.to_numeric(a["BM"], errors="coerce")
        ac_mass = ac & set(mass.index[np.isfinite(mass) & mass.gt(0)])
        cohorts = {"mapped_all":mapped, "acoustic":ac, "acoustic_mass":ac_mass,
                   "joint":joint, "joint_mass":joint & ac_mass}
        assert len(mapped) == 1141 and len(ac) == 301 and len(joint) == 161
        o["species_support"] = {k:len(v) for k,v in cohorts.items()}
        o["status"] = "ROSTER_VERIFIED"; save(o)
        fam = a["Family"].astype(str).to_dict()
        idx = {n:i for i,n in enumerate(names)}
        geo = {}
        support = Counter()
        ages = defaultdict(list)
        trees = tree_source(o)
        assert o["tree_source"]["release_sha256"] == "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        o["per_tree"] = []
        for i, t in zip(INDICES, trees):
            tips, cherries = full_cherries(t)
            assert len(tips) == 5831 and mapped <= tips
            p = {k for k in cherries if set(k) <= mapped}
            for k in p:
                if k not in geo:
                    geo[k] = geography(X[idx[k[0]]], X[idx[k[1]]])
                support[k] += 1
                ages[k].append(cherries[k])
            o["per_tree"].append({"index":i, "full_cherries":len(cherries),
                "cohorts":{k:summarize(p,v,geo,fam) for k,v in cohorts.items()}})
        assert len(o["per_tree"]) == 20
        stable = {p for p,n in support.items() if n >= MIN_STABILITY}
        assert len(set(x for p in stable for x in p)) == 2*len(stable)
        o["stable"] = {k:summarize(stable,v,geo,fam) for k,v in cohorts.items()}
        o["all_trees"] = {k:summarize({p for p,n in support.items() if n == 20},v,geo,fam)
                          for k,v in cohorts.items()}
        o["stable_positive_age"] = {k:summarize({p for p in stable if min(ages[p]) > 0},v,geo,fam)
                                    for k,v in cohorts.items()}
        o["pair_count_quantiles_across_trees"] = {
            k:{v:quant([s["cohorts"][k][v] for s in o["per_tree"]])
               for v in ("pairs","allopatric","partial","sympatric")} for k in cohorts}
        o["status"] = "COMPLETE_CENSUS"; save(o)
        print("SISTER_CENSUS_SUMMARY", json.dumps({"species":o["species_support"],
              "stable":o["stable"],"positive_age":o["stable_positive_age"],
              "tree_quantiles":o["pair_count_quantiles_across_trees"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"] = o["status"]; o["status"] = "STOP"
        o["error_type"] = type(e).__name__
        if isinstance(e, AssertionError):
            o["assertion"] = str(e)[:200]
        save(o); raise

if __name__ == "__main__":
    main()
