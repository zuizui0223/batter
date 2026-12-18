"""Check cross-fitted rank predictions from counts using fractions and MINPACK."""
import csv
import sys
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np
from scipy.optimize import root
from scipy.special import expit


def read(path):
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def reconstruct(here):
    mapping, wing, capture = {}, {}, defaultdict(dict)
    for row in read(here / "inputs/coverage.csv"):
        if row["v42"]:
            name = row["canonical"]
            mapping[row["taxon_key"]] = name
            assert wing.setdefault(name, Fraction(row["v42"])) == Fraction(row["v42"])
    for row in read(here.parents[1] / "v42/data/capture.csv"):
        site = row["forest"]
        if site in {"Pinkaiti", "Catuaba", "Tolima", "PedrasGrandes"} or row["sp"] not in mapping:
            continue
        name = mapping[row["sp"]]
        panel = capture[site, row["panel"]]
        u, l, ratio = int(row["U"]), int(row["L"]), Fraction(row["r"])
        assert u+l >= 5 and ratio > 0 and name not in panel
        panel[name] = (u, u+l, 100*u/(u+l*ratio), ratio)

    by_pair = defaultdict(lambda: defaultdict(list))
    for (site, _), records in capture.items():
        for a, b in combinations(sorted(records), 2):
            u, n, pa, left = records[a]
            v, m, pb, right = records[b]
            assert left == right
            cross = u*m-v*n
            by_pair[a, b][site].append((pa-pb, Fraction((cross > 0)-(cross < 0))))
    obs = {}
    for pair, sites in by_pair.items():
        if len(sites) >= 2:
            obs[pair] = {site: tuple(map(mean, zip(*values))) for site, values in sites.items()}
    return obs, wing


def cases(obs, wing, holdout=None):
    for (a,b), values in obs.items():
        wing_gap = 10*(wing[a]-wing[b])
        sites = set(values) - {holdout}
        if len(sites) < 2:
            continue
        for site in sorted(sites):
            history = mean(values[s][0] for s in sites-{site})
            q = (1+values[site][1])/2
            yield (a,b,site), (float(history/25),float(wing_gap),float(q),1/len(sites))


def estimate(X, y, weight):
    # Root of the penalized score equations. The identity penalty makes the root unique.
    def grad(b):
        return b + X.T @ (weight*(expit(X @ b)-y))
    def jac(b):
        p = expit(X @ b)
        return np.eye(len(b)) + X.T @ ((weight*p*(1-p))[:,None]*X)
    ans = root(grad,np.zeros(X.shape[1]),jac=jac,method="hybr",tol=1e-11)
    assert np.max(np.abs(grad(ans.x))) < 1e-8
    return ans.x


def predictions(obs, wing):
    data = dict(cases(obs, wing))
    for site in sorted({key[2] for key in data}):
        candidates = dict(cases(obs,wing,site))
        matrix = np.array(list(candidates.values()))
        assert all(key[2] != site for key in candidates)
        for key,(x,w,q,_) in data.items():
            a,b,target = key
            if target != site:
                continue
            allow = np.fromiter((not set(k[:2]).intersection((a,b)) for k in candidates), dtype=bool)
            training = matrix[allow]
            result = dict(X=x,W=w,q=q,n_donors=len(obs[(a,b)])-1,
                          train_rows=len(training),train_pairs=round(training[:,3].sum()))
            for model,idx in [("history",[0]),("wing",[1]),("joint",[0,1])]:
                beta = estimate(training[:,idx],training[:,2],training[:,3])
                eta = np.array([x,w])[idx] @ beta
                p = expit(eta)
                result[model+"_p"] = p
                result["brier_"+model] = p*p - 2*p*q + q
                result["score_"+model] = 50 + 50*np.sign(eta)*(2*q-1)
                for j,value in zip(idx,beta):
                    result[model+("_x" if j==0 else "_w")] = value
            yield key,result


def aggregate(pred):
    print("pair x forest",len(pred))
    for label,index in [("pair",slice(0,2)),("forest",2)]:
        groups = defaultdict(list)
        for key,values in pred.items():
            groups[key[index]].append(values)
        print(label,len(groups))
        for model in ["history","wing","joint"]:
            print(model, *(mean(mean(row[k+model] for row in group) for group in groups.values())
                          for k in ("brier_","score_")))
    for k in ("train_pairs","train_rows","history_x","wing_w","joint_x","joint_w"):
        values = [f[k] for f in pred.values()]
        print(k, min(values), max(values))


def verify(pred, path):
    seen = set()
    for row in read(path):
        key = row["a"], row["b"], row["target"]
        assert key in pred and key not in seen, key
        seen.add(key)
        for col in ("n_donors","train_pairs","train_rows"):
            assert float(row[col]) == pred[key][col], (key,col)
        for col in ("q","X","W","history_p","wing_p","joint_p"):
            tolerance = 1e-7 if col.endswith("_p") else 1e-8
            assert abs(float(row[col])-pred[key][col]) < tolerance, (key,col,row[col],pred[key][col])
    assert seen == set(pred) and len(seen) == 757
    print("PASS independent reconstruction: 757 forecast rows, training counts and 2271 probabilities")


if __name__ == "__main__":
    here = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent
    pred = dict(predictions(*reconstruct(here)))
    aggregate(pred)
    verify(pred,here/"results/forecasts.csv")
