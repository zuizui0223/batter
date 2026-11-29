"""Harmonized flexible B2 refits for the four nominated contrasts, conditional on EU feature scales."""
import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import expit

HERE = Path(__file__).resolve().parent
REF = "5218507"     # Plecotus auritus
TARGET = ("2432655", "2432439", "2432389", "5218522")
SEED = 20261129
RIDGE = 0.1


def input_data():
    base = HERE.parent / "input"
    source = base / "src/fixed_northern_transfer_v1.py"
    marker = "def weights(d,sel):"
    content = source.read_text()
    assert content.count(marker) == 1
    old = os.getcwd()
    os.chdir(base)
    namespace = {"__file__": str(source)}
    try:
        exec(compile(content.split(marker)[0], str(source), "exec"), namespace)
    finally:
        os.chdir(old)
    archive = pd.read_csv(base / "northern_transfer/trait_audit.csv", dtype={"species_key": str}).set_index("species_key")
    return namespace, archive


class Model:
    def __init__(self, data, ids, selection, az, sd):
        z = data["z"][selection]
        keys = {i: j for j, i in enumerate(ids)}
        self.sa = np.array([keys[i] for i in z[:, 0]])
        self.sb = np.array([keys[i] for i in z[:, 1]])
        self.sa_group = self.sb_group = None
        self.ca, self.cb, old_group = z[:, 2:].T
        uniq, self.group = np.unique(old_group, return_inverse=True)
        self.count = np.bincount(self.group)
        self.block_ids, self.group_block = np.unique(data["gb"][uniq], return_inverse=True)
        self.provider_ids, self.group_provider = np.unique(np.array(data["sources"])[uniq], return_inverse=True)
        self.block, self.provider = self.group_block[self.group], self.group_provider[self.group]
        tiny = sd <= 1e-12
        denominator = np.where(tiny, 1., sd)
        diff = (data["raw"][self.ca] - data["raw"][self.cb]) / denominator
        diff[:, tiny] = 0.
        self.n, self.k = len(ids), len(sd)
        assert not tiny[-1]
        self.rscale = .1 / sd[-1]
        features = np.arange(self.k)
        columns = np.column_stack((self.sa[:, None] * self.k + features,
                                   self.sb[:, None] * self.k + features)).astype(np.int32)
        entries = np.column_stack((diff, -diff))
        self.X = csr_matrix((entries.ravel(), columns.ravel(),
                             np.arange(0, entries.size + 1, 2 * self.k, dtype=np.int32)),
                            shape=(len(z), self.n * self.k))
        self.X.eliminate_zeros()
        self.tX = self.X.T.tocsr()
        self.az = az
        self.P = np.eye(self.n) - (1. + np.outer(az, az)) / self.n
        self.dimension = self.n * self.k + self.k - 1
        self.full = None
        self.group_first = np.unique(self.group, return_index=True)[1]
        self.sa_group, self.sb_group = self.sa[self.group_first], self.sb[self.group_first]
        assert np.array_equal(self.sa, self.sa_group[self.group])
        assert np.array_equal(self.sb, self.sb_group[self.group])
        assert np.allclose(self.P @ self.P, self.P)

    def weights(self, scheme, mult):
        if scheme == "block":
            block_groups = np.bincount(self.group_block)
            return mult[self.block] / (mult.sum() * block_groups[self.block] * self.count[self.group])
        group_copies = mult[self.group_provider]
        block_groups = np.bincount(self.group_block, weights=group_copies)
        denom = np.count_nonzero(block_groups) * block_groups[self.block] * self.count[self.group]
        return np.divide(mult[self.provider], denom, out=np.zeros(len(self.group)), where=denom > 0)

    def counts(self, live_groups):
        indices, = np.where(live_groups)
        sa, sb = self.sa_group[indices], self.sb_group[indices]
        edge = csr_matrix((np.ones(len(sa)), (sa, sb)), shape=(self.n, self.n))
        n_components = connected_components(edge, directed=False, return_labels=False)
        return len(np.unique(np.r_[sa, sb])), int(n_components)

    def features(self, param):
        n, b = self.n, self.k - 1
        baseline = param[:n*b].reshape(n, b)
        shared = param[n*b:(n+1)*b]
        return np.column_stack([self.P @ baseline + self.az[:, None] * shared, param[-n:]])

    def fit(self, weights):
        assert np.isclose(weights.sum(), 1.)
        n, k = self.n, self.k
        def objective(p):
            h = self.X @ self.features(p).ravel()
            g = (self.tX @ (-weights * expit(-h))).reshape(n, k)
            grad = np.r_[(self.P.T @ g[:, :-1]).ravel(), self.az @ g[:, :-1], g[:, -1]]
            return weights @ np.logaddexp(0., -h) + RIDGE * (p @ p), grad + 2 * RIDGE * p
        start = np.zeros(self.dimension) if self.full is None else self.full
        opt = minimize(objective, start, method="L-BFGS-B", jac=True,
                       options={"maxiter": 400, "gtol": 1e-7, "ftol": 1e-12})
        assert opt.success and np.isfinite(opt.x).all(), opt.message
        slope = opt.x[-n:] * self.rscale
        assert abs(slope.sum()) < 1e-8
        return slope, opt.x, float(np.max(np.abs(opt.jac)))


def sample(task):
    region, scheme, it = task
    model = MODELS[region]
    g = len(model.block_ids) if scheme == "block" else len(model.provider_ids)
    rng = np.random.default_rng(np.random.SeedSequence([SEED, region, int(scheme == "provider"), it, 1031]))
    mult = np.bincount(rng.choice(g, size=g, replace=True), minlength=g)
    group_unit = model.group_block if scheme == "block" else model.group_provider
    represented, components = model.counts(mult[group_unit] > 0)
    values, gradient = np.full(len(INCLUDED), np.nan), np.nan
    # Complete roster and connected comparison network are conditions for a full-vector refit.
    if represented == model.n and components == 1:
        slopes, _, gradient = model.fit(model.weights(scheme, mult))
        values = slopes[INCLUDED] - slopes[REFERENCE]
    return [it, represented, components, gradient, *values]


def region_summary(model, point, keys, names):
    result = {
        "n_pairs": len(model.group), "n_blocks": len(model.block_ids),
        "n_providers": len(model.provider_ids), "n_cells": len(np.unique(np.r_[model.ca, model.cb])),
        "n_groups": len(model.count), "taxa": [names[k] for k in keys],
        "n_components": model.counts(np.ones(len(model.count), dtype=bool))[1],
        "contrasts": {},
    }
    for key in TARGET:
        name = names[key]
        if key not in keys:
            result["contrasts"][name] = {"status": "absent from common pairing network"}
            continue
        s, a = keys.index(key), keys.index(REF)
        together = ((model.sa == s) & (model.sb == a)) | ((model.sa == a) & (model.sb == s))
        contains = (model.sa == s) | (model.sb == s)
        item = {"estimate": float(point[s] - point[a]), "pairs_direct": int(together.sum()),
                "blocks_direct": int(np.unique(model.block[together]).size),
                "providers_direct": int(np.unique(model.provider[together]).size),
                "pairs_species": int(contains.sum()),
                "blocks_species": int(np.unique(model.block[contains]).size),
                "providers_species": int(np.unique(model.provider[contains]).size)}
        result["contrasts"][name] = item
    return result


def run(args):
    global MODELS, INCLUDED, REFERENCE
    source, trait = input_data()
    original_ids = [source["ix"][k] for k in source["roster"]]
    a, b = source["A"], source["B"]
    keep = np.isin(b["sa"], original_ids) & np.isin(b["sb"], original_ids)
    ids = np.unique(np.r_[b["sa"][keep], b["sb"][keep]]).tolist()
    names = trait["species"].str.replace("_", " ").to_dict()
    keys = [source["taxa"][i] for i in ids]
    assert keep.sum() == 47741 and len(keys) == 10 and REF in keys
    old = np.isin(a["sa"], ids) & np.isin(a["sb"], ids)
    sd = a["raw"][np.unique(np.r_[a["ca"][old], a["cb"][old]])].std(axis=0)
    ar = trait.loc[keys, "AR"].to_numpy(float)
    az = (ar - ar.mean()) / ar.std()
    MODELS = [Model(a, ids, old, az, sd), Model(b, ids, keep, az, sd)]
    INCLUDED = np.array([keys.index(k) for k in TARGET if k in keys])
    REFERENCE = keys.index(REF)
    labels = [names[k] for k in TARGET if k in keys]
    scheme_names = ["block", "provider"]
    region_names = ["europe", "north"]
    args.out.mkdir(exist_ok=True, parents=True)
    report = {"seed": SEED, "ridge": RIDGE, "feature_order": source["features"], "scale_sd": list(sd),
              "eligible_targets": labels, "provenance_sha256": {str(k): v for k, v in source["pins"].items()},
              "design_sha256": hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()}
    points = []
    for region, model in zip(region_names, MODELS):
        w = model.weights("block", np.ones(len(model.block_ids)))
        assert np.allclose(w, model.weights("provider", np.ones(len(model.provider_ids))))
        original_weights = np.bincount(model.block, weights=w)
        assert np.allclose(original_weights, np.repeat(1/len(original_weights), len(original_weights)))
        assert model.counts(np.ones(len(model.count), dtype=bool)) == (len(keys), 1)
        slope, model.full, grad = model.fit(w)
        point = slope[INCLUDED] - slope[REFERENCE]
        points.append(point)
        report[region] = region_summary(model, slope, keys, names)
        report[region]["point_max_abs_gradient"] = grad
        print(region, json.dumps(report[region]), flush=True)
    (args.out / "points.json").write_text(json.dumps(report, indent=2))
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("fork")) as executor:
        for region_id, model in enumerate(MODELS):
            name = region_names[region_id]
            for scheme in scheme_names:
                jobs = [(region_id, scheme, i) for i in range(args.draws)]
                values = list(executor.map(sample, jobs, chunksize=4))
                df = pd.DataFrame(values, columns=["draw", "represented_taxa", "components", "max_abs_gradient", *labels])
                df.to_csv(args.out / f"{name}_{scheme}_draws.csv", index=False)
                x = df[labels].dropna().to_numpy()
                assert len(x) > 1
                sd_boot = x.std(axis=0, ddof=1)
                assert (sd_boot > 0).all()
                critical = float(np.quantile(np.max(np.abs((x - points[region_id])/sd_boot), axis=1), .95))
                half = critical * sd_boot
                for j, label in enumerate(labels):
                    v = points[region_id][j]
                    report[name]["contrasts"][label][scheme] = {
                        "simultaneous_95": [float(v - half[j]), float(v + half[j])],
                        "percentile_95": np.quantile(x[:, j], [.025, .975]).tolist(),
                        "se": float(sd_boot[j]), "bootstrap_mean": float(np.mean(x[:, j]))}
                report[name][scheme] = {"attempted": len(df), "complete_connected": len(x), "critical": critical,
                                        "maximum_gradient": float(df.max_abs_gradient.max())}
                print(name, scheme, report[name][scheme], flush=True)
                (args.out / "report.json").write_text(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--draws", type=int, default=999)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--out", type=Path, default=HERE / "result")
    run(parser.parse_args())
