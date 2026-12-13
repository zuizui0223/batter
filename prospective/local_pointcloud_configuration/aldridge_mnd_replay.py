"""Independent NumPy replay of the frozen 2026-12-13 MND transfer test."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
source = HERE / "aldridge_1987_mnd_traits.csv"
raw = source.read_bytes()
expected = json.loads((HERE / "ALDRIDGE_MND_TRANSFER_RESULT_20261213.json").read_text())
assert hashlib.sha1(f"blob {len(raw)}\0".encode() + raw).hexdigest() == expected["source_blob_sha"]
rows = list(csv.DictReader(raw.decode().splitlines()))
assert len(rows) == 17 and len({r["species_source"] for r in rows}) == 17
assert sum(int(r["n_performance"]) for r in rows) == 100
ledger = list(csv.DictReader((HERE / "aldridge_mnd_held_predictions.csv").open()))
key = lambda r: tuple(r[k] for k in ("cohort", "family", "model", "species"))
recorded = {key(r): r for r in ledger}
assert len(recorded) == len(ledger) == 192
seen = set()
models = {"intercept": [], "mass": ["mass_kg"],
          "mass_WL": ["mass_kg", "wing_loading_N_m2"],
          "full": ["mass_kg", "wing_loading_N_m2", "aspect_ratio", "wingtip_shape_index"]}
cohorts = {"primary": {"pipistrellus_nanus", "hipposideros_commersoni"},
           "restore_nanus": {"hipposideros_commersoni"}, "all_literal": set()}
def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-10, rtol=1e-9)
for cohort, excluded in cohorts.items():
    data = [r for r in rows if r["species_source"] not in excluded]
    families = sorted({r["family_source"] for r in data})
    ref = expected["results"][cohort]
    assert len(data) == ref["n"] and len(families) == 5
    gains, scores = [], {m: [] for m in models}
    for family in families:
        tr = [r for r in data if r["family_source"] != family]
        te = [r for r in data if r["family_source"] == family]
        tf = {r["family_source"] for r in tr}
        assert len(tr) >= 7 and len(tf) >= 3
        w = np.array([1 / (len(tf) * sum(t["family_source"] == r["family_source"] for t in tr)) for r in tr])
        check(w.sum(), 1)
        y = np.log([float(r["mnd_mean_m"]) for r in tr])
        obs = np.array([float(r["mnd_mean_m"]) for r in te])
        fold = next(f for f in ref["folds"] if f["family"] == family)
        assert fold["train"] == len(tr) and fold["test"] == len(te)
        losses = {}
        for model, cols in models.items():
            def design(rs):
                return np.log(np.array([[float(r[c]) for c in cols] for r in rs]))
            X, T = design(tr), design(te)
            mu = w @ X
            sd = np.sqrt(w @ ((X - mu)**2))
            active = sd > 1e-12
            safe = np.where(active, sd, 1.)
            X = np.column_stack([np.ones(len(tr)), (X - mu) / safe * active])
            T = np.column_stack([np.ones(len(te)), (T - mu) / safe * active])
            P = np.diag([0.] + [0.1] * len(cols))
            beta = np.linalg.solve(X.T @ (w[:, None] * X) + P, X.T @ (w * y))
            pred = T @ beta
            values = np.array([np.mean(np.abs(np.log(obs)-pred)), np.mean(np.abs(obs-np.exp(pred)))])
            check(beta, fold["stats"][model]["beta"])
            check(values, [fold["stats"][model]["mae_log"], fold["stats"][model]["mae_m"]])
            scores[model].append(values)
            losses[model] = values[0]
            for r, p, o in zip(te, pred, obs):
                k = (cohort, family, model, r["species_source"])
                assert k not in seen
                seen.add(k)
                row = recorded[k]
                check([p, np.exp(p), o], [float(row[c]) for c in ("predicted_log", "predicted_m", "observed_m")])
        gains.append(losses["mass"] - losses["mass_WL"])
        check(gains[-1], fold["gain_WL"])
        check(losses["mass_WL"]-losses["full"], fold["gain_full"])
    for m, s in scores.items():
        check(np.mean(s, axis=0), [ref["aggregate"][m][k] for k in ("mae_log", "mae_m")])
    loo = min(np.mean(np.delete(gains, i)) for i in range(5))
    check(np.mean(gains), ref["mean_WL_gain"])
    check(loo, ref["min_leave_family_gain"])
    positive = sum(g > 0 for g in gains)
    assert positive == ref["positive_families"]
    assert bool(np.mean(gains)>0 and positive>2.5 and loo>0) == ref["screen"]
    print(f"{cohort}: n={len(data)} WL gain={np.mean(gains):.12f}; {positive}/5 positive; min LOO={loo:.12f}; screen={ref['screen']}")
assert seen == set(recorded)
print(f"PASS: {len(seen)} held predictions, all coefficients, fold and aggregate scores reproduced.")
