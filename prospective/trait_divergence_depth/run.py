"""Execute the frozen matched-species comparison; preserve every tree/scenario."""
from pathlib import Path
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor, as_completed
import argparse
import json
import platform
import subprocess
import traceback
import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits
from model import tree_layout, fit_height, fit_bm, depth, psd_factor, holm, TRAITS

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = HERE / "outputs"
B = 4999
SEED = 20261206


def checked_inputs():
    lock = json.loads((HERE / "inputs/source_lock.json").read_text())
    for source in lock["sources"].values():
        path = ROOT / source["path"]
        if sha256(path.read_bytes()).hexdigest() != source["sha256"]:
            raise ValueError(f"Changed frozen input: {path}")
    panel = pd.read_csv(HERE / "inputs/capture_panel.csv")
    roster = pd.read_csv(HERE / "inputs/species_roster.csv")
    tree = np.load(ROOT / lock["sources"]["ages"]["path"], allow_pickle=False)
    paths = np.load(ROOT / lock["sources"]["paths"]["path"], allow_pickle=False)
    assert len(roster) >= 20 and roster.family.nunique() >= 2
    # Independent archived branch paths must reproduce the complete MRCA matrix.
    errors = []
    for j in range(len(tree["draw_indices"])):
        edge = paths[f"edge{j}"].astype(float); length = paths[f"length{j}"]
        cov = (edge * length) @ edge.T
        rebuilt = np.median(np.diag(cov)) - cov
        np.fill_diagonal(rebuilt, 0.)
        errors.append(float(np.max(np.abs(rebuilt - tree["ages_ma"][j]))))
        np.testing.assert_allclose(rebuilt, tree["ages_ma"][j], atol=1e-7)
    return panel, roster, tree, lock, errors


def scenarios():
    output = [dict(name="primary", cohort="all", cv_wing=0., cv_voice=0., nodes="all", mass_adjust=False)]
    for trait in ("wing", "voice", "both"):
        for cv in (.05, .10, .20):
            output.append(dict(name=f"error_{trait}_{int(cv*100):02d}", cohort="all",
                cv_wing=cv if trait in ("wing", "both") else 0.,
                cv_voice=cv if trait in ("voice", "both") else 0., nodes="all", mass_adjust=False))
    for name, cohort, nodes, mass in [
        ("drop_root", "all", "no_root", False),
        ("within_family", "all", "within_family", False),
        ("phyllostomidae", "phyllostomidae", "all", False),
        ("repeated_forests", "repeated", "all", False),
        ("mass_complete", "mass", "all", False),
        ("mass_adjusted", "mass", "all", True)]:
        output.append(dict(name=name, cohort=cohort, cv_wing=0., cv_voice=0., nodes=nodes, mass_adjust=mass))
    for i, s in enumerate(output): s["scenario_index"] = i
    return output


def cohort_inputs(panel, roster):
    cohorts, rows, diagnostics = {}, [], {}
    for name, selected in [("all", np.ones(len(roster), bool)),
                           ("phyllostomidae", roster.family.eq("Phyllostomidae")),
                           ("repeated", roster.n_forests.ge(2)),
                           ("mass", roster.analysis_mass_g.gt(0))]:
        r = roster.loc[selected].reset_index(drop=True)
        mu, V, diagnostic, details = fit_height(panel, r)
        y = np.column_stack([mu, np.log(r.AR), np.log(r.PF)])
        d = r.copy(); d.insert(0, "cohort", name)
        d["height"] = mu; d["height_se_conditional"] = np.sqrt(np.diag(V))
        d["log_AR"] = y[:, 1]; d["log_PF"] = y[:, 2]
        rows.append(d); diagnostics[name] = diagnostic
        cohorts[name] = dict(roster=r, y=y, V=V)
        np.savez_compressed(OUT / f"height_{name}.npz", names=r.species.to_numpy(str),
                            mu=mu, covariance=V, X=details["X"], y=details["y"],
                            variance=details["variance"], coefficients=details["coefficients"],
                            coefficient_covariance=details["coefficient_covariance"], H=details["H"])
    pd.concat(rows).to_csv(OUT / "height_estimates.csv", index=False)
    (OUT / "height_diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    return cohorts


def one_job(payload):
    scenario, r, y, V, ages, tree_id = payload
    with threadpool_limits(limits=1):
        return compute_job(scenario, r, y, V, ages, tree_id)


def compute_job(scenario, r, y, V, ages, tree_id):
    layout = tree_layout(ages)
    selection = np.ones(len(layout["ages"]), bool)
    if scenario["nodes"] == "no_root": selection[-1] = False
    if scenario["nodes"] == "within_family":
        selection = np.array([r.family.iloc[list(d)].nunique() == 1 for d in layout["descendants"]])
    C = layout["C"][selection]
    node_age = layout["ages"][selection]
    if len(C) < 10:
        return dict(status="INSUFFICIENT_CONTRASTS", scenario=scenario["name"], tree=tree_id,
                    n_species=len(r), n_contrasts=len(C))
    n = len(r)
    errors = [V, np.eye(n) * np.log1p(scenario["cv_wing"]**2),
              np.eye(n) * np.log1p(scenario["cv_voice"]**2)]
    rate, fit = fit_bm(C @ y, [C @ v @ C.T for v in errors])
    projection = np.eye(n)
    if scenario["mass_adjust"]:
        predictors = np.column_stack([np.ones(n), np.log(r.analysis_mass_g)])
        projection -= predictors @ np.linalg.solve(predictors.T @ predictors, predictors.T)
    A = C @ projection
    obs = A @ y
    observed = depth(obs, node_age, layout["root_age"])
    rng = np.random.default_rng(np.random.SeedSequence([SEED, int(tree_id), scenario["scenario_index"]]))
    normal = rng.normal(size=(len(C), B, 3))
    correlated = normal @ psd_factor(rate).T
    Q = A @ layout["K"] @ A.T
    simulated = (psd_factor(Q) @ correlated.reshape(len(C), -1)).reshape(len(C), B, 3)
    for k, error in enumerate(errors):
        if np.any(error):
            simulated[:, :, k] += psd_factor(A @ error @ A.T) @ rng.normal(size=(len(C), B))
    simulated_D = depth(simulated, node_age, layout["root_age"])
    comparisons = observed[:2] - observed[2]
    simulated_differences = simulated_D[:, :2] - simulated_D[:, 2, None]
    p = (1 + np.sum(simulated_differences >= comparisons, axis=0)) / (B + 1)
    adjusted = holm(p)
    traits, tests = [], []
    for k, trait in enumerate(TRAITS):
        qs = np.quantile(simulated_D[:, k], [.025, .5, .975])
        shares = obs[:, k]**2 / np.sum(obs[:, k]**2)
        winner = int(shares.argmax())
        node_id = int(np.flatnonzero(selection)[winner])
        traits.append(dict(trait=trait, D=float(observed[k]),
            weighted_node_age_ma=float(observed[k] * layout["root_age"]),
            null_D_mean=float(simulated_D[:, k].mean()), null_D_q025=float(qs[0]),
            null_D_median=float(qs[1]), null_D_q975=float(qs[2]),
            largest_node_share=float(shares[winner]), largest_node_age_ma=float(node_age[winner]),
            largest_node_descendants=r.species.iloc[list(layout["descendants"][node_id])].tolist()))
    for k, label in enumerate(("height_minus_voice", "wing_minus_voice")):
        qs = np.quantile(simulated_differences[:, k], [.025, .5, .975])
        tests.append(dict(comparison=label, difference_D=float(comparisons[k]),
            difference_weighted_age_ma=float(comparisons[k] * layout["root_age"]),
            p=float(p[k]), holm_p=float(adjusted[k]),
            monte_carlo_se=float(np.sqrt(p[k] * (1 - p[k]) / (B + 1))),
            null_difference_q025=float(qs[0]), null_difference_median=float(qs[1]),
            null_difference_q975=float(qs[2])))
    result = dict(status="COMPLETE", scenario=scenario["name"], tree=int(tree_id),
        n_species=n, n_contrasts=len(C), root_age_ma=float(layout["root_age"]),
        error_cv_wing=scenario["cv_wing"], error_cv_voice=scenario["cv_voice"],
        mass_adjusted=scenario["mass_adjust"], B=B, fit=fit, traits=traits, tests=tests)
    nodes = None
    if scenario["name"] == "primary":
        nodes = []
        for j, age in enumerate(node_age):
            for k, trait in enumerate(TRAITS):
                nodes.append(dict(tree=int(tree_id), node=j, trait=trait, age_ma=float(age),
                    root_age_ma=float(layout["root_age"]), contrast=float(obs[j, k]),
                    energy=float(obs[j, k]**2), share=float(obs[j, k]**2/np.sum(obs[:, k]**2)),
                    descendants="|".join(r.species.iloc[list(layout["descendants"][j])].tolist())))
        result["null_draws"] = simulated_D
        result["nodes"] = nodes
    return result


def collect():
    trees, tests, traits, failed = [], [], [], []
    for path in sorted((OUT / "jobs").glob("*.json")):
        result = json.loads(path.read_text())
        if result["status"] != "COMPLETE":
            failed.append(result); continue
        info = {k: result[k] for k in ("scenario", "tree", "n_species", "n_contrasts", "root_age_ma")}
        trees.append({**info, "fit_success": result["fit"]["success"],
                      "max_gradient": result["fit"]["max_projected_gradient"],
                      "near_singular_rate": result["fit"]["near_singular_rate"],
                      "rate_min_eigen_scaled": result["fit"]["eigen_min_standardized"]})
        tests.extend({**info, **x} for x in result["tests"])
        traits.extend({**info, **x} for x in result["traits"])
    pd.DataFrame(trees).to_csv(OUT / "fit_diagnostics.csv", index=False)
    ts, tr = pd.DataFrame(tests), pd.DataFrame(traits)
    ts.to_csv(OUT / "tree_tests.csv", index=False)
    tr.to_csv(OUT / "trait_depths.csv", index=False)
    summaries = []
    for scenario, frame in ts.groupby("scenario", sort=False):
        maximum = frame.groupby("comparison").p.max().sort_index()
        corrected = dict(zip(maximum.index, holm(maximum.values)))
        for comparison, g in frame.groupby("comparison"):
            reference = g.loc[g.tree.eq(25)]
            row = dict(scenario=scenario, comparison=comparison, trees=len(g),
                species=int(g.n_species.iloc[0]),
                median_difference_D=float(g.difference_D.median()),
                min_difference_D=float(g.difference_D.min()), max_difference_D=float(g.difference_D.max()),
                median_difference_weighted_age_ma=float(g.difference_weighted_age_ma.median()),
                min_p=float(g.p.min()), max_p=float(g.p.max()),
                cross_tree_holm_p=float(corrected[comparison]), positive_trees=int((g.difference_D > 0).sum()),
                conditional_holm_significant_trees=int((g.holm_p <= .05).sum()),
                reference_difference_D=float(reference.difference_D.iloc[0]) if len(reference) else None,
                reference_p=float(reference.p.iloc[0]) if len(reference) else None,
                reference_holm_p=float(reference.holm_p.iloc[0]) if len(reference) else None,
                interpretation="Tree range is not a confidence interval; p is conditional parametric inference")
            summaries.append(row)
    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / "summary_tests.csv", index=False)
    (OUT / "incomplete_jobs.json").write_text(json.dumps(failed, indent=2) + "\n")
    return summary, failed


def main(workers, stage):
    OUT.mkdir(exist_ok=True); (OUT / "jobs").mkdir(exist_ok=True)
    panel, roster, tree, lock, errors = checked_inputs()
    with threadpool_limits(limits=1):
        cohorts = cohort_inputs(panel, roster)
    tasks = []
    for scenario in scenarios():
        if stage == "primary" and scenario["name"] != "primary": continue
        if stage == "sensitivities" and scenario["name"] == "primary": continue
        cohort = cohorts[scenario["cohort"]]
        r = cohort["roster"]; idx = r.tip.to_numpy(int)
        for j, tree_id in enumerate(tree["draw_indices"]):
            path = OUT / "jobs" / f"{scenario['name']}__{int(tree_id):03d}.json"
            if path.exists():
                raise RuntimeError(f"Refusing to overwrite existing completed/failed job: {path}")
            tasks.append((scenario, r, cohort["y"], cohort["V"], tree["ages_ma"][j][np.ix_(idx, idx)], int(tree_id)))
    code_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    metadata = dict(stage=stage, code_commit=code_commit, seed=SEED, B=B,
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
        source_commit=lock["source_commit"], archived_branch_reconstruction_max_error=max(errors),
        code_hashes={p.name: sha256(p.read_bytes()).hexdigest() for p in [HERE/"model.py", HERE/"run.py"]},
        input_hashes={p.name: sha256(p.read_bytes()).hexdigest() for p in sorted((HERE/"inputs").glob("*")) if p.is_file()})
    (OUT / f"execution_{stage}.json").write_text(json.dumps(metadata, indent=2) + "\n")
    completed = 0; nodes = []
    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(one_job, payload): payload for payload in tasks}
        for future in as_completed(futures):
            payload = futures[future]; scenario, _, _, _, _, tree_id = payload
            try:
                result = future.result()
            except Exception:
                result = dict(status="FAILED", scenario=scenario["name"], tree=tree_id, traceback=traceback.format_exc())
            if "null_draws" in result:
                np.savez_compressed(OUT / f"primary_null_{tree_id:03d}.npz", D=result.pop("null_draws"))
                nodes.extend(result.pop("nodes"))
            path = OUT / "jobs" / f"{scenario['name']}__{tree_id:03d}.json"
            path.write_text(json.dumps(result, indent=2) + "\n")
            completed += 1
            if completed % 20 == 0 or result["status"] != "COMPLETE":
                print(f"{completed}/{len(tasks)}: {scenario['name']} tree {tree_id}: {result['status']}", flush=True)
    if nodes:
        pd.DataFrame(nodes).sort_values(["tree", "node", "trait"]).to_csv(OUT / "primary_node_contrasts.csv", index=False)
    summary, failed = collect()
    print(summary[summary.scenario.eq("primary")].to_string(index=False), flush=True)
    if failed:
        raise RuntimeError(f"{len(failed)} failed/incomplete jobs retained; do not declare complete")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--stage", choices=["primary", "sensitivities", "all"], default="all")
    args = p.parse_args()
    main(args.workers, args.stage)
