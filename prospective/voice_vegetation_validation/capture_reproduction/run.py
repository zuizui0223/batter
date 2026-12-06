"""Replay the frozen capture model, sensitivity analyses and trait permutations.

python run.py --stage observed
python run.py --stage permutations --workers 4
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
from pathlib import Path
import gzip
import json
import platform
import time

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits

import model
from prepare import HERE, ROOT, load_kernel, write_csv

OUT = HERE / "outputs"
SEED = 20261206
N_PERMUTATIONS = 4999
WORKER_DATA = None
WORKER_TRAITS = None
WORKER_ROW_CODES = None
WORKER_THREAD_LIMIT = None
REFINEMENT_OPTIONS = {"ftol": 1e-14, "gtol": 1e-8, "maxiter": 2000}


def clean(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(item) for item in value]
    return value


def write_json(value, path):
    path.write_text(json.dumps(clean(value), ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def verify_freeze():
    frozen = json.loads((HERE / "before_fit_freeze.json").read_text())
    for path, expected in frozen["files"].items():
        actual = sha256((ROOT / path).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Before-fit snapshot changed: {path}")
    return frozen


def observed():
    verify_freeze()
    panel = pd.read_csv(HERE / "inputs/capture_panel.csv")
    _, K = load_kernel()
    genera = pd.read_csv(HERE / "inputs/genera.csv")
    specs = [("primary", "main", panel, 30), ("uncapped", "count_sensitivity", panel, None)]
    specs += [("omit_forest_" + forest, "forest_deletion", panel.loc[panel.forest.ne(forest)], 30)
              for forest in sorted(panel.forest.unique())]
    for row in genera.loc[genera.species.ge(2)].itertuples():
        group = "genus_deletion_eight" if row.reported_eight_compatible else "genus_deletion_additional"
        specs.append(("omit_genus_" + row.genus, group, panel.loc[panel.genus.ne(row.genus)], 30))
    for col in ("alternative", "neighborhood"):
        changed = panel.copy()
        changed["zU_forests"] = changed["z_" + col]
        specs.append(("vegetation_" + col, "vegetation_sensitivity", changed, 30))
    for subset in ("phyllostomidae", "fruit_majority"):
        specs.append((subset, "subset", panel.loc[panel[subset]], 30))
    results, coefficient_rows, diagnostic_rows = {}, [], []
    for label, group, selected, cap in specs:
        start = time.monotonic()
        data = model.build(selected, K, count_cap=cap)
        result = model.fit(data)
        result["design"] = data.metadata
        result["group"] = group
        results[label] = result
        for term, coefficient in result["coefficients"].items():
            coefficient_rows.append(dict(analysis=label, group=group, term=term, **coefficient))
        diagnostic_rows.append(dict(analysis=label, group=group, **data.metadata,
            converged=result["converged"], kkt_pass=result["kkt_pass"],
            max_projected_gradient=result["max_projected_gradient"], objective=result["objective"],
            **result["variance_components"]))
        print(json.dumps({"analysis": label, "seconds": round(time.monotonic()-start, 3),
                          "voice_x_U": result["coefficients"]["log_PF_x_U"], "converged": result["converged"]}), flush=True)
        if label in ("primary", "uncapped"):
            rows = selected.iloc[data.input_row_order].copy().reset_index(drop=True)
            rows["response_y"] = data.full_y
            rows["sampling_variance"] = data.full_v
            for j, term in enumerate(data.coefficient_names):
                rows["fixed_" + term] = (np.column_stack((data.full_traits, data.full_traits * data.full_vegetation[:, None])))[:, j]
            write_csv(rows, OUT / (label + "_model_rows.csv"))
    write_json(results, OUT / "observed_fits.json")
    write_csv(pd.DataFrame(coefficient_rows), OUT / "coefficients.csv")
    write_csv(pd.DataFrame(diagnostic_rows), OUT / "fit_diagnostics.csv")
    reported = json.loads((HERE.parent / "reported_capture_result.json").read_text())
    mapping = {"wing_aspect_ratio_main": "log_AR", "call_frequency_main": "log_PF",
               "wing_aspect_ratio_x_upper_vegetation": "log_AR_x_U", "call_frequency_x_upper_vegetation": "log_PF_x_U"}
    comparison = []
    for label in ("primary", "uncapped"):
        for row in reported["coefficients"]:
            term = mapping[row["term"]]
            actual = results[label]["coefficients"][term]
            p_digits = 3 if row["p_reported"] < .01 else 2
            comparison.append(dict(analysis=label, term=term,
                reported_estimate=row["estimate"], reproduced_estimate=actual["estimate"],
                estimate_matches_reported_rounding=round(actual["estimate"], 2) == row["estimate"],
                reported_p=row["p_reported"], conditional_wald_p=actual["wald_p"],
                p_matches_reported_rounding=round(actual["wald_p"], p_digits) == row["p_reported"]))
    write_csv(pd.DataFrame(comparison), OUT / "reported_comparison.csv")
    return results


def initialize_worker(data, trait_matrix, row_codes):
    global WORKER_DATA, WORKER_TRAITS, WORKER_ROW_CODES, WORKER_THREAD_LIMIT
    WORKER_THREAD_LIMIT = threadpool_limits(limits=1)
    WORKER_DATA, WORKER_TRAITS, WORKER_ROW_CODES = data, trait_matrix, row_codes


def permutation_fit(task):
    index, permutation = task
    diagnostics = {"permutation": index, "refinement_attempted": False, "passes": []}
    try:
        traits = WORKER_TRAITS[permutation][WORKER_ROW_CODES]
        data = model.with_traits(WORKER_DATA, traits)
        first_pass = model.fit(data)
        result = first_pass
        diagnostics["passes"].append(optimization_record("first_pass", first_pass))
        selected_pass = "first_pass"
        error_message = ""
        if not first_pass["converged"]:
            # Same likelihood, data, starts, bounds, and KKT criterion.  Tighten
            # numerical stopping only, rather than dropping or replacing a draw.
            diagnostics["refinement_attempted"] = True
            try:
                result = model.fit(data, **REFINEMENT_OPTIONS)
                diagnostics["passes"].append(optimization_record("refined", result))
                selected_pass = "refined"
            except Exception as error:
                error_message = f"Refinement {type(error).__name__}: {error}"
                diagnostics["passes"].append({"pass": "refined", "error": error_message})
        diagnostics["selected_pass"] = selected_pass
        diagnostics["converged"] = result["converged"]
        row = {"permutation": index, "converged": result["converged"],
               "objective": result["objective"], "max_projected_gradient": result["max_projected_gradient"],
               "selected_start": result["selected_start"], "selected_pass": selected_pass,
               "refinement_attempted": diagnostics["refinement_attempted"],
               "first_pass_converged": first_pass["converged"],
               "first_pass_objective": first_pass["objective"],
               "first_pass_max_projected_gradient": first_pass["max_projected_gradient"],
               "objective_change_from_first_pass": result["objective"] - first_pass["objective"],
               **result["variance_components"]}
        for term, coefficient in result["coefficients"].items():
            row[term + "_beta"] = coefficient["estimate"]
            row[term + "_z"] = coefficient["wald_z"]
        row["error"] = error_message
        return row, diagnostics
    except Exception as error:
        message = f"{type(error).__name__}: {error}"
        diagnostics.update(converged=False, error=message)
        return {"permutation": index, "converged": False,
                "refinement_attempted": diagnostics["refinement_attempted"], "error": message}, diagnostics


def optimization_record(pass_name, result):
    """Keep every start's optimizer output without duplicating fitted matrices."""
    return {"pass": pass_name, "converged": result["converged"],
            "selected_start": result["selected_start"], "objective": result["objective"],
            "max_projected_gradient": result["max_projected_gradient"],
            "attempts": result["attempts"]}


def permutations(workers):
    verify_freeze()
    observed_results = json.loads((OUT / "observed_fits.json").read_text())
    panel = pd.read_csv(HERE / "inputs/capture_panel.csv")
    _, K = load_kernel()
    data = model.build(panel, K, count_cap=30)
    roster = panel.drop_duplicates("species").sort_values("species")
    species_order = roster.species.tolist()
    species_codes = {name: i for i, name in enumerate(species_order)}
    row_codes = np.array([species_codes[name] for name in data.row_species])
    trait_matrix = roster[list(model.TRAIT_COLUMNS)].to_numpy()
    rng = np.random.default_rng(SEED)
    permutations_array = np.stack([rng.permutation(len(roster)) for _ in range(N_PERMUTATIONS)])
    permutation_hash = sha256(permutations_array.astype("<i8").tobytes()).hexdigest()
    preserved_metadata = OUT / "first_pass_metadata.json"
    if preserved_metadata.exists():
        first_metadata = json.loads(preserved_metadata.read_text())
        for key, actual in (("seed", SEED), ("n_permutations", N_PERMUTATIONS),
                            ("species_order", species_order), ("permutation_array_sha256", permutation_hash)):
            if first_metadata[key] != actual:
                raise ValueError(f"The numerical replay changed original permutation metadata: {key}")
    start = time.monotonic()
    rows = []
    optimization_path = OUT / "permutation_optimization.jsonl.gz"
    temporary_optimization = OUT / "permutation_optimization.jsonl.gz.partial"
    with temporary_optimization.open("wb") as raw_log:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_log, mtime=0) as optimization_log:
            with ProcessPoolExecutor(max_workers=workers, initializer=initialize_worker,
                                     initargs=(data, trait_matrix, row_codes)) as executor:
                for row, diagnostics in executor.map(permutation_fit, enumerate(permutations_array), chunksize=8):
                    rows.append(row)
                    optimization_log.write((json.dumps(clean(diagnostics), ensure_ascii=False,
                        separators=(",", ":"), allow_nan=False) + "\n").encode("utf-8"))
                    if len(rows) % 250 == 0 or len(rows) == N_PERMUTATIONS:
                        optimization_log.flush()
                        print(json.dumps({"permutations_done": len(rows), "total": N_PERMUTATIONS,
                            "seconds": round(time.monotonic()-start, 1),
                            "refined": sum(r["refinement_attempted"] for r in rows),
                            "nonconverged": sum(not r["converged"] for r in rows)}), flush=True)
                        pd.DataFrame(rows).to_csv(OUT / "permutation_checkpoint.csv.gz", index=False,
                                                 float_format="%.12g", compression={"method": "gzip", "mtime": 0})
    temporary_optimization.replace(optimization_path)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "permutation_draws.csv.gz", index=False, float_format="%.12g",
                 compression={"method": "gzip", "mtime": 0})
    (OUT / "permutation_checkpoint.csv.gz").unlink(missing_ok=True)
    successful = table.converged.eq(True)
    failed = int((~successful).sum())
    summary = []
    for term, result in observed_results["primary"]["coefficients"].items():
        for statistic, column, observed_value in (("abs_wald_z", term+"_z", result["wald_z"]),
                                                   ("abs_beta_secondary", term+"_beta", result["estimate"])):
            exceed = int((table.loc[successful, column].abs() >= abs(observed_value)).sum())
            low = (1 + exceed) / (N_PERMUTATIONS + 1)
            high = (1 + exceed + failed) / (N_PERMUTATIONS + 1)
            summary.append(dict(term=term, statistic=statistic, observed=observed_value,
                exceedances_converged=exceed, permutations=N_PERMUTATIONS, failed=failed,
                permutation_p=low if failed == 0 else np.nan, failure_bound_lower=low,
                failure_bound_upper=high, monte_carlo_se=np.sqrt(low*(1-low)/N_PERMUTATIONS) if failed == 0 else np.nan))
    write_csv(pd.DataFrame(summary), OUT / "permutation_summary.csv")
    write_json({"seed": SEED, "bit_generator": rng.bit_generator.__class__.__name__,
                "n_permutations": N_PERMUTATIONS, "species_order": species_order,
                "permutation_array_sha256": permutation_hash,
                "model": "primary_count_cap_30", "starts": [0.1, 1.0, 0.0],
                "workers": workers, "seconds": time.monotonic()-start, "failed": failed,
                "first_pass_failed": int(table.first_pass_converged.ne(True).sum()),
                "refinement_attempted": int(table.refinement_attempted.sum()),
                "refinement_trigger": "First pass fails the existing optimizer-success and projected-gradient/KKT criterion",
                "first_pass_options": {"ftol": 1e-11, "gtol": 1e-7, "maxiter": 1000},
                "refinement_options": REFINEMENT_OPTIONS,
                "kkt_tolerance_unchanged": 1e-5, "boundary_tolerance_unchanged": 1e-8,
                "optimization_diagnostics": optimization_path.name,
                "optimization_diagnostics_sha256": sha256(optimization_path.read_bytes()).hexdigest(),
                "null": "Whole mass/AR/PF vectors exchange across species labels; phylogenetic trait signal is not preserved",
                "exact_original_permutation_settings_recovered": False}, OUT / "permutation_metadata.json")


def manifest():
    paths = [HERE / "PROTOCOL_JA.md", HERE / "before_fit_freeze.json", HERE / "prepare.py", HERE / "model.py", HERE / "run.py",
             *sorted((HERE / "inputs").glob("*")), *sorted(OUT.glob("*"))]
    for name in ("verify.py", "NUMERICAL_NOTES_JA.md", "RESULTS_JA.md"):
        if (HERE / name).exists():
            paths.append(HERE / name)
    paths.extend([HERE.parent / "README_JA.md", HERE.parent / "reported_capture_result.json"])
    write_json({"created_utc": datetime.now(timezone.utc).isoformat(), "freeze_commit": "187e9b0874047588357bcd07d382759adb95a4b5",
                "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
                "files": {str(path.relative_to(ROOT)): sha256(path.read_bytes()).hexdigest() for path in paths if path.name != "manifest.json"}}, OUT / "manifest.json")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--stage", choices=["observed", "permutations", "all"], default="all")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    OUT.mkdir(exist_ok=True)
    with threadpool_limits(limits=1):
        if args.stage in ("observed", "all"):
            observed()
        if args.stage in ("permutations", "all"):
            permutations(args.workers)
        manifest()
