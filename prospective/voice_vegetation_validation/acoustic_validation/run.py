"""Execute the pre-fit-frozen acoustic transfer analysis and forest permutations.

No model is fitted or observation file read on import.  The complete before-fit
hash map is checked before any outcome is loaded.  This runner keeps the capture
REML implementation unchanged and adds region-specific fixed trait slopes only.

Run from any directory: python path/to/acoustic_validation/run.py
"""

from argparse import ArgumentParser
from dataclasses import replace
from datetime import datetime, timezone
from hashlib import sha256
from itertools import permutations, product
from pathlib import Path
import importlib.util
import json
import platform
import sys
import time

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MODEL_PATH = HERE.parent / "capture_reproduction/model.py"
NODE_PATH = ROOT / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/node_ages.npz"
TARGET = "log_PF_x_U"
REGION_TERMS = ("log_mass_x_Europe", "log_AR_x_Europe", "log_PF_x_Europe")
REGION_FORESTS = {
    "Europe": ("Aargau", "Bavarian"),
    "Neotropics": ("Amana", "BDFFP", "Nouragues"),
}
REFINEMENT = {"ftol": 1e-14, "gtol": 1e-8, "maxiter": 2000}
PERMUTATION_TOLERANCE = 1e-10


def clean(value):
    if isinstance(value, np.ndarray):
        return clean(value.tolist())
    if isinstance(value, np.generic):
        return clean(value.item())
    if isinstance(value, dict):
        return {key: clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def write_json(value, path):
    path.write_text(json.dumps(clean(value), ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def write_csv(rows, path):
    pd.DataFrame(rows).to_csv(path, index=False, float_format="%.17g", lineterminator="\n")


def verify_freeze():
    snapshot = HERE / "before_fit_freeze.json"
    freeze = json.loads(snapshot.read_text())
    files = freeze["files"]
    required = [Path(__file__).resolve(), MODEL_PATH, NODE_PATH,
                HERE / "inputs/panel.csv", HERE / "inputs/sites.csv"]
    missing = [str(path.relative_to(ROOT)) for path in required if str(path.relative_to(ROOT)) not in files]
    if missing:
        raise ValueError(f"Before-fit hash map omits required dependencies: {missing}")
    for relative, expected in files.items():
        path = ROOT / relative
        if Path(relative).is_absolute() or ".." in Path(relative).parts:
            raise ValueError(f"Before-fit path must be repository-relative: {relative}")
        expected = expected["sha256"] if isinstance(expected, dict) else expected
        actual = sha256(path.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"Before-fit source changed: {relative}: {actual} != {expected}")
    return freeze, sha256(snapshot.read_bytes()).hexdigest()


def load_model():
    spec = importlib.util.spec_from_file_location("frozen_capture_for_acoustic", MODEL_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def augment_region(data, panel):
    """Append three projected trait-by-Europe terms in canonical model order.

    Neither the response, kernel, existing six columns, nor any scale changes.
    The region main effect is already removed by the forest-condition contrasts.
    """
    ordered = panel.iloc[data.input_row_order].reset_index(drop=True)
    if not np.array_equal(ordered.species.to_numpy(), data.row_species):
        raise ValueError("Region rows are not aligned with canonical species order")
    if not np.array_equal(ordered.forest.to_numpy(), data.row_forest):
        raise ValueError("Region rows are not aligned with canonical forest order")
    if not ordered.region.isin(REGION_FORESTS).all():
        raise ValueError("Every modeled row needs Europe or Neotropics region")
    europe = ordered.region.eq("Europe").to_numpy(dtype=float)
    extra = data.transform @ (data.full_traits * europe[:, None])
    design = np.column_stack((data.X, extra))
    metadata = dict(data.metadata, region_adjusted=True,
                    fixed_columns=design.shape[1], fixed_rank=int(np.linalg.matrix_rank(design)),
                    region_terms=list(REGION_TERMS),
                    unweighted_design_condition_number=float(np.linalg.cond(design)))
    return replace(data, X=design, coefficient_names=tuple(data.coefficient_names) + REGION_TERMS,
                   metadata=metadata)


def build_data(model, panel, kernel, names, cap, region_adjusted):
    data = model.build(panel, kernel, count_cap=cap, species_order=names)
    if region_adjusted:
        return augment_region(data, panel)
    metadata = dict(data.metadata, region_adjusted=False,
                    unweighted_design_condition_number=float(np.linalg.cond(data.X)))
    return replace(data, metadata=metadata)


def fit_with_refinement(model, data):
    """Try the fixed default once; use one fixed strict retry after a failure.

    Every pass keeps all three starting-point attempts, including unsuccessful
    ones.  No failed fit is dropped from permutation denominators or manifests.
    """
    passes = []
    first = None
    try:
        first = model.fit(data)
        passes.append({"pass": "default", "options": {}, "result": first})
    except Exception as error:
        passes.append({"pass": "default", "options": {},
                       "error": f"{type(error).__name__}: {error}"})
    selected, selected_pass = first, "default" if first is not None else None
    refinement_attempted = first is None or not first["converged"]
    if refinement_attempted:
        try:
            refined = model.fit(data, **REFINEMENT)
            passes.append({"pass": "strict", "options": REFINEMENT, "result": refined})
            selected, selected_pass = refined, "strict"
        except Exception as error:
            passes.append({"pass": "strict", "options": REFINEMENT,
                           "error": f"{type(error).__name__}: {error}"})
    return {
        "converged": bool(selected is not None and selected["converged"]),
        "selected_pass": selected_pass,
        "refinement_attempted": refinement_attempted,
        "design": data.metadata,
        "fit": selected,
        "passes": passes,
    }


def execute_fit(model, panel, kernel, names, cap, region_adjusted):
    started = time.monotonic()
    try:
        data = build_data(model, panel, kernel, names, cap, region_adjusted)
        result = fit_with_refinement(model, data)
    except Exception as error:
        result = {"converged": False, "selected_pass": None, "refinement_attempted": False,
                  "design": None, "fit": None, "passes": [],
                  "build_error": f"{type(error).__name__}: {error}"}
    result["seconds"] = time.monotonic() - started
    return result


def observed_specs(panel):
    yield "primary", panel, 30, False
    yield "region_adjusted", panel, 30, True
    yield "uncapped_region_adjusted", panel, None, True
    for forest in sorted(panel.forest.unique()):
        yield "omit_forest_" + forest + "_region_adjusted", panel.loc[panel.forest.ne(forest)].copy(), 30, True
    yield "new_forests_only_region_adjusted", panel.loc[~panel.forest.isin(("Amana", "BDFFP"))].copy(), 30, True


def forest_assignments(panel):
    """All twelve region-preserving vegetation assignments, identity included."""
    site = panel[["forest", "region", "zU_forests"]].drop_duplicates()
    if site.forest.duplicated().any() or len(site) != 5:
        raise ValueError("Expected one fixed standardized U per each of five forests")
    for region, expected in REGION_FORESTS.items():
        actual = set(site.loc[site.region.eq(region), "forest"])
        if actual != set(expected):
            raise ValueError(f"Unexpected forests in {region}: {actual}")
    u = site.set_index("forest").zU_forests.to_dict()
    orders = [tuple(permutations(forests)) for forests in REGION_FORESTS.values()]
    all_forests = sum(REGION_FORESTS.values(), ())
    for index, donor_sets in enumerate(product(*orders)):
        donors = sum(donor_sets, ())
        mapping = dict(zip(all_forests, donors))
        assigned = {forest: u[donor] for forest, donor in mapping.items()}
        yield index, mapping, assigned, all(mapping[f] == f for f in all_forests)


def permutation_summary(variant, records, observed):
    """Complete-enumeration p and explicit failure bounds, never dropped draws."""
    fit = observed["fit"]
    observed_ok = observed["converged"] and fit is not None
    z = fit["coefficients"][TARGET]["wald_z"] if observed_ok else None
    selected = [r for r in records if r["variant"] == variant]
    if len(selected) != 12:
        raise ValueError("Each model must retain all 12 forest assignments")
    good = [r for r in selected if r["result"]["converged"]]
    failed = len(selected) - len(good)
    summaries = []
    for statistic in ("negative_wald_z", "absolute_wald_z_descriptive"):
        exceed = None
        if observed_ok:
            values = [r["result"]["fit"]["coefficients"][TARGET]["wald_z"] for r in good]
            if statistic == "negative_wald_z":
                exceed = sum(value <= z + PERMUTATION_TOLERANCE for value in values)
            else:
                exceed = sum(abs(value) >= abs(z) - PERMUTATION_TOLERANCE for value in values)
        low = exceed / 12 if exceed is not None else None
        high = (exceed + failed) / 12 if exceed is not None else None
        summaries.append({
            "analysis": variant, "term": TARGET, "statistic": statistic,
            "observed_z": z, "observed_converged": observed_ok,
            "assignments": 12, "converged_assignments": len(good), "failed_assignments": failed,
            "exceedances_converged": exceed,
            "permutation_p": low if observed_ok and failed == 0 else None,
            "failure_bound_lower": low, "failure_bound_upper": high,
            "minimum_attainable_p": 1 / 12, "identity_included": True,
            "comparison_tolerance": PERMUTATION_TOLERANCE,
            "formula": "exceedances / 12; complete enumeration, no Monte Carlo plus-one correction",
        })
    return summaries


def run(output):
    freeze, freeze_sha = verify_freeze()
    output.mkdir(parents=True, exist_ok=True)
    started_utc = datetime.now(timezone.utc).isoformat()
    model = load_model()
    panel = pd.read_csv(HERE / "inputs/panel.csv")
    sites = pd.read_csv(HERE / "inputs/sites.csv")
    if len(panel) != 36 or panel.species.nunique() != 21 or panel.forest.nunique() != 5:
        raise ValueError("The prepared acoustic primary cohort changed")
    if set(sites.forest) != set(panel.forest) or sites.forest.duplicated().any():
        raise ValueError("The prepared site roster does not match the cohort")
    with np.load(NODE_PATH, allow_pickle=False) as z:
        names, ages = z["names"].astype(str), z["ages_ma"]
        if ages.shape != (20, 126, 126):
            raise ValueError("Unexpected source phylogeny dimensions")
        kernel = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    observed, coefficient_rows, diagnostic_rows = {}, [], []
    assignments, permuted = [], []
    with threadpool_limits(limits=1):
        for label, selected, cap, adjusted in observed_specs(panel):
            result = execute_fit(model, selected, kernel, names, cap, adjusted)
            observed[label] = result
            fit = result["fit"]
            if fit is not None:
                coefficient_rows.extend(dict(analysis=label, term=term, converged=result["converged"], **value)
                                        for term, value in fit["coefficients"].items())
            diagnostic_rows.append({"analysis": label, "converged": result["converged"],
                                    "selected_pass": result["selected_pass"],
                                    "refinement_attempted": result["refinement_attempted"],
                                    **(result["design"] or {}),
                                    **({"objective": fit["objective"],
                                        "max_projected_gradient": fit["max_projected_gradient"],
                                        **fit["variance_components"]} if fit is not None else {}),
                                    "error": result.get("build_error", "")})
            write_json(observed, output / "observed_fits.json")
            print(json.dumps(clean({"analysis": label, "converged": result["converged"],
                                    "call_x_vegetation": fit["coefficients"][TARGET] if fit is not None else None})), flush=True)
        write_csv(coefficient_rows, output / "coefficients.csv")
        write_csv(diagnostic_rows, output / "diagnostics.csv")
        for index, mapping, u, identity in forest_assignments(panel):
            for receiver, donor in mapping.items():
                assignments.append({"assignment": index, "identity": identity, "forest": receiver,
                                    "region": next(r for r, fs in REGION_FORESTS.items() if receiver in fs),
                                    "vegetation_donor_forest": donor, "assigned_zU_forests": u[receiver]})
            changed = panel.copy()
            changed["zU_forests"] = changed.forest.map(u)
            for variant, adjusted in (("primary", False), ("region_adjusted", True)):
                result = execute_fit(model, changed, kernel, names, 30, adjusted)
                record = {"assignment": index, "identity": identity, "variant": variant,
                          "vegetation_donors": mapping, "result": result}
                permuted.append(record)
                write_json(permuted, output / "permutation_fits.json")
            print(json.dumps({"forest_assignment_completed": index + 1, "total": 12,
                              "failed_so_far": sum(not r["result"]["converged"] for r in permuted)}), flush=True)

    if len(observed) != 9 or len(permuted) != 24:
        raise RuntimeError("Incomplete pre-specified fit set")
    write_csv(assignments, output / "permutation_assignments.csv")
    summaries = []
    for variant in ("primary", "region_adjusted"):
        summaries.extend(permutation_summary(variant, permuted, observed[variant]))
    write_csv(summaries, output / "permutation_summary.csv")
    identity_checks = []
    for record in permuted:
        if not record["identity"]:
            continue
        before, after = observed[record["variant"]], record["result"]
        comparable = before["converged"] and after["converged"]
        difference = float(np.max(np.abs(np.array(before["fit"]["beta"]) - np.array(after["fit"]["beta"])))) if comparable else None
        identity_checks.append({"analysis": record["variant"], "both_converged": comparable,
                                "max_beta_difference": difference,
                                "passed": comparable and difference < 1e-8})
    failures = {
        "observed": [label for label, result in observed.items() if not result["converged"]],
        "permuted": [{"assignment": r["assignment"], "variant": r["variant"]} for r in permuted if not r["result"]["converged"]],
    }
    technical_pass = not failures["observed"] and not failures["permuted"] and all(c["passed"] for c in identity_checks)
    decision = {
        "technical_status": "PASS_ALL_FITS_CONVERGED" if technical_pass else "NUMERICAL_FAILURES_OR_IDENTITY_MISMATCH",
        "ecological_confirmation": "NOT_AUTOMATICALLY_ASSIGNED",
        "target": TARGET, "directional_prediction": "negative",
        "observed_models": list(observed), "observed_fit_count": len(observed),
        "permutation_fit_count": len(permuted), "failures": failures,
        "identity_checks": identity_checks,
        "permutation_unit": "forest vegetation label within Europe or Neotropics",
        "permutation_null": "Within-region vegetation-label exchangeability; not a conditional frequency-only null",
        "permutation_minimum_p": 1 / 12,
        "permutation_resolution_allows_p_below_005": False,
        "scope": "Cross-method and species-pool transfer of observed upper/lower recording ratios",
        "matched_capture_model_fitted": False,
        "limits": [
            "Only five forest-level vegetation values; species rows are not additional forests",
            "Amana and BDFFP also occur in the capture panel",
            "Trait sources and disjoint species pools align with region",
            "Recording detections/minutes are not independent animal counts",
            "Nouragues upper detector is above the canopy",
            "Acoustic detection and biological habitat use are not separated",
        ],
    }
    write_json(decision, output / "decision.json")
    manifest = {
        "started_utc": started_utc, "completed_utc": datetime.now(timezone.utc).isoformat(),
        "before_fit_freeze_sha256": freeze_sha, "before_fit_snapshot": freeze,
        "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
        "threads": 1, "refinement_policy": REFINEMENT,
        "model_sha256": sha256(MODEL_PATH.read_bytes()).hexdigest(),
        "runner_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "files": {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(output.iterdir())
                  if p.is_file() and p.name != "manifest.json"},
        "technical_status": decision["technical_status"],
    }
    write_json(manifest, output / "manifest.json")
    print(json.dumps(clean(decision)), flush=True)
    return technical_pass


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE / "outputs")
    arguments = parser.parse_args()
    if not run(arguments.output):
        raise SystemExit(2)
