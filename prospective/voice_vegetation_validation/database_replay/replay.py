"""Replay the frozen capture model from the supplied vertical-use database.

Run: python prospective/voice_vegetation_validation/database_replay/replay.py

The ZIP is an immutable input. Its builder is never executed. Raw counts and
source-specific traits are read from its CSV tables after SQLite equivalence is
checked. The full 20-tree NPZ is an explicit, hash-locked repository dependency.
Only primary and uncapped observed models are fitted. Existing permutation
draws are re-counted, not fitted again, after input/design equivalence passes.
"""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path, PurePosixPath
import importlib.util
import json
import platform
import sqlite3
import sys
import tempfile
import zipfile

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits

import audit_capture_db

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FROZEN = HERE.parent / "capture_reproduction"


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
    path.write_text(json.dumps(clean(value), indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def database_integrity(db_dir):
    """Compare every CSV cell with SQLite, normalizing absent text to blank.

    The original SQLite uses no declared foreign keys, so PRAGMA
    foreign_key_check alone would not establish relational integrity.
    """
    checks = []
    uri = (db_dir / "batter_vertical_db_v1.sqlite").as_uri() + "?mode=ro"
    with sqlite3.connect(uri, uri=True) as con:
        status = con.execute("PRAGMA integrity_check").fetchone()[0]
        assert status == "ok", status
        tables = [r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table' ORDER BY name")]
        declared_fks = 0
        for name in tables:
            assert name.replace("_", "").isalnum()
            csv = pd.read_csv(db_dir / f"{name}.csv")
            sql = pd.read_sql_query(f'SELECT * FROM "{name}"', con)
            assert list(csv.columns) == list(sql.columns) and len(csv) == len(sql)
            info = con.execute(f'PRAGMA table_info("{name}")').fetchall()
            max_delta = 0.0
            blank_null_cells = 0
            for _, col, kind, *_ in info:
                if kind in ("REAL", "INTEGER"):
                    a, b = csv[col].to_numpy(dtype=float), sql[col].to_numpy(dtype=float)
                    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10, equal_nan=True)
                    finite = np.isfinite(a) & np.isfinite(b)
                    if finite.any():
                        max_delta = max(max_delta, float(np.max(np.abs(a[finite] - b[finite]))))
                else:
                    blank_null_cells += int(((csv[col].isna() & sql[col].eq("")) |
                                             (sql[col].isna() & csv[col].eq(""))).sum())
                    assert csv[col].fillna("").astype(str).equals(sql[col].fillna("").astype(str)), (name, col)
            declared_fks += len(con.execute(f'PRAGMA foreign_key_list("{name}")').fetchall())
            checks.append(dict(table=name, rows=len(csv), status="PASS", max_numeric_difference=max_delta,
                               empty_text_null_normalizations=blank_null_cells))
    return {"sqlite_integrity": status, "csv_sqlite_tables": checks,
            "declared_foreign_keys": declared_fks,
            "note": "Text blanks and nulls are equivalent for these CSV exports; numeric values use atol=1e-10."}


def run(archive, output):
    output.mkdir(parents=True, exist_ok=True)
    lock = json.loads((HERE / "source_lock.json").read_text())
    assert sha256(archive.read_bytes()).hexdigest() == lock["archive_sha256"], "Unexpected database ZIP"
    for name, expected in lock["source_files"].items():
        assert sha256((ROOT / name).read_bytes()).hexdigest() == expected, f"Changed frozen dependency: {name}"

    with tempfile.TemporaryDirectory(prefix="batter_db_replay_") as temporary:
        db_dir = Path(temporary)
        members = []
        with zipfile.ZipFile(archive) as z:
            for info in z.infolist():
                p = PurePosixPath(info.filename)
                assert len(p.parts) == 1 and not p.is_absolute() and not info.is_dir()
                assert p.name not in (".", "..")
                contents = z.read(info.filename)
                (db_dir / p.name).write_bytes(contents)
                members.append(dict(name=p.name, bytes=len(contents), sha256=sha256(contents).hexdigest()))
        integrity = database_integrity(db_dir)
        audit_capture_db.audit(db_dir, ROOT, output)
        sources = pd.read_csv(db_dir / "sources.csv").set_index("source_id")
        node_file = ROOT / sources.loc["node_ages", "path"]
        assert sha256(node_file.read_bytes()).hexdigest() == sources.loc["node_ages", "sha256"]
        with np.load(node_file, allow_pickle=False) as z:
            names, ages = z["names"].astype(str), z["ages_ma"]
            K = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)

    # Load the existing model only after checking its exact SHA256.
    spec = importlib.util.spec_from_file_location("capture_frozen_model", FROZEN / "model.py")
    model = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = model
    spec.loader.exec_module(model)
    panel = pd.read_csv(output / "db_reconstructed_capture_inputs.csv")
    reference_panel = pd.read_csv(FROZEN / "inputs/capture_panel.csv")
    reference_fits = json.loads((FROZEN / "outputs/observed_fits.json").read_text())
    fits, comparisons, array_checks = {}, [], []
    with threadpool_limits(limits=1):
        for label, cap in (("primary", 30), ("uncapped", None)):
            data = model.build(panel, K, count_cap=cap, species_order=names)
            reference_data = model.build(reference_panel, K, count_cap=cap)
            for name in ("y", "X", "base", "kernels", "transform", "full_y", "full_v", "full_traits", "full_vegetation"):
                a, b = getattr(data, name), getattr(reference_data, name)
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)
                array_checks.append(dict(analysis=label, array=name, shape=list(a.shape),
                                         max_abs_difference=float(np.max(np.abs(a - b)))))
            assert np.array_equal(data.row_species, reference_data.row_species)
            assert np.array_equal(data.row_forest, reference_data.row_forest)
            assert np.array_equal(data.row_condition, reference_data.row_condition)
            fit = model.fit(data)
            assert fit["converged"] and fit["kkt_pass"], f"Nonconverged {label} fit"
            fits[label] = {**fit, "design": data.metadata}
            for term, values in fit["coefficients"].items():
                before = reference_fits[label]["coefficients"][term]
                for field in ("estimate", "se", "wald_p", "ci95_lower", "ci95_upper"):
                    difference = values[field] - before[field]
                    assert abs(difference) < 1e-7, (label, term, field, difference)
                    comparisons.append(dict(analysis=label, term=term, field=field,
                                            archived=before[field], replayed=values[field], difference=difference))
            for name in ("beta_covariance", "variance_components", "objective"):
                a, b = fit[name], reference_fits[label][name]
                if isinstance(a, dict):
                    a, b = list(a.values()), list(b.values())
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-7)
            print(json.dumps({"analysis": label, "converged": fit["converged"],
                              "call_x_vegetation": clean(fit["coefficients"]["log_PF_x_U"])}), flush=True)

    # Re-count the locked draws only; this is NOT a new permutation model run.
    draws = pd.read_csv(FROZEN / "outputs/permutation_draws.csv.gz")
    archived_summary = pd.read_csv(FROZEN / "outputs/permutation_summary.csv")
    assert len(draws) == 4999 and draws.converged.all()
    recount = []
    for term, values in fits["primary"]["coefficients"].items():
        for statistic, suffix, observed in (("abs_wald_z", "_z", values["wald_z"]),
                                            ("abs_beta_secondary", "_beta", values["estimate"])):
            distances = draws[term + suffix].abs() - abs(observed)
            # Guard against changes close enough to alter exceedances.
            old_observed = reference_fits["primary"]["coefficients"][term]["wald_z" if suffix == "_z" else "estimate"]
            assert distances.abs().min() > abs(observed - old_observed) + 1e-10
            exceed = int((distances >= 0).sum())
            p = (exceed + 1) / (len(draws) + 1)
            ref = archived_summary[(archived_summary.term == term) & (archived_summary.statistic == statistic)].iloc[0]
            assert exceed == ref.exceedances_converged and abs(p - ref.permutation_p) < 1e-12
            recount.append(dict(term=term, statistic=statistic, observed=observed, permutations=len(draws),
                                exceedances=exceed, permutation_p=p,
                                minimum_distance_from_threshold=float(distances.abs().min()),
                                procedure="recount_archived_draws_no_new_permutation_fits"))

    write_json(fits, output / "replayed_fits.json")
    pd.DataFrame(comparisons).to_csv(output / "coefficient_comparison.csv", index=False, float_format="%.17g")
    pd.DataFrame(recount).to_csv(output / "permutation_recount.csv", index=False, float_format="%.17g")
    report = {
        "status": "PASS_FROZEN_MODEL_REPLAY_FROM_DATABASE",
        "historical_plus_084_minus_052": "NOT_REPRODUCED_BY_THIS_MODEL",
        "input_archive_sha256": lock["archive_sha256"], "members": members,
        "frozen_reference_commit": lock["frozen_reference_commit"],
        "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
        "database_integrity": integrity,
        "cohort": {"rows": len(panel), "species": panel.species.nunique(), "forests": panel.forest.nunique(),
                   "panels": panel[["forest", "condition"]].drop_duplicates().shape[0], "captures": int(panel.records.sum())},
        "array_comparisons": array_checks,
        "max_fit_comparison_difference": max(abs(r["difference"]) for r in comparisons),
        "fits_executed": ["primary", "uncapped"],
        "permutation_action": "Recounted 4999 archived draws after model-data equivalence; no new permutation fits.",
        "acoustic_outcome_models_fitted": False,
        "external_to_db_dependency": {"path": str(node_file.relative_to(ROOT)), "purpose": "Full 20-tree age matrices required for exact K"},
    }
    write_json(report, output / "replay_verification.json")
    print(json.dumps({"status": report["status"], "cohort": clean(report["cohort"]),
                      "max_fit_comparison_difference": report["max_fit_comparison_difference"]}), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=HERE / "inputs/batter_vertical_db_v1.zip")
    parser.add_argument("--output", type=Path, default=HERE / "outputs")
    args = parser.parse_args()
    run(args.archive, args.output)
