#!/usr/bin/env python3
"""Independent pre-fit review of the frozen two-block comparison.

Reads source inputs, design, contract and executable source only.  It never
opens posterior, prediction or score files.  Scaling, predictor matrices,
taxonomic purges and the joint density are reconstructed independently of the
v15 preparer and model adapter.  No posterior fit is performed by this script.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import datetime as dt
import hashlib
import importlib.util
import json
import math
import sqlite3
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
V14 = HERE.parent / "v14"
V13_SOURCE_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V14_DESIGN_SHA = "f15aa47be0c7815151f3924af1ca8dcf0af4744ca4a0fd14e1615e71e3b99a60"
PARENT_HEAD = "ba7fc41f1cbe2160e4202adf981993fb5a293f43"
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
DIET = ["det_inv", "det_vend", "det_vect", "det_vfish", "det_vunk", "det_scav",
        "det_fruit", "det_nect", "det_seed", "det_plantother"]
BLOCKS = {"DW": [0, 1, 2, 3], "DA": [4]}
SCENARIOS = {"nominal_6_7": (6, 7), "ratio_1": (1, 1), "ratio_5_7": (5, 7)}
MODES = ["leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera"]
PRESERVED = ["cohort", "data_file", "full_fit_tag", "cohort_definition", "cohort_roster_sha256",
             "input_pins", "numerical_universe", "covariance", "priors", "sampling",
             "diagnostic_gate", "scoring", "diet_definition", "trait_columns", "response",
             "common_hierarchy", "folds", "unsupported_folds", "support",
             "full_scaling_for_prior_or_full_fit_only"]
JOB_FIELDS = ["tag", "train_pair_ids", "test_pair_ids", "fold_ids", "modes", "scaling",
              "train_roster_sha256", "test_roster_sha256"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_json(path):
    return json.loads(Path(path).read_text())


def read_csv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def import_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def exact_array(left, right, message):
    left, right = np.asarray(left), np.asarray(right)
    require(left.shape == right.shape and np.array_equal(left, right), message)


def independent_scaling(rows, train_ids):
    by_id = {r["pair_id"]: r for r in rows}
    train = [by_id[p] for p in train_ids]
    keys = sorted({r["taxon_key"] for r in train})
    by_key = {r["taxon_key"]: r for r in train}
    matrix = np.array([[float(by_key[k][t]) for t in TRAITS] for k in keys])
    plant = np.array([float(by_key[k]["plant_diet_fraction"]) for k in keys])
    mean, sd = matrix.mean(0), matrix.std(0)
    pm, ps = float(plant.mean()), float(plant.std())
    require(np.isfinite(matrix).all() and (sd > 1e-10).all() and ps > 1e-10,
            "Nonfinite or constant frozen predictor")
    all_x = np.array([[float(r[t]) for t in TRAITS] for r in rows])
    all_p = np.array([float(r["plant_diet_fraction"]) for r in rows])
    scaled = (all_x - mean) / sd
    diet_scaled = (all_p - pm) / ps
    saved = dict(trait_mean=mean.tolist(), trait_sd=sd.tolist(),
                 trait_scaling_keys=keys, plant_fraction_mean=pm, plant_fraction_sd=ps,
                 forest_scaling_landscapes=sorted({r["landscape_id"] for r in train}))
    unique_x = np.column_stack([(matrix - mean) / sd, (plant - pm) / ps])
    diagnostics = {}
    for label, indices in {"D": [5], "DW": [0, 1, 2, 3, 5], "DA": [4, 5],
                           "TD": [0, 1, 2, 3, 4, 5]}.items():
        design = np.column_stack([np.ones(len(keys)), unique_x[:, indices]])
        rank = int(np.linalg.matrix_rank(design))
        require(rank == design.shape[1], "Frozen predictor design lost rank: " + label)
        diagnostics[label] = dict(columns=int(design.shape[1]), rank=rank,
                                  condition_number=float(np.linalg.cond(design)))
    return saved, scaled, diet_scaled, dict(unique_training_taxa=len(keys),
            minimum_trait_sd=float(sd.min()), plant_fraction_sd=ps, models=diagnostics)


def review_inputs(args, old, design):
    for name in PRESERVED:
        require(design[name] == old[name], "Preserved design changed: " + name)
    require(len(design["jobs"]) == len(old["jobs"]) == 35, "Expected 35 common CV training jobs")
    jobs = {j["tag"]: j for j in design["jobs"]}
    require(len(jobs) == 35 and set(jobs) == {j["tag"] for j in old["jobs"]}, "Job identity changed")
    for job in old["jobs"]:
        require(jobs[job["tag"]]["models"] == list(BLOCKS), "CV job model roster is not DW/DA")
        for name in JOB_FIELDS:
            require(jobs[job["tag"]][name] == job[name], "Training job changed: " + name)
    for name, digest in old["input_pins"].items():
        require(Path(name).name == name and sha(args.original_input_dir / name) == digest,
                "Original source bytes changed: " + name)
    for name, digest in old["output_pins"].items():
        require(Path(name).name == name and sha(args.v13_input_dir / name) == digest,
                "Frozen v13 prepared input bytes changed: " + name)
    source = args.v13_input_dir / old["data_file"]
    require(sha(source) == old["output_pins"][old["data_file"]], "v13 cohort CSV hash differs")
    rows = read_csv(source)
    archive = read_csv(args.original_input_dir / "pair_decisions_v09.csv")
    by_archive_id = {r["pair_id"]: r for r in archive}
    require(len(archive) == len(by_archive_id) == 729, "Original source row identity differs")
    require(rows == [by_archive_id[p] for p in old["numerical_universe"]["pair_ids"]],
            "Frozen 109 cohort rows differ from original source archive")
    by_id = {r["pair_id"]: r for r in rows}
    by_key = {r["taxon_key"]: r for r in rows}
    require(len(rows) == len(by_id) == 109 and len(by_key) == 24, "Cohort size changed")
    # This opens only the archived input database in SQLite read-only mode.
    db_path = (args.original_input_dir / "BatVerticalDB_v0.9_design.sqlite").resolve()
    with sqlite3.connect(db_path.as_uri() + "?mode=ro", uri=True) as connection:
        source_values = {(a, b, c): float(d) for a, b, c, d in connection.execute(
            "SELECT taxon_key,source,source_field,numeric_value FROM trait_source_values "
            "WHERE numeric_value IS NOT NULL AND numeric_value != ''")}
    equalities = 0
    for key, row in by_key.items():
        for name in ["FL", "LD3", "LD5", "AR", "PF"]:
            require(float(row[name]) == source_values[key, "jdf", name], "JDF source value changed")
            equalities += 1
        values = [math.log(float(row["FL"])), math.log(float(row["LD3"]) / float(row["FL"])),
                  math.log(float(row["LD5"]) / float(row["FL"])), math.log(float(row["AR"])),
                  math.log(float(row["PF"]))]
        require(np.allclose(values, [float(row[t]) for t in TRAITS], rtol=0, atol=1e-12),
                "Source trait transform changed")
        for name in DIET:
            require(float(row[name]) == source_values[key, "functional", name], "Diet source value changed")
            equalities += 1
        diet = np.array([float(row[t]) for t in DIET])
        require(np.isfinite(diet).all() and ((diet >= 0) & (diet <= 100)).all()
                and abs(float(diet.sum()) - 100) < 1e-12, "Diet composition invalid")
        require(float(row["plant_diet_fraction"]) == float(diet[6:10].sum()) / 100,
                "Plant fraction transform changed")
    for row in rows:
        require(all(row[t] == by_key[row["taxon_key"]][t] for t in [*TRAITS, *DIET]),
                "Taxon trait or diet values differ between observations")
    full = dict(tag=old["full_fit_tag"], train_pair_ids=[r["pair_id"] for r in rows],
                test_pair_ids=[r["pair_id"] for r in rows], modes=[], fold_ids=[],
                scaling=old["full_scaling_for_prior_or_full_fit_only"])
    roster_jobs = [full, *sorted(old["jobs"], key=lambda j: j["tag"])]
    scales, rank_rows, max_scale_error = {}, [], 0.0
    for job in roster_jobs:
        scale, X, P, diagnostic = independent_scaling(rows, job["train_pair_ids"])
        frozen = job["scaling"]
        for name in ["trait_scaling_keys", "forest_scaling_landscapes"]:
            require(scale[name] == frozen[name], "Frozen scaling roster changed: " + name)
        for name in ["trait_mean", "trait_sd", "plant_fraction_mean", "plant_fraction_sd"]:
            error = float(np.max(np.abs(np.asarray(scale[name]) - np.asarray(frozen[name]))))
            max_scale_error = max(max_scale_error, error)
            require(error < 1e-12, "Frozen train-only mean/SD changed: " + name)
        scales[job["tag"]] = (scale, X, P)
        rank_rows.append(dict(tag=job["tag"], **diagnostic))
    fold_counts = {mode: dict(candidate=0, supported=0, test_rows=0, forests=set()) for mode in MODES}
    for fold in old["folds"]:
        train = [by_id[p] for p in fold["train_pair_ids"]]
        test = [by_id[p] for p in fold["test_pair_ids"]]
        require(not set(fold["train_pair_ids"]) & set(fold["test_pair_ids"]), "Train/test row overlap")
        require(all(r["landscape_id"] != fold["held_landscape"] for r in train), "Held forest leaked")
        if fold["mode"] == MODES[1]:
            require(not {r["taxon_key"] for r in train} & set(fold["held_panel_taxon_keys"]),
                    "Held species leaked")
        if fold["mode"] == MODES[2]:
            require(not {r["genus"] for r in train} & set(fold["held_panel_genera"]), "Held genus leaked")
        report = fold_counts[fold["mode"]]
        report["candidate"] += 1
        if fold["support_eligible"]:
            require(len({r["landscape_id"] for r in train}) >= 5 and
                    len({r["taxon_key"] for r in train}) >= 8 and
                    len({r["genus"] for r in train}) >= 5 and
                    len({r["taxon_key"] for r in test}) >= 2, "Frozen cardinality floor failed")
            report["supported"] += 1
            report["test_rows"] += len(test)
            report["forests"].add(fold["held_landscape"])
    for mode, expected in zip(MODES, [(15, 15, 109, 13), (15, 13, 73, 11), (15, 13, 73, 11)]):
        report = fold_counts[mode]
        report["forests"] = sorted(report["forests"])
        require((report["candidate"], report["supported"], report["test_rows"], len(report["forests"]))
                == expected, "Frozen fold support changed")
    keys = sorted(by_key)
    matrix = np.array([[float(by_key[k][t]) for t in [*TRAITS, "plant_diet_fraction"]] for k in keys])
    report = dict(original_source_files_verified=len(old["input_pins"]), source_scalar_equalities=equalities,
                  source_rows=109, taxon_keys=24, forests=13, max_frozen_scaling_error=max_scale_error,
                  candidate_folds=45, supported_folds=41, unique_cv_training_sets=35,
                  fold_support=fold_counts, all_fold_taxonomic_purges_verified=True,
                  all_supported_cardinality_floors_verified=True, train_designs=rank_rows,
                  full_unique_taxon_correlation_columns=[*TRAITS, "plant_diet_fraction"],
                  full_unique_taxon_correlation_matrix=np.corrcoef(matrix, rowvar=False).tolist())
    return rows, roster_jobs, scales, report


def review_metadata(args, old, design, rows):
    expected_contrasts = [
        ("wing_beyond_acoustics_and_diet", "DA", "TD", "primary"),
        ("acoustics_beyond_wing_and_diet", "DW", "TD", "primary"),
        ("wing_beyond_diet", "D", "DW", "secondary"),
        ("acoustics_beyond_diet", "D", "DA", "secondary"),
    ]
    require([(r["name"], r["previous_model"], r["added_model"], r["role"])
             for r in design["contrasts"]] == expected_contrasts, "Frozen block contrast definitions differ")
    counts = design["counts"]
    for name, expected in {"planned_cv_fits": 210, "planned_full_fits": 6, "planned_total_fits": 216,
                           "models_per_training_job": 2, "scenarios": 3, "reused_fits": 0}.items():
        require(counts[name] == expected, "Wrong fit census: " + name)
    require(counts["cohort"] == old["counts"]["cohort"], "Cohort census changed")
    blocks = design["trait_blocks"]
    for name, expected in {"primary_mode": MODES[2], "primary_score": "posterior_mixture_log_score",
                           "secondary_score": "fraction_MAE", "primary_group": "all_forests",
                           "reference_models": ["D", "TD"], "all_full_fits_required_before_any_cv": 6,
                           "total_new_fits": 216, "refit_all_scenarios": True, "posterior_reuse": False,
                           "posterior_arrays_used_for_initialization": False,
                           "common_original_five_column_training_scalers": True,
                           "drop_column_by_refitting_not_posterior_zeroing": True,
                           "correlated_blocks_not_additive_partition": True,
                           "outcome_based_choice_of_effort": False, "seed_prefix": "BatV15|"}.items():
        require(blocks[name] == expected, "Wrong scientific or execution policy: " + name)
    for label, indices in BLOCKS.items():
        definition = design["model_definitions"][label]
        require(definition["diet"] is True and definition["traits"] is True and
                definition["active_trait_indices"] == indices and
                definition["active_trait_columns"] == [TRAITS[i] for i in indices],
                "Model definition differs: " + label)
    by_id = {r["pair_id"]: r for r in rows}
    affected = sorted(r["pair_id"] for r in rows if r["landscape_id"] == "Guaribas_SEMA3")
    require(blocks["overlay_pair_ids"] == affected, "Overlay row identities changed")
    records = {r["scenario_id"]: r for r in blocks["scenarios"]}
    require(len(blocks["scenarios"]) == len(records) == 3 and set(records) == set(SCENARIOS),
            "Scenario records missing or duplicated")
    for sid, (numerator, denominator) in SCENARIOS.items():
        record = records[sid]
        changed = [] if sid == "nominal_6_7" else affected
        require(record["ratio_numerator"] == numerator and record["ratio_denominator"] == denominator
                and record["effort_ratio"] == numerator / denominator, "Effort ratio definition differs")
        require(record["overlay_pair_ids"] == affected and record["changed_pair_ids"] == changed,
                "Overlay/changed-row distinction differs")
        expected = np.array([math.log(numerator / denominator) if r["pair_id"] in affected
                             else float(r["log_effort_offset"]) for r in rows], dtype="<f8")
        require(record["offset_vector_sha256"] == hashlib.sha256(expected.tobytes()).hexdigest(),
                "Offset vector digest differs")
        require(record["log_effort_offset"] == math.log(numerator / denominator) and
                record["offset_delta_from_nominal"] == math.log(numerator / denominator) - math.log(6 / 7),
                "Effort log transform differs")
    for name, digest in design["v15_output_pins"].items():
        require(Path(name).name == name and sha(args.prepared_dir / name) == digest,
                "v15 audit table bytes differ: " + name)
    members = read_csv(args.prepared_dir / "model_block_membership.csv")
    require(len(members) == 10 and len({(r["model"], r["trait_column"]) for r in members}) == 10,
            "Expected ten unique model/trait inclusion rows")
    for row in members:
        index = int(row["original_trait_index"])
        require(row["trait_column"] == TRAITS[index] and row["included"] == str(index in BLOCKS[row["model"]])
                and row["plant_fraction_included"] == "True", "Model membership table differs")
    census = read_csv(args.prepared_dir / "job_offset_census.csv")
    require(len(census) == 105 and len({(r["scenario_id"], r["tag"]) for r in census}) == 105,
            "Expected 105 unique scenario/job census rows")
    jobs = {j["tag"]: j for j in old["jobs"]}
    for row in census:
        job = jobs[row["tag"]]
        changed = set() if row["scenario_id"] == "nominal_6_7" else set(affected)
        require(row["scenario_id"] in SCENARIOS, "Unknown census scenario")
        train_count = len(changed.intersection(job["train_pair_ids"]))
        test_count = len(changed.intersection(job["test_pair_ids"]))
        require(int(row["train_changed_rows"]) == train_count and int(row["test_changed_rows"]) == test_count
                and row["likelihood_affected"] == str(bool(train_count)) and row["fit_policy"] == "NEW_FULL_REFIT",
                "Training/test offset impact census differs")
    overlays = read_csv(args.prepared_dir / "effort_overlay.csv")
    require(len(overlays) == 24 and len({(r["scenario_id"], r["pair_id"]) for r in overlays}) == 24,
            "Expected 24 unique scenario/overlay rows")
    for row in overlays:
        numerator, denominator = SCENARIOS[row["scenario_id"]]
        require(row["pair_id"] in affected and by_id[row["pair_id"]]["landscape_id"] == row["landscape_id"],
                "Overlay source identity differs")
        require(float(row["scenario_effort_ratio"]) == numerator / denominator and
                float(row["scenario_log_effort_offset"]) == math.log(numerator / denominator) and
                row["numerical_offset_changed"] == str(row["scenario_id"] != "nominal_6_7") and
                row["archived_source_row_modified"] == "False", "Overlay metadata differs")
    return dict(frozen_contrasts_verified=len(expected_contrasts), block_membership_rows_verified=len(members),
                scenario_job_impact_rows_verified=len(census), effort_overlay_rows_verified=len(overlays),
                source_rows_and_scenarios_unmodified=True)


def fixture(label, index):
    shift = float(index)
    beta5 = np.array([0.16, -0.09, 0.11, 0.04, -0.13]) * (1 - 1.9 * shift)
    return dict(alpha=np.array(0.17 - 0.54 * shift), sigma_landscape=np.array(0.61 + 0.12 * shift),
                sigma_phylo=np.array(0.49 + 0.08 * shift), sigma_species=np.array(0.27 + 0.06 * shift),
                z_landscape=np.linspace(-0.63, 0.71, 13) * (1 - 1.7 * shift),
                z_phylo=0.5 * np.sin(np.arange(24) * 0.27 + 0.3 * shift),
                z_species=0.4 * np.cos(np.arange(24) * 0.41 - 0.2 * shift),
                beta=beta5[BLOCKS[label]], theta_diet=np.array(0.23 - 0.52 * shift),
                rho=np.array(0.19 + 0.13 * shift))


def review_model(args, old, design, rows, jobs, scales):
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from numpyro.infer.util import log_density
    from scipy.special import expit
    from scipy.stats import betabinom, beta as beta_distribution, halfnorm, norm

    producer = import_path("batv15_independent_v13", V13 / "run_expansion_models.py")
    adapter = import_path("batv15_independent_adapter", args.runner)
    base = producer.load_base(load_json(V13 / "CONTRACT.json"))
    nominal = producer.load_data(args.original_input_dir, old)
    producer.validate_jobs(nominal, old)
    ids = [r["pair_id"] for r in rows]
    keys = sorted({r["taxon_key"] for r in rows})
    forests = sorted({r["landscape_id"] for r in rows})
    si = np.array([keys.index(r["taxon_key"]) for r in rows])
    fi = np.array([forests.index(r["landscape_id"]) for r in rows])
    with np.load(args.original_input_dir / "phylogeny_JDF29_verified.npz", allow_pickle=False) as archive:
        names = [str(v) for v in archive["names"]]
        indices = [names.index(k) for k in keys]
        K = np.asarray(archive["cov"], dtype=np.float64)[np.ix_(indices, indices)]
    exact_array(K, nominal["K"], "K24 is not the same named principal submatrix")
    chol = np.linalg.cholesky(K)
    U = np.array([int(float(r["upper_count"])) for r in rows])
    N = U + np.array([int(float(r["lower_count"])) for r in rows])
    original_offset = np.array([float(r["log_effort_offset"]) for r in rows])
    guaribas = [i for i, r in enumerate(rows) if r["landscape_id"] == "Guaribas_SEMA3"]
    require(len(guaribas) == 8, "Expected eight Guaribas overlay rows")
    require(np.all(original_offset[guaribas] == math.log(6 / 7)), "Original Guaribas ratio changed")
    compiled = {}
    for label in BLOCKS:
        model = adapter.make_model(label, base, runner=producer)
        def target(values, *arguments, model=model):
            value, trace = log_density(model, arguments, {}, values)
            return value, trace["eta"]["value"]
        compiled[label] = jax.jit(target)
    seeds = []
    for job in jobs:
        kind = "full" if job["tag"] == old["full_fit_tag"] else "cv"
        for label in BLOCKS:
            fit_key = f"{kind}_{label}_{job['tag']}"
            attempt_seeds = []
            for attempt in [0, 1]:
                seed_label = fit_key + "|attempt" + str(attempt)
                expected_seed = int.from_bytes(hashlib.sha256(("BatV15|" + seed_label).encode()).digest()[:4],
                                               "little") % 2147483647
                require(adapter.seed(seed_label) == expected_seed, "v15 attempt seed formula differs")
                attempt_seeds.append(expected_seed)
            seeds.append(dict(fit_key=fit_key, attempt_seeds=attempt_seeds, common_across_scenarios=True))
    checks, masking, offsets = [], [], []
    max_eta_error, max_joint_error = 0.0, 0.0
    for sid, (numerator, denominator) in SCENARIOS.items():
        data = adapter.load_scenario_data(args.original_input_dir, design, sid, runner=producer)
        expected_offset = original_offset.copy()
        expected_offset[guaribas] = math.log(numerator / denominator)
        exact_array(data["offset"], expected_offset, "Scenario offset differs: " + sid)
        for name in ["rows", "ids", "keys", "forests"]:
            require(data[name] == nominal[name], "Scenario source identity changed: " + name)
        for name in ["x", "plant", "U", "N", "K", "chol", "si", "fi"]:
            exact_array(data[name], nominal[name], "Non-offset scenario array changed: " + name)
        offsets.append(dict(scenario_id=sid, effort_ratio=numerator / denominator,
                            changed_rows=int(np.count_nonzero(expected_offset != original_offset)),
                            overlay_rows=len(guaribas), offset_vector_sha256=hashlib.sha256(
                                np.asarray(expected_offset, dtype="<f8").tobytes()).hexdigest()))
        for job in jobs:
            scale, X, P = scales[job["tag"]]
            arguments, actual_scale = producer.transform(data, job["train_pair_ids"])
            require(actual_scale == scale, "Adapter transform scaling differs from independent source reconstruction")
            exact_array(arguments[0], X, "Model standardized trait array differs")
            exact_array(arguments[1], P, "Model standardized diet array differs")
            mask = np.array([p in set(job["train_pair_ids"]) for p in ids])
            expected = (X, P, expected_offset, np.where(mask, N, 0), np.where(mask, U, 0), mask, si, fi, chol)
            for index, (actual, wanted) in enumerate(zip(arguments, expected)):
                exact_array(actual, wanted, "Model argument differs: " + str(index))
            if sid == "nominal_6_7" and not mask.all():
                altered = dict(data, U=np.asarray(data["U"]).copy(), N=np.asarray(data["N"]).copy())
                altered["U"][~mask] += 500
                altered["N"][~mask] += 1100
                alternate_arguments, alternate_scale = producer.transform(altered, job["train_pair_ids"])
                require(alternate_scale == actual_scale, "Held-out counts entered scaling")
                for actual, alternate in zip(arguments, alternate_arguments):
                    exact_array(actual, alternate, "Held-out U/N mutation changed sampler input")
                masking.append(dict(tag=job["tag"], held_rows=int((~mask).sum()),
                                    source_U_and_N_mutation_invariant=True))
            for label, trait_indices in BLOCKS.items():
                eta_errors, joint_errors = [], []
                for fixture_index in [0, 1]:
                    v = fixture(label, fixture_index)
                    eta = expected_offset + v["alpha"] + v["sigma_landscape"] * v["z_landscape"][fi]
                    eta += (v["sigma_phylo"] * (chol @ v["z_phylo"]) + v["sigma_species"] * v["z_species"])[si]
                    eta += X[:, trait_indices] @ v["beta"] + v["theta_diet"] * P
                    kappa = (1 - float(v["rho"])) / float(v["rho"])
                    probability = expit(eta[mask])
                    likelihood = float(betabinom.logpmf(U[mask], N[mask], probability * kappa,
                                                       (1 - probability) * kappa).sum())
                    prior = float(norm.logpdf(v["alpha"], loc=0, scale=2))
                    for name in ["sigma_landscape", "sigma_phylo", "sigma_species"]:
                        prior += float(halfnorm.logpdf(v[name], scale=1))
                    for name in ["z_landscape", "z_phylo", "z_species", "beta", "theta_diet"]:
                        prior += float(norm.logpdf(v[name], loc=0, scale=1).sum())
                    prior += float(beta_distribution.logpdf(v["rho"], a=1, b=4))
                    joint, actual_eta = compiled[label]({k: jnp.asarray(x) for k, x in v.items()}, *arguments)
                    eta_error = float(np.max(np.abs(np.asarray(actual_eta) - eta)))
                    joint_error = abs(float(joint) - (prior + likelihood))
                    require(eta_error < 2e-12, "Independent predictor and adapter differ")
                    require(joint_error < 2e-8, "Independent SciPy joint density and adapter differ")
                    eta_errors.append(eta_error)
                    joint_errors.append(joint_error)
                max_eta_error = max(max_eta_error, *eta_errors)
                max_joint_error = max(max_joint_error, *joint_errors)
                checks.append(dict(scenario_id=sid, model=label, tag=job["tag"],
                                   trait_coefficient_count=len(trait_indices), fixed_nonzero_fixtures=2,
                                   independent_eta_max_error=max(eta_errors),
                                   independent_joint_density_max_error=max(joint_errors)))
    require(len(checks) == 216 and len(masking) == 35, "Pre-fit numerical review is incomplete")
    return dict(planned_fresh_fits=216, planned_fresh_full_fits=6, planned_fresh_cv_fits=210,
                numerical_checks=checks, fixed_fixtures_per_check=2, masking_controls=masking,
                offsets=offsets, seed_checks=seeds, maximum_independent_eta_error=max_eta_error,
                maximum_independent_scipy_joint_density_error=max_joint_error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original-input-dir", type=Path, required=True)
    parser.add_argument("--v13-input-dir", type=Path, required=True)
    parser.add_argument("--v14-input-dir", type=Path, required=True)
    parser.add_argument("--prepared-dir", type=Path, required=True)
    parser.add_argument("--runner", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=HERE / "PREFIT_REVIEW.json")
    args = parser.parse_args()
    old_path = args.v13_input_dir / "design_manifest.json"
    design_path = args.prepared_dir / "design_manifest.json"
    require(sha(old_path) == V13_DESIGN_SHA, "Pinned v13 design differs")
    require(sha(args.v14_input_dir / "design_manifest.json") == V14_DESIGN_SHA, "Pinned v14 design differs")
    require(sha(V13 / "run_expansion_models.py") == V13_SOURCE_SHA, "Pinned v13 source differs")
    require(sha(V13 / "CONTRACT.json") == V13_CONTRACT_SHA, "Pinned v13 contract differs")
    old, design = load_json(old_path), load_json(design_path)
    require(design["schema_version"] == "batverticaldb_v15_trait_blocks_design_v1", "Wrong v15 schema")
    require(design["status"] == "PRE_FIT_TRAIT_BLOCK_ABLATION_FROZEN", "Design not frozen pre-fit")
    require(design["source_head_before_v15"] == PARENT_HEAD, "v14 parent head differs")
    require(set(design["models"]) == set(BLOCKS), "Only DW and DA are new planned fits")
    blocks = design["trait_blocks"]
    require(blocks["model_trait_indices"] == BLOCKS, "Trait subset indices differ")
    require(blocks["model_trait_columns"] == {label: [TRAITS[i] for i in indices]
                                              for label, indices in BLOCKS.items()}, "Trait subset names differ")
    require(blocks["scenario_ids"] == list(SCENARIOS), "Scenario roster/order differs")
    require(blocks["seed_policy"] == "same_v15_fit_key_attempt_seeds", "Seed policy differs")
    rows, jobs, scales, input_review = review_inputs(args, old, design)
    metadata_review = review_metadata(args, old, design, rows)
    model_review = review_model(args, old, design, rows, jobs, scales)
    review = dict(status="PASS_INDEPENDENT_PREFIT_BLOCK_REVIEW", created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  reviewer_code_sha256=sha(__file__), runner_code_sha256=sha(args.runner),
                  design_manifest_sha256=sha(design_path), v13_design_sha256=V13_DESIGN_SHA,
                  v14_design_sha256=V14_DESIGN_SHA, v13_source_sha256=V13_SOURCE_SHA,
                  source_parent_head=PARENT_HEAD, **input_review, **metadata_review, **model_review,
                  source_rows_changed=0, fitted_any_model=False, posterior_files_read=0,
                  prediction_files_read=0, predictive_score_files_read=0,
                  prior_observation_exposure=True, new_independent_ecological_holdout=False,
                  frozen_reference_models=["D", "TD"],
                  predictor_definition={
                      "DW": "Diet plus log forearm length (linear size proxy), two digit/forearm ratios and reported AR",
                      "DA": "Diet plus reported peak frequency only",
                      "trait_source": "Pinned JDF: Castillo skeletal measurements, Conenna reported AR/PF",
                      "not_measured_here": "Physical wing loading, flight performance, local resources and detection probability"},
                  existing_analysis_position={
                      "searched": "Current pinned repository tree and consolidation v01-v14",
                      "same_count_model_block_ablation_found": False,
                      "related_designs": [
                          "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JDF29_PROTOCOL_20261205.md",
                          "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence/JOINT_DIGIT_FREQUENCY_PROTOCOL_20261205.md"],
                      "difference": "Those earlier designs use other rosters, Jeffreys pair contrasts, ridge and vegetation interactions; they are not this 109-row diet-adjusted beta-binomial block comparison.",
                      "other_branches_exhaustively_searched": False},
                  interpretation_limits=[
                      "Two conditional block gains do not generally add to the joint TD minus D gain.",
                      "Four morphology/size coefficients versus one PF coefficient are different information budgets and prior predictive widths; corresponding Normal(0,1) priors are preserved.",
                      "Correlated morphology, PF and diet prevent unique mechanistic or causal attribution.",
                      "A gain interval including zero does not establish no information, equivalence or biological irrelevance.",
                      "Three effort scenarios are alternative source assumptions, not independent replications or values to select by performance.",
                      "Primary proper log score and secondary MAE are reported for all three modes; genus focus was chosen after previous results.",
                      "Recorded upper-capture allocation is not detection-corrected occupancy, true height or flight performance.",
                      "Numerical rank and passing computational diagnostics do not establish coefficient identifiability or ecological transportability.",
                      "Reused D/TD fits are frozen references, not newly replicated fits; all 216 DW/DA fits are new."])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(review, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({name: review[name] for name in ["status", "source_rows", "source_scalar_equalities",
                     "max_frozen_scaling_error", "planned_fresh_fits", "maximum_independent_eta_error",
                     "maximum_independent_scipy_joint_density_error", "posterior_files_read",
                     "predictive_score_files_read"]}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
