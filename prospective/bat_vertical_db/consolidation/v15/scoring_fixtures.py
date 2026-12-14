#!/usr/bin/env python3
"""Targeted v15 numerical-risk fixtures; no ecological performance is estimated.

Tests cover the new 4/1 coefficient mapping, independently reconstructed PMF,
frozen D/TD reference extraction, paired weighted aggregation, exact sign counts
at floating-point zero, and refusal to release an incomplete 216-fit roster.
Synthetic posterior arrays are temporary and are never released as fitted data.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace

import arviz as az
import numpy as np
from scipy.special import expit

HERE = Path(__file__).resolve().parent


def load(name):
    spec = importlib.util.spec_from_file_location("fixture_" + name, HERE / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(args):
    score, verify = load("summarize_trait_blocks"), load("verify_trait_blocks")
    common = dict(input_dir=args.input_dir, design_manifest=HERE / "design_manifest.json", contract=HERE / "CONTRACT.json",
                  producer=HERE / "run_trait_blocks.py", v12_readback_dir=HERE.parent / "v12/readback",
                  v13_readback_dir=HERE.parent / "v13/readback", v14_readback_dir=HERE.parent / "v14/readback")
    setup = SimpleNamespace(**common)
    primary, base, cases, design, contract, proof = score.contexts(setup)
    independent, ibase, icases, _, _, iproof = verify.contexts(setup)
    assert proof == iproof
    positive, negative, numerical = [], [], {}

    def reject(name, call):
        try:
            call()
        except (ValueError, KeyError, AssertionError) as error:
            negative.append(dict(name=name, rejected=True, error_type=type(error).__name__, reason=str(error)))
        else:
            raise AssertionError("Mutation was not rejected: " + name)

    def dump_tables(root, tables):
        for name, rows in tables.items():
            independent.write_csv(root / name, rows)

    reference = score.baseline_predictions(setup, base)
    assert len(reference) == 2184
    positive.append("frozen_2184_reference_rows_and_dual_receipt_hash_chains")
    with tempfile.TemporaryDirectory(prefix="batv15_scoring_fixture_") as temp:
        temp = Path(temp)
        setup.readback_dir = setup.out_dir = temp / "readback"
        setup.readback_dir.mkdir()
        # These copied score vectors exercise aggregation only. They are not
        # samples, fitted predictions, or new empirical performance estimates.
        synthetic = []
        for row in reference:
            replacement = "DW" if row["model"] == "D" else "DA"
            synthetic.append(dict(row, model=replacement,
                fit_key=row["fit_key"].replace("_" + row["model"] + "_", "_" + replacement + "_")))
        summaries, tables = score.aggregate(synthetic, reference, base, setup)
        tables["reference_row_predictions.csv"] = reference
        dump_tables(setup.readback_dir, tables)
        restored = verify.reference_rows(independent, ibase, setup)
        summary = dict(scenario_results=summaries)
        aggregate = verify.verify_aggregates(independent, ibase, synthetic, restored, setup.readback_dir, summary, setup)
        positive.append("all_108_new_27_frozen_contrasts_and_840_forest_tables_with_exact_hierarchical_weights")
        perturbed = copy.deepcopy(synthetic)
        for row in perturbed:
            if row["model"] == "DA":
                row["log_predictive_density"] += 1e-14
        perturbed_aggregate = verify.verify_aggregates(independent, ibase, perturbed, restored, setup.readback_dir, summary, setup)
        audit = perturbed_aggregate["discrete_sign_validation"]
        assert audit["raw_independent_count_field_disagreements"] > 0
        assert audit["continuous_tolerance_changed"] is False
        positive.append("roundoff_only_zero_sign_changes_audited_without_tolerance_relaxation_or_rounding")
        numerical["roundoff_sign_audit"] = audit

        def broken_table(name, mutate, reason):
            rows = copy.deepcopy(tables[name])
            mutate(rows)
            independent.write_csv(setup.readback_dir / name, rows)
            try:
                reject(reason, lambda: verify.verify_aggregates(independent, ibase, synthetic, restored,
                                                                setup.readback_dir, summary, setup))
            finally:
                independent.write_csv(setup.readback_dir / name, tables[name])

        field = "logscore_gain_zero_landscapes"
        broken_table("model_comparison.csv", lambda rr: rr[0].update({field: rr[0][field] + 1}), "integer_sign_count_plus_one")
        broken_table("model_comparison.csv", lambda rr: rr[0].update({field: rr[0][field] + .5}), "fractional_sign_count")
        broken_table("per_landscape_comparisons.csv", lambda rr: rr[0].update(logscore_gain=rr[0]["logscore_gain"] + 1e-12),
                     "local_delta_tampering_below_continuous_tolerance")
        broken_table("model_scores.csv", lambda rr: rr[0].update(log_predictive_density=rr[0]["log_predictive_density"] + .01),
                     "model_mean_tampering")
        broken_table("model_comparison.csv", lambda rr: rr.pop(), "missing_planned_contrast")
        altered_reference = copy.deepcopy(reference)
        altered_reference[0]["final_row_weight"] += 1e-15
        independent.write_csv(setup.readback_dir / "reference_row_predictions.csv", altered_reference)
        reject("reference_weight_changed_below_continuous_tolerance", lambda: verify.reference_rows(independent, ibase, setup))
        independent.write_csv(setup.readback_dir / "reference_row_predictions.csv", reference)

        result = temp / "results"
        scenario = "ratio_5_7"
        directory = result / scenario / "fits"
        directory.mkdir(parents=True)
        tag = "502c3a442b1c48db"  # unseen forest + genus, training-only scaler
        ctx, ictx = cases[scenario], icases[scenario]
        rng = np.random.default_rng(20261215)
        shape = (4, 1000)
        for model in score.NEW_MODELS:
            key = f"cv_{model}_{tag}"
            expected, ispec = ctx["expected"][key], ictx["specs"][key]
            scaler = independent.scale(ictx["rows"], expected["train_pair_ids"])
            arrays = {"alpha": rng.normal(0, .3, shape), "rho": rng.beta(2, 8, shape),
                      "theta_diet": rng.normal(.1, .15, shape),
                      "beta": rng.normal(.1, .15, (*shape, len(score.ACTIVE[model]))),
                      "z_landscape": rng.normal(0, .3, (*shape, 13)),
                      "z_phylo": rng.normal(0, .3, (*shape, 24)),
                      "z_species": rng.normal(0, .3, (*shape, 24))}
            for name in ("sigma_landscape", "sigma_phylo", "sigma_species"):
                arrays[name] = np.exp(rng.normal(-1, .15, shape))
            # Slow observation-by-observation reference algebra uses each
            # selected original column explicitly, separate from both readers.
            latent = []
            for pid in ictx["ids"]:
                row = ictx["rows"][pid]
                ti, fi = ictx["keys"].index(row["taxon_key"]), ictx["forests"].index(row["landscape_id"])
                phylo = sum(ictx["chol"][ti, j] * arrays["z_phylo"][..., j] for j in range(24))
                eta = (float(row["log_effort_offset"]) + arrays["alpha"]
                       + arrays["sigma_landscape"] * arrays["z_landscape"][..., fi]
                       + arrays["sigma_phylo"] * phylo + arrays["sigma_species"] * arrays["z_species"][..., ti])
                for coefficient, column in enumerate(score.ACTIVE[model]):
                    eta = eta + arrays["beta"][..., coefficient] * ((float(row[score.TRAITS[column]])
                          - scaler["trait_mean"][column]) / scaler["trait_sd"][column])
                eta = eta + arrays["theta_diet"] * ((float(row["plant_diet_fraction"]) - scaler["plant_fraction_mean"])
                                                    / scaler["plant_fraction_sd"])
                latent.append(eta)
            eta_all = np.stack(latent, axis=-1)
            params = az.from_dict(posterior=arrays)
            ranks = az.rhat(params, method="rank")
            bulk, tail = az.ess(params, method="bulk"), az.ess(params, method="tail")
            predictor = az.from_dict(posterior={"eta": eta_all})
            arrays.update(energy=rng.normal(0, 1, shape), diverging=np.zeros(shape, dtype=bool),
                          num_steps=np.full(shape, 15, dtype=np.int64), accept_prob=np.full(shape, .97))
            bfmi = az.bfmi(az.from_dict(posterior={"alpha": arrays["alpha"]}, sample_stats={"energy": arrays["energy"]}))
            diagnostics = dict(max_rhat=max(float(ranks[k].max()) for k in ranks),
                min_bulk_ess=min(float(bulk[k].min()) for k in bulk), min_tail_ess=min(float(tail[k].min()) for k in tail),
                predictive_max_rhat=float(az.rhat(predictor, method="rank")["eta"].max()),
                predictive_min_bulk_ess=float(az.ess(predictor, method="bulk")["eta"].min()),
                predictive_min_tail_ess=float(az.ess(predictor, method="tail")["eta"].min()),
                bfmi_by_chain=bfmi.tolist(), divergences=0, max_treedepth_count=0, mean_accept_prob=.97,
                passed=True, failure_reasons=[])
            assert max(diagnostics["max_rhat"], diagnostics["predictive_max_rhat"]) < 1.01
            test_index = [ictx["ids"].index(p) for p in expected["test_pair_ids"]]
            arrays.update(eta=eta_all[..., test_index], p=expit(eta_all[..., test_index]),
                          test_pair_ids=np.asarray(expected["test_pair_ids"]))
            npz = directory / (key + ".npz")
            np.savez_compressed(npz, **arrays)
            seed = int.from_bytes(hashlib.sha256(("BatV15|" + key + "|attempt0").encode()).digest()[:4], "little") % 2147483647
            attempt = dict(attempt=1, seed=seed, config=score.SCHEDULE[0], diagnostics=diagnostics, elapsed_seconds=0.)
            meta = dict(state="completed", fit_key=key, kind="cv", model=model, posterior_npz=npz.name,
                posterior_npz_sha256=score.sha(npz), diagnostics=diagnostics, attempts=[attempt], versions=contract["runtime_versions"],
                scaling=scaler, taxon_keys=ctx["keys"], landscapes=ctx["forests"], posterior_reused=False,
                sampler_seed_policy="same_v15_fit_key_attempt_seeds", active_trait_indices=list(score.ACTIVE[model]),
                active_trait_columns=[score.TRAITS[j] for j in score.ACTIVE[model]],
                scenario_affected_train_rows=len(set(expected["train_pair_ids"]) & set(ctx["changed_pair_ids"])),
                scenario_affected_test_rows=len(set(expected["test_pair_ids"]) & set(ctx["changed_pair_ids"])),
                synthetic_fixture_only=True, **ctx["pins"],
                **{f: expected[f] for f in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes")},
                **{f: True for f in ("all_24_latent_species", "shared_landscape_effect", "heldout_outcomes_physically_replaced_by_zero",
                                    "fresh_warmup", "all_latent_effects_saved")})
            independent.write_json(directory / (key + ".json"), meta)
            primary_result = score.load_fit(key, ctx, directory, primary)
            assert primary_result["record"]["score_state"] == "valid", primary_result["record"]
            independent_result, _, check = verify.replay_fit(key, ispec, ictx, result / scenario, independent)
            errors = {metric: max(abs(primary_result["scores"][pid][metric] - own[metric])
                                  for pid, own in independent_result.items()) for metric in independent.EXACT_METRICS}
            assert max(errors.values()) < 1e-9
            parameters = score.parameter_rows(dict(meta, kind="full"), arrays, base["helper"])
            assert [p["parameter"] for p in parameters if p["parameter"].startswith("beta[")]
            assert len(parameters) == 6 + len(score.ACTIVE[model])
            numerical[model] = dict(eta_error=check["eta_max_abs_error"], p_error=check["p_max_abs_error"], row_errors=errors,
                                    diagnostics_independently_recomputed=True, beta_dimensions=len(score.ACTIVE[model]))
            bad = copy.deepcopy(meta)
            bad["active_trait_indices"] = [4] if model == "DW" else [0]
            independent.write_json(directory / (key + ".json"), bad)
            reject(model + "_incorrect_active_predictor_metadata", lambda: verify.replay_fit(key, ispec, ictx, result / scenario, independent))
            independent.write_json(directory / (key + ".json"), meta)
        positive.append("DW_four_and_DA_one_column_latent_reconstruction_SciPy_mixture_PMF_and_ArviZ_on_unseen_genus_fold")
        setup.result_dir = result
        setup.out_dir = temp / "incomplete"
        incomplete = score.run(setup)
        assert incomplete["status"] == "INCOMPLETE_STATUS_ONLY_NO_PERFORMANCE_RELEASE"
        assert incomplete["fit_state_counts"] == {"missing": 214, "ready_unscored": 2}
        assert not (setup.out_dir / "row_predictions.csv").exists()
        positive.append("all_216_gate_releases_status_only_when_214_fits_are_missing")
    receipt = dict(status="PASS_TARGETED_V15_SCORING_FIXTURES", fixture_only=True, models_fitted=False,
                   new_ecological_performance_estimated=False, positive_checks=positive, negative_checks=negative,
                   numerical_checks=numerical, aggregate_verification=aggregate,
                   scorer_sha256=score.sha(HERE / "summarize_trait_blocks.py"), verifier_sha256=verify.sha(HERE / "verify_trait_blocks.py"),
                   fixture_sha256=score.sha(__file__), design_manifest_sha256=score.sha(common["design_manifest"]),
                   contract_sha256=score.sha(common["contract"]))
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    independent.write_json(args.receipt, receipt)
    print(json.dumps(dict(status=receipt["status"], positive_checks=len(positive), negative_checks=len(negative),
                         receipt=str(args.receipt))), flush=True)
    return receipt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, default=HERE / "SCORING_FIXTURE_CHECK.json")
    run(parser.parse_args())
