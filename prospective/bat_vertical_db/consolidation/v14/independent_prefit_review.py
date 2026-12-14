#!/usr/bin/env python3
"""Pre-fit audit of Guaribas effort-only sensitivity; never reads fit results.

Source rows, design identities, offset overlays, and the frozen model's density
and gradient are checked against independently constructed expectations. SciPy
provides a separate beta-binomial likelihood-difference calculation.
"""
from __future__ import annotations
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import argparse, csv, datetime as dt, hashlib, importlib.util, json, math
from pathlib import Path
import jax
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
import numpy as np
from numpyro.infer.util import log_density
from scipy.special import expit
from scipy.stats import betabinom

HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
V13_MODEL_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
SCENARIOS = {"ratio_1": (1, 1), "ratio_5_7": (5, 7)}
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
GUARIBAS = "Guaribas_SEMA3"
EXPECTED_UNAFFECTED = {
    "a179b9b8c9bbe60a": "Guaribas forest: test-offset-only",
    "286f34bec2c09523": "Guaribas species: test-offset-only",
    "502c3a442b1c48db": "Guaribas genus: test-offset-only",
    "4a86121badf296e1": "RioDoce genus: unchanged training and test target",
}
PRESERVED_FIELDS = ["models", "model_definitions", "contrasts", "numerical_universe",
    "covariance", "priors", "sampling", "diagnostic_gate", "scoring", "diet_definition",
    "trait_columns", "folds", "jobs", "unsupported_folds", "full_scaling_for_prior_or_full_fit_only", "support"]

def require(ok, message):
    if not ok: raise ValueError(message)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def array_sha(value):
    return hashlib.sha256(np.asarray(value, dtype="<f8").tobytes(order="C")).hexdigest()

def load_json(path):
    return json.loads(Path(path).read_text())

def module_from_path(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def read_rows(path):
    with Path(path).open(newline="") as handle: return list(csv.DictReader(handle))

def compare_array(left, right, name):
    a, b = np.asarray(left), np.asarray(right)
    require(a.shape == b.shape and a.dtype == b.dtype and np.array_equal(a, b),
            "Non-offset numerical data changed: " + name)

def fixture(model, index):
    """Two nonzero latent fixtures fixed without inspecting fitted outcomes."""
    shift = float(index)
    values = dict(alpha=0.17-0.54*shift, sigma_landscape=0.61+0.12*shift,
        sigma_phylo=0.49+0.08*shift, sigma_species=0.27+0.06*shift,
        z_landscape=np.linspace(-0.63, 0.71, 13)*(1-1.7*shift),
        z_phylo=0.5*np.sin(np.arange(24)*0.27+0.3*shift),
        z_species=0.4*np.cos(np.arange(24)*0.41-0.2*shift), rho=0.19+0.13*shift)
    if model in ("T", "TD"):
        values["beta"] = np.array([0.16,-0.09,0.11,0.04,-0.13])*(1-1.9*shift)
    if model in ("D", "TD"): values["theta_diet"] = 0.23-0.52*shift
    return {name: jnp.asarray(value,dtype=jnp.float64) for name,value in values.items()}

def independent_eta(data, train_ids, values, model):
    """Predictor from source fields and unique training keys; not runner transform."""
    by_id = {r["pair_id"]:i for i,r in enumerate(data["rows"])}
    train_ix = [by_id[p] for p in train_ids]
    keys = sorted({data["rows"][i]["taxon_key"] for i in train_ix})
    unique = [next(i for i in train_ix if data["rows"][i]["taxon_key"]==key) for key in keys]
    x = np.array([[float(r[t]) for t in TRAITS] for r in data["rows"]],dtype=np.float64)
    plant = np.array([float(r["plant_diet_fraction"]) for r in data["rows"]],dtype=np.float64)
    x = (x-x[unique].mean(0))/x[unique].std(0)
    plant = (plant-plant[unique].mean())/plant[unique].std()
    v = {name:np.asarray(value) for name,value in values.items()}
    si,fi = np.asarray(data["si"]),np.asarray(data["fi"])
    eta = np.asarray(data["offset"])+v["alpha"]+v["sigma_landscape"]*v["z_landscape"][fi]
    eta += (v["sigma_phylo"]*(np.asarray(data["chol"])@v["z_phylo"])+v["sigma_species"]*v["z_species"])[si]
    if model in ("T","TD"): eta += x@v["beta"]
    if model in ("D","TD"): eta += v["theta_diet"]*plant
    return eta

def expected_likelihood_delta(nominal, scenario, train_ids, values, model):
    ix = [nominal["ids"].index(p) for p in train_ids]
    p0 = expit(independent_eta(nominal,train_ids,values,model)[ix])
    p1 = expit(independent_eta(scenario,train_ids,values,model)[ix])
    rho = float(values["rho"]); kappa = (1-rho)/rho
    u,n = nominal["U"][ix],nominal["N"][ix]
    return float(np.sum(betabinom.logpmf(u,n,p1*kappa,(1-p1)*kappa)
                        -betabinom.logpmf(u,n,p0*kappa,(1-p0)*kappa)))

def tree_max_difference(left,right):
    require(set(left)==set(right),"Gradient parameter set changed")
    return max(float(np.max(np.abs(np.asarray(left[k])-np.asarray(right[k])))) for k in left)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--original-input-dir",type=Path,required=True)
    parser.add_argument("--v13-input-dir",type=Path,required=True)
    parser.add_argument("--prepared-dir",type=Path,required=True)
    parser.add_argument("--runner",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=HERE/"PREFIT_REVIEW.json")
    args = parser.parse_args()
    old_path = args.v13_input_dir/"design_manifest.json"
    design_path = args.prepared_dir/"design_manifest.json"
    require(sha(old_path)==V13_DESIGN_SHA,"Frozen v13 design hash differs")
    require(sha(V13/"run_expansion_models.py")==V13_MODEL_SHA,"Frozen v13 producer differs")
    require(sha(V13/"CONTRACT.json")==V13_CONTRACT_SHA,"Frozen v13 contract differs")
    old,design = load_json(old_path),load_json(design_path)
    for name in PRESERVED_FIELDS:
        require(design[name]==old[name],"Frozen design component differs: "+name)
    require(design["cohort_roster_sha256"]==old["cohort_roster_sha256"],"Row roster hash differs")
    require(design["input_pins"]==old["input_pins"],"Original input pin set differs")
    for name,digest in old["input_pins"].items():
        require(sha(args.original_input_dir/name)==digest,"Original input byte change: "+name)
    source_csv = args.v13_input_dir/old["data_file"]
    require(design["data_file"]==old["data_file"],"Nominal cohort source filename changed")
    require(sha(source_csv)==old["output_pins"][old["data_file"]],"Nominal cohort source bytes changed")
    source_rows = read_rows(source_csv)
    require(len(source_rows)==109,"Expected 109 unchanged source rows")
    archive = read_rows(args.original_input_dir/"pair_decisions_v09.csv")
    by_id = {r["pair_id"]:r for r in archive}
    require(len(archive)==len(by_id)==729,"Original observation archive identity differs")
    require(source_rows==[by_id[p] for p in design["numerical_universe"]["pair_ids"]],
            "The nominal cohort differs from the unchanged archived source rows")
    # Prepared v14 carries overlays; original rows remain in the pinned v09 input.
    for name,digest in design["v14_output_pins"].items():
        require(sha(args.prepared_dir/name)==digest,"Prepared overlay audit bytes changed: "+name)
    require(len(read_rows(args.prepared_dir/"effort_overlay.csv"))==16,"Expected sixteen scenario overlays")
    require(len(read_rows(args.prepared_dir/"job_offset_census.csv"))==35,"Expected thirty-five job audit rows")
    affected_ids = sorted(r["pair_id"] for r in source_rows if r["landscape_id"]==GUARIBAS)
    require(len(affected_ids)==8,"Expected exactly eight Guaribas rows")
    affected_set = set(affected_ids)
    affected = sorted(j["tag"] for j in old["jobs"] if affected_set.intersection(j["train_pair_ids"]))
    unaffected = sorted(j["tag"] for j in old["jobs"] if not affected_set.intersection(j["train_pair_ids"]))
    require(len(affected)==31 and unaffected==sorted(EXPECTED_UNAFFECTED),"Likelihood impact census differs")
    sensitivity = design["effort_sensitivity"]
    require(sensitivity["landscape_id"]==GUARIBAS,"Wrong source forest")
    require(sensitivity["scenario_ids"]==list(SCENARIOS),"Scenario roster/order differs")
    require(sensitivity["changed_pair_ids"]==affected_ids,"Affected row roster differs")
    require(sorted(sensitivity["affected_cv_job_tags"])==affected
            and sorted(sensitivity["unaffected_cv_job_tags"])==unaffected,"Manifest impact census differs")
    require(sensitivity["refit_all_scenarios"] is True and sensitivity["posterior_reuse"] is False,
            "All 288 scenario fits must be fresh; no posterior reuse")
    require(sensitivity["seed_policy"]=="same_v13_fit_key_attempt_seeds","Seed policy differs")
    require(sensitivity["nominal_effort_ratio"]==6/7
            and sensitivity["nominal_log_effort_offset"]==math.log(6/7),"Nominal offset differs")
    records = {r["scenario_id"]:r for r in sensitivity["scenarios"]}
    require(len(records)==len(sensitivity["scenarios"])==2 and set(records)==set(SCENARIOS),
            "Scenario definitions incomplete or duplicated")
    producer = module_from_path("batv14_review_v13",V13/"run_expansion_models.py")
    adapter = module_from_path("batv14_review_adapter",args.runner)
    base = producer.load_base(load_json(V13/"CONTRACT.json"))
    nominal = producer.load_data(args.original_input_dir,old)
    producer.validate_jobs(nominal,old)
    scenarios,offset_records = {},[]
    for sid,(numerator,denominator) in SCENARIOS.items():
        record = records[sid]; ratio = numerator/denominator
        expected_offset = np.asarray(nominal["offset"]).copy()
        indices = [nominal["ids"].index(p) for p in affected_ids]
        expected_offset[indices] = math.log(ratio)
        require(record["ratio_numerator"]==numerator and record["ratio_denominator"]==denominator
                and record["effort_ratio"]==ratio,sid+": ratio definition differs")
        require(record["log_effort_offset"]==math.log(ratio)
                and record["offset_delta_from_nominal"]==math.log(ratio)-math.log(6/7),sid+": log offset differs")
        require(record["changed_pair_ids"]==affected_ids,sid+": changed row roster differs")
        require(record["offset_vector_sha256"]==array_sha(expected_offset),sid+": offset byte vector differs")
        data = adapter.load_scenario_data(args.original_input_dir,design,sid,runner=producer)
        for name in ["rows","ids","keys","forests"]:
            require(data[name]==nominal[name],sid+": source/index changed: "+name)
        for name in ["x","plant","U","N","K","chol","si","fi"]:
            compare_array(data[name],nominal[name],name)
        compare_array(data["offset"],expected_offset,sid+" expected offset")
        changed_ix = np.flatnonzero(data["offset"]!=nominal["offset"])
        require(changed_ix.tolist()==indices,sid+": non-Guaribas offset changed")
        producer.validate_jobs(data,design)
        scenarios[sid] = data
        offset_records.append(dict(scenario_id=sid,ratio=ratio,
            offset_delta_from_nominal=math.log(ratio)-math.log(6/7),changed_row_count=len(changed_ix),
            unchanged_source_fields=sum(len(r) for r in source_rows),offset_vector_sha256=array_sha(data["offset"])))

    full = dict(tag="all109",train_pair_ids=nominal["ids"],test_pair_ids=nominal["ids"],fold_ids=[],modes=[])
    jobs = [full,*sorted(old["jobs"],key=lambda j:j["tag"])]
    compiled = {}
    for model in ["B","T","D","TD"]:
        model_fn = producer.make_model(model,base)
        def target(values,*model_args,model_fn=model_fn):
            return log_density(model_fn,model_args,{},values)[0]
        compiled[model] = jax.jit(jax.value_and_grad(target))

    checks,max_manual_error = [],0.0
    for job in jobs:
        nominal_args,nominal_scaling = producer.transform(nominal,job["train_pair_ids"])
        train_guaribas = sorted(affected_set.intersection(job["train_pair_ids"]))
        for sid,data in scenarios.items():
            scenario_args,scaling = producer.transform(data,job["train_pair_ids"])
            require(scaling==nominal_scaling,"Train-only scaling changed")
            for i in [0,1,3,4,5,6,7,8]:
                compare_array(scenario_args[i],nominal_args[i],"model argument "+str(i))
            mask = np.asarray(scenario_args[5])
            require((np.asarray(scenario_args[3])[~mask]==0).all()
                    and (np.asarray(scenario_args[4])[~mask]==0).all(),"Test counts/totals not zeroed")
            if not train_guaribas:
                require(np.array_equal(np.asarray(scenario_args[2])[mask],np.asarray(nominal_args[2])[mask]),
                        "Offset changed within an allegedly unaffected training likelihood")
            for model in ["B","T","D","TD"]:
                density_deltas,gradient_deltas,manual_errors = [],[],[]
                for fixture_index in [0,1]:
                    values = fixture(model,fixture_index)
                    value0,grad0 = compiled[model](values,*nominal_args)
                    value1,grad1 = compiled[model](values,*scenario_args)
                    delta = float(value1-value0)
                    gradient_delta = tree_max_difference(grad0,grad1)
                    expected = expected_likelihood_delta(nominal,data,job["train_pair_ids"],values,model)
                    error = abs(delta-expected)
                    require(error<2e-9,"SciPy/producer likelihood delta mismatch")
                    if not train_guaribas:
                        require(delta==0.0 and gradient_delta==0.0 and expected==0.0,
                                "An untrained source offset changed posterior density or gradient")
                    density_deltas.append(delta); gradient_deltas.append(gradient_delta)
                    manual_errors.append(error); max_manual_error = max(max_manual_error,error)
                if train_guaribas:
                    require(max(abs(x) for x in density_deltas)>1e-8 and max(gradient_deltas)>1e-8,
                            "Affected source did not change target at either fixed fixture")
                test_guaribas = sorted(affected_set.intersection(job["test_pair_ids"]))
                if job["tag"] in EXPECTED_UNAFFECTED:
                    for fixture_index in [0,1]:
                        values = fixture(model,fixture_index)
                        eta0 = independent_eta(nominal,job["train_pair_ids"],values,model)
                        eta1 = independent_eta(data,job["train_pair_ids"],values,model)
                        ix = [nominal["ids"].index(p) for p in job["test_pair_ids"]]
                        expected_delta = np.array([records[sid]["offset_delta_from_nominal"] if p in affected_set else 0.0
                                                   for p in job["test_pair_ids"]])
                        require(np.allclose((eta1-eta0)[ix],expected_delta,rtol=0,atol=2e-15),
                                "Held-out predictor direct offset change differs")
                        if not test_guaribas:
                            require(np.array_equal(eta1[ix],eta0[ix]),"RioDoce genus exact-null predictor changed")
                checks.append(dict(scenario_id=sid,model=model,tag=job["tag"],
                    kind="full" if job["tag"]=="all109" else "cv",
                    guaribas_train_rows=len(train_guaribas),guaribas_test_rows=len(test_guaribas),
                    independent_scipy_density_delta_max_error=max(manual_errors),
                    fixture_density_deltas=density_deltas,fixture_gradient_max_differences=gradient_deltas,
                    posterior_target_identical=(not bool(train_guaribas)),
                    direct_test_offset_only=(not bool(train_guaribas) and bool(test_guaribas)),
                    training_and_test_unchanged=(not bool(train_guaribas) and not bool(test_guaribas))))

    seed_checks = []
    for job in jobs:
        kind = "full" if job["tag"]=="all109" else "cv"
        for model in ["B","T","D","TD"]:
            key = f"{kind}_{model}_{job['tag']}"
            seeds = []
            for attempt in [0,1]:
                label = key+"|attempt"+str(attempt)
                expected = int.from_bytes(hashlib.sha256(("BatV13|"+label).encode()).digest()[:4],"little")%2147483647
                require(producer.seed(label)==expected,"Frozen seed function differs")
                seeds.append(expected)
            seed_checks.append(dict(fit_key=key,attempt_seeds=seeds))
    require(len(checks)==288 and len(seed_checks)==144,"Pre-fit fit census incomplete")
    review = dict(status="PASS_PREFIT_STRUCTURE_AND_LIKELIHOOD",
        created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        reviewer_code_sha256=sha(__file__),adapter_code_sha256=sha(args.runner),
        design_manifest_sha256=sha(design_path),v13_design_sha256=V13_DESIGN_SHA,
        v13_model_sha256=V13_MODEL_SHA,v13_contract_sha256=V13_CONTRACT_SHA,
        preserved_design_components=PRESERVED_FIELDS,original_input_files_verified=len(old["input_pins"]),
        source_rows=109,changed_source_fields=0,forest_count=13,taxon_keys=24,
        candidate_folds=45,supported_folds=41,unique_cv_training_sets=35,
        affected_cv_training_sets=31,unaffected_cv_training_sets=4,
        planned_fresh_full_fits=8,planned_fresh_cv_fits=280,planned_total_fresh_fits=288,
        posterior_reuse=False,offsets=offset_records,unchanged_likelihood_controls=EXPECTED_UNAFFECTED,
        numerical_check_count=len(checks),latent_fixtures_per_check=2,
        scipy_density_delta_max_absolute_error=max_manual_error,
        numerical_checks=checks,same_v13_seed_readback=seed_checks,
        model_fitted=False,posterior_files_read=0,predictive_score_files_read=0,
        limitations=[
            "Both ratios are alternative source interpretations, not corrections established as true.",
            "Same random seeds do not guarantee a formal Monte Carlo coupling or bitwise identity across runtimes.",
            "Identical posterior targets are proved here; fresh MCMC numerical equality is a separate check.",
            "Forest bootstrap intervals are descriptive and do not include all source or Monte Carlo uncertainty.",
            "Previously exposed observations are used; no new independent ecological holdout.",
        ])
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(review,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print(json.dumps({key:review[key] for key in ["status","source_rows","changed_source_fields",
        "affected_cv_training_sets","unaffected_cv_training_sets","planned_total_fresh_fits",
        "numerical_check_count","scipy_density_delta_max_absolute_error","posterior_files_read",
        "predictive_score_files_read"]},ensure_ascii=False),flush=True)

if __name__ == "__main__":
    main()
