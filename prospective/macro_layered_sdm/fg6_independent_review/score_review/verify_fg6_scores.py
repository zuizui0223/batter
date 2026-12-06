"""Independent FG6 saved-prediction audit; no fitting code imported or run."""
import argparse
import csv
import hashlib
import io
import json
import math
import zipfile
from collections import defaultdict, Counter
from pathlib import Path

ARMS = ["baseline6", "munster6", "updated6", "expanded7_common6", "expanded7"]
FITTED = ["munster6", "updated6", "expanded7"]
G6 = {"canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
      "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"]}
NEW = "sturnira tildae"
G7 = {g: s + ([NEW] if g == "understory" else []) for g, s in G6.items()}
FOLDS = {"core": ["79", "80", "82", "83", "84"], "broad": ["79", "80", "82", "83", "84", "85"]}
MODELS = ["CF", "CF_BG", "CF_BG_OWN", "CF_BG_OPP", "CF_BG_SAME", "CF_BG_OWN_OPP", "CF_BG_OWN_HALF"]
CONTRASTS = {"own_vs_opposing_primary": ("CF_BG_OPP", "CF_BG_OWN"), "own_vs_background": ("CF_BG", "CF_BG_OWN"),
             "own_vs_same_guild": ("CF_BG_SAME", "CF_BG_OWN"), "own_conditional_on_opposing": ("CF_BG_OPP", "CF_BG_OWN_OPP"),
             "upper_half_given_own_secondary": ("CF_BG_OWN", "CF_BG_OWN_HALF"), "total_resource_context_only": ("CF", "CF_BG_OWN")}
KEY = ["frame", "guild", "bat", "level2", "area"]
TOL = 1e-12

def mean(x):
    a = list(x); return math.fsum(a) / len(a)

def load_csv(path):
    with path.open(newline="") as f: return list(csv.DictReader(f))

def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

def compare(a, b, where=""):
    if isinstance(a, dict):
        assert isinstance(b, dict) and a.keys() == b.keys(), (where, "keys")
        return max((compare(a[k], b[k], where + "/" + k) for k in a), default=0.)
    if isinstance(a, list):
        assert isinstance(b, list) and len(a) == len(b), (where, "length")
        return max((compare(x, y, where + "/" + str(i)) for i, (x, y) in enumerate(zip(a, b))), default=0.)
    if isinstance(a, bool) or a is None or isinstance(a, str):
        assert a == b, (where, a, b); return 0.
    assert math.isfinite(a) and math.isfinite(b), where
    d = abs(a - b); assert d <= TOL, (where, a, b, d); return d

def key(r): return tuple(r[k] for k in KEY)

def ce(y, eta): return max(eta, 0.) + math.log1p(math.exp(-abs(eta))) - y * eta

def sigmoid(eta):
    return 1 / (1 + math.exp(-eta)) if eta >= 0 else math.exp(eta) / (1 + math.exp(eta))

def losses(pred, metric):
    q = defaultdict(lambda: defaultdict(list))
    for r in pred:
        y = float(r["observed"]); assert 0 <= y <= 1
        for model in MODELS:
            p, eta = float(r[model]), float(r["eta_" + model])
            assert math.isfinite(p) and math.isfinite(eta) and 0 <= p <= 1
            compare(p, sigmoid(eta), "prediction-from-eta")
            value = (y - p)**2 if metric == "mse" else ce(y, eta)
            assert math.isfinite(value) and value >= -TOL
            q[key(r)[:-1]][model].append(value)
    return {k: {m: mean(v) for m, v in values.items()} for k, values in q.items()}

def summarize(table, guilds, metric):
    frames = {}; metric_key = "mean_mse" if metric == "mse" else "mean_fractional_cross_entropy"
    for frame, folds in FOLDS.items():
        gs, ft = {}, {}
        for guild, species in guilds.items():
            ft[guild] = {f: {m: mean(table[(frame, guild, s, f)][m] for s in species) for m in MODELS} for f in folds}
            av = {m: mean(ft[guild][f][m] for f in folds) for m in MODELS}
            contrasts = {}
            for label, (base, model) in CONTRASTS.items():
                delta = {f: ft[guild][f][base] - ft[guild][f][model] for f in folds}
                leave = [mean(v for h, v in delta.items() if h != f) for f in folds]
                contrasts[label] = {"mean_gain": mean(delta.values()), "relative_gain": mean(delta.values()) / av[base] if av[base] > 0 else None,
                                    "positive_folds": sum(v > 0 for v in delta.values()), "fold_gains": delta,
                                    "leave_one_fold_min": min(leave), "leave_one_fold_max": max(leave)}
            gs[guild] = {"species": species, "genera": len({s.split()[0] for s in species}), "folds": len(folds), metric_key: av, "contrasts": contrasts}
        between = {}
        for label, (base, model) in CONTRASTS.items():
            delta = {f: (ft["canopy"][f][base]-ft["canopy"][f][model]) - (ft["understory"][f][base]-ft["understory"][f][model]) for f in folds}
            leave = [mean(v for h, v in delta.items() if h != f) for f in folds]
            between[label] = {"canopy_minus_understory_gain": mean(delta.values()), "fold_differences": delta, "positive_folds": sum(v > 0 for v in delta.values()),
                              "leave_one_fold_min": min(leave), "leave_one_fold_max": max(leave)}
        frames[frame] = {"guilds": gs, "between_guild_gain_differences": between}
    return frames

def flags(arms):
    within, between = {}, {}
    for arm, frames in arms.items():
        within[arm] = {}
        for guild in G6:
            comp = {}
            for frame, data in frames.items():
                g = data["guilds"][guild];d = g["contrasts"]["own_vs_opposing_primary"]
                comp[frame] = {"mean_positive": d["mean_gain"] > 0, "at_least_two_thirds_positive": d["positive_folds"] >= math.ceil(2*g["folds"]/3),
                               "every_leave_one_fold_positive": d["leave_one_fold_min"] > 0}
            within[arm][guild] = {"passes_both_geographies": all(all(x.values()) for x in comp.values()), "components": comp}
        comp = {}
        for frame, data in frames.items():
            d = data["between_guild_gain_differences"]["own_vs_opposing_primary"];v = list(d["fold_differences"].values())
            comp[frame] = {"mean_favors_understory": d["canopy_minus_understory_gain"] < 0,
                           "at_least_two_thirds_favor_understory": sum(x < 0 for x in v) >= math.ceil(2*len(v)/3),
                           "every_leave_one_fold_favors_understory": d["leave_one_fold_max"] < 0}
        between[arm] = {"passes_both_geographies": all(all(x.values()) for x in comp.values()), "components": comp}
    return within, between

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results-ready", action="store_true")
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument("--fg5-zip", type=Path, default=Path(__file__).resolve().parents[2] / "fg5_work/inputs/fg5_verified.zip")
    args = p.parse_args();assert args.results_ready, "Root must confirm result readiness before this audit reads outputs"
    source = args.root / "fg6_results";out = args.root / "score_review";out.mkdir(exist_ok=True)
    manifest = json.loads((source / "manifest.json").read_bytes())
    for n, v in manifest["files"].items(): assert hashlib.sha256((source/n).read_bytes()).hexdigest() == v["sha256"], n
    zraw = args.fg5_zip.read_bytes();assert hashlib.sha256(zraw).hexdigest() == "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739"
    z5 = zipfile.ZipFile(io.BytesIO(zraw));assert z5.testzip() is None
    assert (source / "baseline_fg5_predictions.csv").read_bytes() == z5.read("fractional_logit_predictions.csv")
    baseline = list(csv.DictReader(io.StringIO(z5.read("fractional_logit_predictions.csv").decode())))
    new = load_csv(source / "held_predictions.csv");assert len(new) == 1007
    preds = {"baseline6":baseline}
    for arm in FITTED: preds[arm] = [{k:v for k,v in r.items() if k != "arm"} for r in new if r["arm"] == arm]
    preds["expanded7_common6"] = [r for r in preds["expanded7"] if r["bat"] != NEW]
    saved_common = load_csv(source / "expanded7_common6_predictions.csv")
    assert {key(r):r for r in saved_common} == {key(r):r for r in preds["expanded7_common6"]}, "exact D common-six subset"
    response = {r["area"]:r for r in load_csv(source / "species_area_mapped_fraction.csv")}
    maps = {}
    for arm, pp in preds.items():
        maps[arm] = {key(r):r for r in pp};assert len(maps[arm]) == len(pp) == (371 if arm=="expanded7" else 318)
        if arm != "expanded7":assert maps[arm].keys() == maps["baseline6"].keys()
        for r in pp:compare(float(r["observed"]),float(response[r["area"]][r["bat"]]),"response equality")
    metrics = {}; score_error = 0.; species_rows = []
    for metric in ["mse","fractional_cross_entropy"]:
        metrics[metric] = {}
        for arm in ARMS:
            cohort = G7 if arm == "expanded7" else G6
            ll = losses(preds[arm], metric)
            expected_keys = {(f,g,s,h) for f,fs in FOLDS.items() for h in fs for g,ss in cohort.items() for s in ss}
            assert ll.keys() == expected_keys
            saved = load_csv(source/f"{arm}_species_fold_{metric}.csv")
            assert len(saved) == len(ll)
            saved_keys = set()
            for r in saved:
                k = tuple(r[x] for x in KEY[:-1]);saved_keys.add(k)
                assert int(r["test_areas"]) == sum(key(a)[:-1] == k for a in preds[arm])
                for m in MODELS:score_error = max(score_error,compare(ll[k][m],float(r[m]),"species-fold loss"))
            assert saved_keys == expected_keys
            metrics[metric][arm] = summarize(ll,cohort,metric)
            if metric == "mse":
                for frame,folds in FOLDS.items():
                    for guild,ss in cohort.items():
                        for sp in ss:
                            gains=[ll[(frame,guild,sp,h)]["CF_BG_OPP"]-ll[(frame,guild,sp,h)]["CF_BG_OWN"] for h in folds]
                            species_rows.append({"arm":arm,"frame":frame,"guild":guild,"bat":sp,"mean_gain":mean(gains),
                                                 "relative_gain":mean(gains)/mean(ll[(frame,guild,sp,h)]["CF_BG_OPP"] for h in folds),
                                                 "positive_folds":sum(v>0 for v in gains),"folds":len(folds)})
    mse = metrics["mse"];within,between = flags(mse)
    decomp=[];changes=[]
    for frame in FOLDS:
        for guild in G6:
            data={a:mse[a][frame]["guilds"][guild] for a in ARMS}
            gain={a:data[a]["contrasts"]["own_vs_opposing_primary"]["mean_gain"] for a in ARMS}
            steps=[gain[b]-gain[a] for a,b in zip(ARMS[:-1],ARMS[1:])]
            err=abs((gain["expanded7"]-gain["baseline6"])-math.fsum(steps));assert err<TOL
            row={"frame":frame,"guild":guild,**{"gain_"+a:gain[a] for a in ARMS},"new_study_gain_change":steps[0],
                 "author_reassessment_gain_change":steps[1],"resource_pool_gain_change":steps[2],"species_composition_gain_change":steps[3],
                 "total_gain_change":gain["expanded7"]-gain["baseline6"],"identity_error":err}
            decomp.append(row)
            if guild=="canopy":compare(steps[3],0.,"unchanged canopy composition")
            for a,b in zip(ARMS[:-1],ARMS[1:]):
                own=data[a]["mean_mse"]["CF_BG_OWN"]-data[b]["mean_mse"]["CF_BG_OWN"]
                opp=data[a]["mean_mse"]["CF_BG_OPP"]-data[b]["mean_mse"]["CF_BG_OPP"]
                compare(gain[b]-gain[a],own-opp,"underlying MSE identity")
                changes.append({"frame":frame,"guild":guild,"from_arm":a,"to_arm":b,"gain_from":gain[a],"gain_to":gain[b],
                                "gain_change":gain[b]-gain[a],"own_mse_improvement":own,"opposing_mse_improvement":opp})
    for filename,expected in [("sequential_gain_decomposition.csv",decomp),("sequential_underlying_mse_changes.csv",changes)]:
        saved=load_csv(source/filename);assert len(saved)==len(expected)
        for a,b in zip(expected,saved):
            for k,v in a.items():compare(v,b[k] if isinstance(v,str) else float(b[k]),filename+"/"+k)
    diagnostics=load_csv(source/"fit_diagnostics.csv");assert len(diagnostics)==1463
    expected_d={(a,f,s,h,m) for a in FITTED for f,fs in FOLDS.items() for h in fs for ss in (G7 if a=="expanded7" else G6).values() for s in ss for m in MODELS}
    actual_d={(r["arm"],r["frame"],r["bat"],r["level2"],r["model"]) for r in diagnostics};assert actual_d==expected_d and len(actual_d)==1463
    cache_error=0.;origin=Counter();statuses=Counter()
    limits={"newton_gradient_inf":1e-10,"reference_gradient_inf":1e-8,"objective_difference":1e-10,"prediction_difference":1e-6,"beta_difference":1e-6,"cache_replay_gradient_inf":1e-10}
    for r in diagnostics:
        origin[r["evaluation_origin"]]+=1;statuses[(r["reference_optimizer_success"],r["reference_optimizer_status"])]+=1
        for c,t in limits.items():assert math.isfinite(float(r[c])) and float(r[c])<=t,(c,r)
        if r["model"]=="CF" and r["bat"]!=NEW:assert r["evaluation_origin"]=="reused_fg5"
        if r["evaluation_origin"]=="new_fit":assert r["reference_coefficients_available"]=="True"
        else:
            source_arm=r["cache_source_arm"]
            f,h,bat,model=r["cache_source_fit_id"].split("|")
            assert (f,h,bat,model)==(r["frame"],r["level2"],r["bat"],r["model"])
            for k,v in maps[r["arm"]].items():
                if (k[0],k[2],k[3])==(f,bat,h):
                    for c in [model,"eta_"+model]:cache_error=max(cache_error,compare(float(v[c]),float(maps[source_arm][k][c]),"cached prediction equality"))
    # Reported result is opened only after independent reconstruction above.
    reported=json.loads((source/"result.json").read_bytes())
    aggregate_error=max(compare(mse,reported["arms_mse"]),compare(metrics["fractional_cross_entropy"],reported["arms_fractional_cross_entropy_secondary"]))
    compare(within,reported["within_guild_consistency"]);compare(between,reported["between_guild_direction_consistency"])
    compare(decomp,reported["sequential_gain_decomposition"])
    assert reported["expanded_understory_consistency"]==within["expanded7"]["understory"]["passes_both_geographies"]
    assert reported["primary_arm"]=="expanded7" and reported["arm_order_for_descriptive_decomposition"]==ARMS
    assert dict(origin)==reported["verification"]["evaluations_by_origin"] and origin["new_fit"]==reported["verification"]["new_fits"]
    old=json.loads(z5.read("result.json"));old_error=max(compare(mse["baseline6"],old["arms_mse"]["fractional_logit"]),compare(metrics["fractional_cross_entropy"]["baseline6"],old["fractional_logit_cross_entropy_secondary"]))
    write_csv(out/"independent_species_primary.csv",species_rows);write_csv(out/"independent_gain_decomposition.csv",decomp)
    write_csv(out/"independent_underlying_mse_changes.csv", changes)
    contrast_rows = []
    model_rows = []
    for metric, arms in metrics.items():
        metric_key = "mean_mse" if metric == "mse" else "mean_fractional_cross_entropy"
        for arm, frames in arms.items():
            for frame, data in frames.items():
                for guild, g in data["guilds"].items():
                    for model, loss in g[metric_key].items():
                        model_rows.append({"metric": metric, "arm": arm, "frame": frame, "guild": guild,
                                           "species_count": len(g["species"]), "model": model, "mean_loss": loss})
                    for label, c in g["contrasts"].items():
                        base, model = CONTRASTS[label]
                        contrast_rows.append({"metric": metric, "arm": arm, "frame": frame, "guild": guild,
                                              "species_count": len(g["species"]), "contrast": label,
                                              "comparator": base, "model": model,
                                              "comparator_mean_loss": g[metric_key][base], "model_mean_loss": g[metric_key][model],
                                              **{k: v for k, v in c.items() if k != "fold_gains"},
                                              "fold_gains_json": json.dumps(c["fold_gains"], sort_keys=True)})
    write_csv(out/"independent_all_contrasts.csv", contrast_rows)
    write_csv(out/"independent_model_scores.csv", model_rows)
    result={"status":"PASS","fitting_code_imported":False,"new_fits_by_reviewer":0,"all_five_arms_checked":ARMS,"new_arm_prediction_rows":len(new),"logical_model_evaluations":len(diagnostics),
            "species_fold_max_abs_difference":score_error,"aggregate_all_contrasts_mse_ce_max_abs_difference":aggregate_error,"baseline_FG5_max_abs_difference":old_error,
            "common_six_exact_subset":True,"all_consistency_flags_match":True,"cache_prediction_max_abs_difference":cache_error,"origins":dict(origin),
            "reference_status_counts":[{"success":a,"status":b,"count":n} for (a,b),n in statuses.items()],
            "numerical_gate_maxima":{c:max(float(r[c]) for r in diagnostics) for c in limits},
            "expanded_understory_consistency":within["expanded7"]["understory"]["passes_both_geographies"],"expanded_between_guild_consistency":between["expanded7"]["passes_both_geographies"],
            "code_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"source_manifest_sha256":hashlib.sha256((source/"manifest.json").read_bytes()).hexdigest()}
    (out/"independent_scoring_review.json").write_text(json.dumps(result,indent=2)+'\n')
    (out/"independent_reconstructed_summaries.json").write_text(json.dumps({"metrics":metrics,"within":within,"between":between,"decomposition":decomp},indent=2)+'\n')
    lines=["# FG6 independent saved-prediction scoring review","","**PASS.** No fitting-code import, refit or new ecological model was used.","",
           "| Arm | Frame | Canopy gain | Positive | Understory gain | Positive |","|---|---|---:|---:|---:|---:|"]
    for arm in ARMS:
        for frame,fs in FOLDS.items():
            c=mse[arm][frame]["guilds"]["canopy"]["contrasts"]["own_vs_opposing_primary"]
            u=mse[arm][frame]["guilds"]["understory"]["contrasts"]["own_vs_opposing_primary"]
            lines.append(f'| {arm} | {frame} | {100*c["relative_gain"]:+.4f}% | {c["positive_folds"]}/{len(fs)} | {100*u["relative_gain"]:+.4f}% | {u["positive_folds"]}/{len(fs)} |')
    lines += ["",f'Species-fold loss maximum difference: {score_error:.3e}. All MSE/CE aggregates and six fixed contrasts maximum difference: {aggregate_error:.3e}.',
              "", "The expanded common-six result is exactly the six-species subset of expanded-seven predictions; no resource pools were rebuilt. All 3-versus-4-species weights, fold signs, leave-one-fold ranges and within/between-guild flags match. The four absolute-gain components telescope and the underlying own/opposing MSE changes match.",
              "",f'Logical evaluations: 1463; origins: {dict(origin)}. Saved cache probabilities and eta agree with their declared original predictions within {cache_error:.3e}. Numerical diagnostics satisfy every frozen threshold; this is certificate checking, not an independent coefficient refit.',
              "",f'Expanded understory consistency: **{result["expanded_understory_consistency"]}**. Expanded between-guild direction consistency: **{result["expanded_between_guild_consistency"]}**. These are descriptive flags, not significance tests.',
              "", "All per-species mean gains and the absolute decomposition are preserved separately. A favorable guild mean need not imply every species improves; neither a new source update nor adding one genus removes complete genus–guild confounding.",
              "", "Reference return-status counts are retained in independent_scoring_review.json. Passing numerical certificates must not be described as all BFGS success flags being True."]
    (out/"SCORING_REVIEW.md").write_text('\n'.join(lines)+'\n')
    print(json.dumps(result,indent=2))

if __name__=="__main__":main()
