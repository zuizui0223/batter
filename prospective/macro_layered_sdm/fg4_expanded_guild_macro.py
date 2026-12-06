"""FG4: source-audited canopy/understory macro predictions; no parameter search."""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROTOCOL_COMMIT = "697a41a0d121c49564acd9cb9ff2a9e49bd9d5b1"
PROTOCOL_SHA = "a8ef25d33db969320fa88eadc59631297e1ea76237d0272725c80b59d2dca425"
SOURCE_SHA = "2c79fdbd1d7bafc0e71f9a48b4882edd8ea411c4750d11fb8f2b6aff176a87f0"
RANGE_SHA = "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f"
RANGE_MEMBER_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
EVIDENCE_PINS = {
    "fg3_source_audit/candidate_exact_names.csv": "95513a36437bdc657aae5be601fb971d05f680ab35af931c7e03308448cc6efe",
    "fg3_source_audit/candidate_native_areas.csv": "34c5d540ca85a3ab10ae34ec35f7cc5c2d311ba40e1739d8a1188f5cde76adfa",
    "fg4_source_audit/delaval2005_complete_cf_uf_roster.csv": "8befe21301c282021fd90d154b7a1698f0913619d7c402bd59fdf2c254e67c41",
    "fg4_source_audit/carollia_brevicauda_source_review.csv": "fe78ddebbd5a27a91d552c73030924eee1a7556f30a40bcbaf98c8c882252094",
}
GUILDS = {
    "canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
    "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"],
}
SPECIES = sum(GUILDS.values(), [])
LABEL_REFS = {"BPR013", "BPR027"}
HELD_RAW_IDS = {
    "BPI0409", "BPI0656", "BPI1453", "BPI1454", "BPI1455", "BPI1933", "BPI1934",
    "BPI1935", "BPI1936", "BPI1938", "BPI1939", "BPI1942", "BPI1943",
}
PIPER_RAW_IDS = {"BPI2094", "BPI2110", "BPI2121", "BPI2148", "BPI2159"}
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy",
        "between_js", "horizontal_entropy", "RH98", "npp", "x", "y"]
MODELS = ["CF", "CF_BG", "CF_BG_OWN", "CF_BG_OPP", "CF_BG_SAME", "CF_BG_OWN_OPP", "CF_BG_OWN_HALF"]
CONTRASTS = {
    "own_vs_opposing_primary": ("CF_BG_OPP", "CF_BG_OWN"),
    "own_vs_background": ("CF_BG", "CF_BG_OWN"),
    "own_vs_same_guild": ("CF_BG_SAME", "CF_BG_OWN"),
    "own_conditional_on_opposing": ("CF_BG_OPP", "CF_BG_OWN_OPP"),
    "upper_half_given_own_secondary": ("CF_BG_OWN", "CF_BG_OWN_HALF"),
    "total_resource_context_only": ("CF", "CF_BG_OWN"),
}


def require(value, message):
    if not bool(value):
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def dump(value):
    return json.dumps(value, indent=2, allow_nan=False,
                      default=lambda v: v.item() if isinstance(v, np.generic) else str(v))


def read_csv(data, **kwargs):
    return pd.read_csv(io.BytesIO(data), **kwargs)


def zip_member(path, pin, member):
    raw = path.read_bytes()
    require(sha(raw) == pin, path.name + " hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, path.name + " CRC")
        names = [n for n in z.namelist() if n.endswith(member)]
        require(len(names) == 1, "unique archive member " + member)
        return z.read(names[0])


def prepare(root, out):
    # The shared FG3 loader is restricted to source tables and geographic metadata.
    require(sha((HERE / "fg3_resource_guild_support.py").read_bytes()) == SOURCE_SHA, "FG3 source pin")
    require(sha((HERE / "FG4_EXPANDED_GUILD_MACRO_PROTOCOL.md").read_bytes()) == PROTOCOL_SHA, "frozen protocol")
    for path, pin in EVIDENCE_PINS.items():
        require(sha((HERE / path).read_bytes()) == pin, "evidence pin " + path)
    import fg3_resource_guild_support as source
    L, sites, native, names, raw, refs, areas, unsafe, refgroups, reads = source.inputs(root)
    original = L.copy(deep=True)
    candidate = pd.read_csv(HERE / "fg3_source_audit/candidate_exact_names.csv", dtype=str, keep_default_na=False)
    candidate["_id"] = candidate.plant_name_id.map(source.ident)
    p = candidate[(candidate.taxon_name == "Piper aduncum") & (candidate.taxon_authors == "L.")]
    require(len(p) == 1 and p.iloc[0]._id == "2559296" and p.iloc[0].taxon_status == "Accepted", "Piper author identity")
    piper = L.RefCode.eq("BPR125") & L.plant.eq("piper aduncum")
    require(int(piper.sum()) == 5 and L.loc[piper, "status"].eq("ambiguous").all(), "exact five author repairs")
    p_raw = raw[raw.RefCode.eq("BPR125") & raw.CurrentPlantSpecies.map(source.norm).eq("piper aduncum")]
    require(set(p_raw.IDCode) == PIPER_RAW_IDS, "Piper raw IDs")
    repaired = L.loc[piper].copy()
    repaired["old_status"] = repaired.status
    repaired["source_author"] = "L."
    repaired["new_accepted_id"] = "2559296"
    repaired["source_evidence"] = "Reis & Guillaumet1983 TableII unnumbered foldout afterp152"
    repaired.to_csv(out / "scoped_author_repairs.csv", index=False)
    L.loc[piper, "status"] = "matched"
    L.loc[piper, "accepted_id"] = "2559296"
    L.loc[piper, "accepted_name"] = "Piper aduncum"
    L.loc[piper, "accepted_name_exact"] = "True"
    extra = pd.read_csv(HERE / "fg3_source_audit/candidate_native_areas.csv", dtype=str, keep_default_na=False)
    extra.accepted_id = extra.accepted_id.map(source.ident)
    add = extra[extra.accepted_id.eq("2559296")]
    require(len(add) > 0 and not add.duplicated(["accepted_id", "area"]).any(), "Piper native distribution")
    native = pd.concat([native, add], ignore_index=True).drop_duplicates(["accepted_id", "area"])

    review = pd.read_csv(HERE / "fg4_source_audit/carollia_brevicauda_source_review.csv", dtype=str, keep_default_na=False)
    held = review[review.hold_from_primary_binomial_frugivory.eq("true")]
    require(set(held.IDCode) == HELD_RAW_IDS and len(held) == 13, "exact taxon-concept review IDs")
    key = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
    rawkey = raw.assign(bat=raw.CurrentBatSpecies.map(source.norm), plant=raw.CurrentPlantSpecies.map(source.norm))
    hkey = set(map(tuple, rawkey[rawkey.IDCode.isin(HELD_RAW_IDS)][key].to_numpy()))
    drop = L[key].apply(tuple, axis=1).isin(hkey)
    require(int(drop.sum()) == 13 and L.loc[drop, "bat"].eq("carollia brevicauda").all(), "exact held ledger rows")
    require(set(L.loc[drop, "area"]) == {"COS", "PAN"}, "taxon review locality replay")
    L.loc[drop].to_csv(out / "held_taxon_food_rows.csv", index=False)
    L = L.loc[~drop].copy()
    unchanged = original.index.difference(original.index[piper | drop])
    require(L.loc[unchanged].equals(original.loc[unchanged]), "unrelated source rows unchanged")

    roster = pd.read_csv(HERE / "fg4_source_audit/delaval2005_complete_cf_uf_roster.csv", dtype=str, keep_default_na=False)
    require(len(roster) == 18 and roster.guild_code_original.value_counts().to_dict() == {"CF": 12, "UF": 6}, "full candidate roster")
    # Exact original-name matching only. No synonym or congener label transfer.
    candidate_guilds = {g: [source.norm(s) for s in roster.loc[roster.guild_code_original.eq(c), "species_original"]]
                        for g, c in [("canopy", "CF"), ("understory", "UF")]}
    candidate_guilds["canopy"].remove("artibeus jamaicensis")
    source.GUILDS = candidate_guilds
    source.SPECIES = sum(candidate_guilds.values(), [])
    audit = source.audit(L, native, areas, unsafe | LABEL_REFS, refgroups)
    range_bytes = zip_member(root / "b54.zip", RANGE_SHA, "all_bat_range_cache.npz")
    require(sha(range_bytes) == RANGE_MEMBER_SHA, "range member hash")
    # Reading taxonomy arrays is allowed here; the packed response is not parsed.
    with np.load(io.BytesIO(range_bytes), allow_pickle=False) as z:
        range_names = [source.norm(n) for n in z["names"]]
        range_genera = z["genus"].astype(str).tolist()
    require(len(range_names) == 1141 and len(set(range_names)) == 1141, "range taxonomy census")
    for frame in audit["frames"].values():
        fixed = frame["fixed_species_all_eligible_folds"]
        fixed = {g: [s for s in ss if s in range_names] for g, ss in fixed.items()}
        require(all(set(fixed[g]) == set(GUILDS[g]) for g in GUILDS), "frozen six-species source cohort")
        require(frame["status"] == "SOURCE_SUPPORT_PASS", "all-fold source gate")
        for g, species in GUILDS.items():
            require(len({range_genera[range_names.index(s)] for s in species}) >= 2, "range genera gate")
    audit.update(stage="FG4 outcome-blind source support", effect_scoring=False, reads_outcomes=False,
                 protocol_commit=PROTOCOL_COMMIT, protocol_sha256=PROTOCOL_SHA,
                 scope="Historical source-compatible operational taxon units; lituratus broad; no modern voucher recertification",
                 classification_refs_excluded=sorted(LABEL_REFS), unsafe_refs=sorted(unsafe),
                 taxon_concept_held_raw_ids=sorted(HELD_RAW_IDS), author_repaired_raw_ids=sorted(PIPER_RAW_IDS),
                 historical_label_held="artibeus jamaicensis", fixed_cohort=GUILDS,
                 piper_native_area_rows=len(add), input_sha256={**source.PINS, "b54.zip": RANGE_SHA},
                 evidence_sha256=EVIDENCE_PINS, source_members_read=reads,
                 later_intake_not_used="NeoFrugivory v2 / whole Munster2011 Table2")
    (out / "source_support.json").write_text(dump(audit) + "\n")
    require(not L.RefCode.isna().any(), "source reference keys")
    return L, native, areas, unsafe | LABEL_REFS, refgroups, audit, range_bytes, range_names


def ridge(train_x, train_y, test_x):
    mu = train_x.mean(axis=0)
    sd = train_x.std(axis=0)
    keep = sd > 1e-12
    A = np.c_[np.ones(len(train_x)), (train_x[:, keep] - mu[keep]) / sd[keep]]
    B = np.c_[np.ones(len(test_x)), (test_x[:, keep] - mu[keep]) / sd[keep]]
    reg = np.r_[0.0, np.full(int(keep.sum()), .05)]
    beta = np.linalg.solve(A.T @ A / len(A) + np.diag(reg), A.T @ train_y / len(A))
    independent = np.linalg.lstsq(np.vstack([A / np.sqrt(len(A)), np.diag(np.sqrt(reg))]),
                                np.r_[train_y / np.sqrt(len(A)), np.zeros(len(reg))], rcond=None)[0]
    err = float(np.max(np.abs(beta - independent)))
    require(err < 1e-8, "independent ridge coefficient verification")
    return B @ beta, {"kept_columns": int(keep.sum()), "constant_columns": np.flatnonzero(~keep).tolist(),
                      "ridge_max_abs_verification_error": err,
                      "last_standardized_coefficient": float(beta[-1]) if keep[-1] else None}


def summary(losses):
    answer = {}
    folds_by_guild = {}
    for guild in GUILDS:
        q = losses[losses.guild.eq(guild)]
        require(q.groupby("level2").size().eq(3).all(), "identical species support in each fold")
        fold = q.groupby("level2", sort=True)[MODELS].mean()
        folds_by_guild[guild] = fold
        mean = fold.mean()
        contrasts = {}
        for tag, (base, model) in CONTRASTS.items():
            delta = fold[base] - fold[model]
            leave = (delta.sum() - delta) / (len(delta) - 1)
            contrasts[tag] = {"mean_gain": float(delta.mean()),
                              "relative_gain": float(delta.mean() / mean[base]) if mean[base] > 0 else None,
                              "positive_folds": int((delta > 0).sum()), "fold_gains": delta.to_dict(),
                              "leave_one_fold_min": float(leave.min()), "leave_one_fold_max": float(leave.max())}
        answer[guild] = {"species": GUILDS[guild], "genera": len({s.split()[0] for s in GUILDS[guild]}),
                         "folds": len(fold), "mean_mse": mean.to_dict(), "contrasts": contrasts}
    differences = {}
    for tag, (base, model) in CONTRASTS.items():
        c = folds_by_guild["canopy"][base] - folds_by_guild["canopy"][model]
        u = folds_by_guild["understory"][base] - folds_by_guild["understory"][model]
        d = c - u
        leave = (d.sum() - d) / (len(d) - 1)
        differences[tag] = {"canopy_minus_understory_gain": float(d.mean()), "fold_differences": d.to_dict(),
                            "positive_folds": int((d > 0).sum()),
                            "leave_one_fold_min": float(leave.min()), "leave_one_fold_max": float(leave.max())}
    return {"guilds": answer, "between_guild_gain_differences": differences}


def score(root, out, prepared):
    L, native, area_meta, bans, refgroups, support, range_bytes, range_names = prepared
    require(PROTOCOL_COMMIT == "697a41a0d121c49564acd9cb9ff2a9e49bd9d5b1", "protocol commit gate")
    fg1_pin = support["input_sha256"]["fg1.zip"]
    E = read_csv(zip_member(root / "fg1.zip", fg1_pin, "area_predictors.csv"), dtype={"area": str, "level2": str})
    require(E.area.is_unique and len(E) == 63 and np.isfinite(E[BASE + ["rel_half"]].to_numpy(float)).all(), "fixed environmental predictors")
    require(E[["area", "level2", "parent_n"]].astype(str).equals(area_meta[["area", "level2", "parent_n"]]), "geographic metadata replay")
    parent = read_csv(zip_member(root / "b58f.zip", support["input_sha256"]["b58f.zip"], "parent_botanical_area.csv"),
                      dtype={"area": str}, keep_default_na=False)
    require(parent.parent_id.is_unique and int(parent.area_status.eq("UNIQUE").sum()) == 1645, "parent geographic source census")
    parent = parent[parent.area_status.eq("UNIQUE") & parent.area.isin(E.area)].copy()
    require(len(parent) == 1602, "FG1 Americas parent census")
    counts = parent.groupby("area").size()
    require(np.array_equal(counts.loc[E.area].to_numpy(), E.parent_n.to_numpy()), "every exact area-parent count")
    require(parent.parent_id.astype(int).between(0, 51119).all(), "parent index range")
    si = [range_names.index(s) for s in SPECIES]
    with np.load(io.BytesIO(range_bytes), allow_pickle=False) as z:
        # FIRST FG4 RESPONSE PARSE, after the committed protocol and complete source gate.
        require(z["packed"].shape == (1141, 6390), "packed range shape")
        M = np.unpackbits(z["packed"][si], axis=1, count=51120)
    Y = pd.DataFrame({s: [float(M[i, parent.loc[parent.area.eq(a), "parent_id"].to_numpy(int)].mean()) for a in E.area]
                      for i, s in enumerate(SPECIES)}, index=E.area)
    require(Y.shape == (63, 6) and np.isfinite(Y.to_numpy()).all() and Y.min().min() >= 0 and Y.max().max() <= 1, "range response fractions")
    old = read_csv(zip_member(root / "fg1.zip", fg1_pin, "species_area_mapped_fraction.csv"), index_col=0)
    common = [s for s in SPECIES if s in old.columns]
    replay = float(np.max(np.abs(old.loc[Y.index, common].to_numpy() - Y[common].to_numpy())))
    require(len(common) == 4 and replay < 1e-12, "FG1 response replay for four common species")
    Y.to_csv(out / "species_area_mapped_fraction.csv")
    E.to_csv(out / "area_predictors.csv", index=False)
    native_sets = {p: set(q.area) for p, q in native.groupby("accepted_id")}
    food = L[L.Interaction.eq("Frugivory") & L.bat.isin(SPECIES) & ~L.RefCode.isin(bans)]
    all_predictions, all_losses, all_food, model_audit = [], [], [], []
    frames = {}
    for frame, hi in [("core", 84), ("broad", 85)]:
        e = E[E.level2.astype(int).between(79, hi)].sort_values("area")
        ar = e.area.to_numpy(str)
        groups = e.level2.to_numpy(str)
        env = e[BASE].to_numpy(float)
        half = e.rel_half.to_numpy(float)
        fs = support["frames"][frame]
        require(len(e) == fs["areas"] and int(e.parent_n.sum()) == fs["parents"], "fixed frame support")
        held_count = 0
        for held in fs["eligible_folds"]:
            test = groups == held
            train = ~test
            require(test.sum() >= 3 and train.sum() >= 15 and len(set(groups[train])) >= 3, "fold support")
            held_count += int(test.sum())
            forbidden = bans | {r for r, gs in refgroups.items() if held in gs}
            ext = food[~food.RefCode.isin(forbidden)]
            require(not any(held in refgroups[r] for r in ext.RefCode), "whole-held-region food leakage")
            resource = {}
            taxa = {}
            for bat in SPECIES:
                q = ext[ext.bat.eq(bat)]
                good = q[q.status.eq("matched") & q.accepted_id.isin(native_sets)]
                ids = set(good.accepted_id)
                coverage = good.plant.nunique() / q.plant.nunique()
                require(len(ids) >= 3 and coverage >= .8, "all-fold food support at scoring")
                resource[bat] = np.array([sum(a in native_sets[p] for p in ids) / len(ids) for a in ar])
                taxa[bat] = ids
                for p in sorted(ids):
                    all_food.append({"frame": frame, "level2": held, "bat": bat, "accepted_id": p,
                                     "refs": ";".join(sorted(set(good.loc[good.accepted_id.eq(p), "RefCode"])))})
            union = set.union(*taxa.values())
            background = np.array([sum(a in native_sets[p] for p in union) / len(union) for a in ar])
            for guild, species in GUILDS.items():
                opposite = GUILDS["understory" if guild == "canopy" else "canopy"]
                opposing = np.mean([resource[s] for s in opposite], axis=0)
                for bat in species:
                    own = resource[bat]
                    same = np.mean([resource[s] for s in species if s != bat], axis=0)
                    require(np.isfinite([own, same, opposing, background]).all(), "resource finiteness")
                    require(np.min([own, same, opposing, background]) >= 0 and np.max([own, same, opposing, background]) <= 1, "resource fraction bounds")
                    y = Y.loc[ar, bat].to_numpy()
                    matrices = {"CF": env, "CF_BG": np.c_[env, background],
                                "CF_BG_OWN": np.c_[env, background, own],
                                "CF_BG_OPP": np.c_[env, background, opposing],
                                "CF_BG_SAME": np.c_[env, background, same],
                                "CF_BG_OWN_OPP": np.c_[env, background, own, opposing],
                                "CF_BG_OWN_HALF": np.c_[env, background, own, half]}
                    loss = {"frame": frame, "guild": guild, "bat": bat, "level2": held,
                            "test_areas": int(test.sum()), "train_areas": int(train.sum()), "native_taxa": len(taxa[bat])}
                    predictions = {}
                    for model, X in matrices.items():
                        prediction, check = ridge(X[train], y[train], X[test])
                        require(np.isfinite(prediction).all(), "finite ridge prediction")
                        predictions[model] = prediction
                        loss[model] = float(np.mean((y[test] - prediction) ** 2))
                        model_audit.append({"frame": frame, "guild": guild, "bat": bat, "level2": held, "model": model,
                                            "train_response_constant": bool(np.std(y[train]) <= 1e-12),
                                            "held_out_of_bounds_predictions": int(((prediction < 0) | (prediction > 1)).sum()), **check})
                    all_losses.append(loss)
                    for j, k in enumerate(np.flatnonzero(test)):
                        all_predictions.append({"frame": frame, "guild": guild, "bat": bat, "level2": held, "area": ar[k],
                                                "observed": y[k], "own_resource": own[k], "opposing_resource": opposing[k],
                                                "same_resource": same[k], "background_resource": background[k],
                                                **{m: p[j] for m, p in predictions.items()}})
        require(held_count == fs["held_areas"], "held area coverage")
        loss_frame = pd.DataFrame([r for r in all_losses if r["frame"] == frame])
        require(len(loss_frame) == len(fs["eligible_folds"]) * 6, "complete species-fold rectangle")
        frames[frame] = {"status": "COMPUTED", "areas": len(e), "parents": int(e.parent_n.sum()),
                         "held_areas": held_count, "held_folds": fs["eligible_folds"],
                         "training_only_groups": sorted(set(groups) - set(fs["eligible_folds"])), **summary(loss_frame)}
    prediction_table = pd.DataFrame(all_predictions)
    loss_table = pd.DataFrame(all_losses)
    prediction_table.to_csv(out / "held_predictions.csv", index=False)
    loss_table.to_csv(out / "species_fold_losses.csv", index=False)
    pd.DataFrame(all_food).to_csv(out / "external_food_sets.csv", index=False)
    pd.DataFrame(model_audit).to_csv(out / "model_diagnostics.csv", index=False)
    # Re-read deliverables and independently aggregate loss from observed/predicted values.
    check_pred = pd.read_csv(out / "held_predictions.csv", dtype={"level2": str})
    require(len(check_pred) == (24 + 29) * 6 and not check_pred.duplicated(["frame", "bat", "area"]).any(), "saved prediction census")
    check_loss = pd.read_csv(out / "species_fold_losses.csv", dtype={"level2": str})
    error = 0.0
    keys = ["frame", "guild", "bat", "level2"]
    for model in MODELS:
        rebuilt = check_pred.assign(loss=(check_pred.observed - check_pred[model]) ** 2).groupby(keys).loss.mean()
        expected = check_loss.set_index(keys)[model].reindex(rebuilt.index)
        error = max(error, float(np.max(np.abs(rebuilt.to_numpy() - expected.to_numpy()))))
    require(error < 1e-12, "saved prediction-to-loss independent replay")
    result = {"stage": "FG4", "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
              "source_gate": "PASS", "fixed_cohort": GUILDS, "frames": frames,
              "verification": {"common_FG1_species": common, "FG1_max_abs_response_replay_error": replay,
                               "saved_prediction_rows": len(check_pred), "species_fold_rows": len(check_loss),
                               "fitted_models": len(model_audit), "prediction_to_loss_max_abs_error": error,
                               "ridge_max_abs_verification_error": max(q["ridge_max_abs_verification_error"] for q in model_audit),
                               "train_constant_response_fits": sum(q["train_response_constant"] for q in model_audit),
                               "held_out_of_bounds_prediction_count_across_models": sum(q["held_out_of_bounds_predictions"] for q in model_audit)},
              "limitations": ["Exploratory held-region mapped-range prediction, not actual feeding height or abundance",
                              "Only six species and four genera; guild/genus confounding prevents an isolated causal guild claim",
                              "Five primary folds; geography sensitivity is not independent replication",
                              "Plant checklist presence is not fruit density or seasonal supply",
                              "Historical source-compatible taxon concepts, with explicit scoped exclusions; no modern voucher recertification",
                              "No p-values, guild-label permutations, model tuning or clipping"]}
    (out / "result.json").write_text(dump(result) + "\n")
    return result


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--audit-only", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    prepared = prepare(args.root, args.out)
    print("FG4_SOURCE_SUPPORT", dump(prepared[5]["frames"]), flush=True)
    if not args.audit_only:
        result = score(args.root, args.out, prepared)
        print("FG4_RESULT", dump(result), flush=True)
    files = {p.name: {"bytes": p.stat().st_size, "sha256": sha(p.read_bytes())}
             for p in sorted(args.out.iterdir()) if p.is_file() and p.name != "manifest.json"}
    (args.out / "manifest.json").write_text(dump({"protocol_commit": PROTOCOL_COMMIT, "source_only": args.audit_only, "files": files}) + "\n")


if __name__ == "__main__":
    main()
