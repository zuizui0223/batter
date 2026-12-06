"""Pinned source admission, not a replication of published models or counts.

python stage_b59_ext11_norway_intake.py SOURCE_DIRECTORY OUTPUT_DIRECTORY
The source files remain unchanged. Clip durations are never recording effort.
"""
from __future__ import annotations
import argparse, hashlib, json, re
from pathlib import Path
import numpy as np
import pandas as pd

PINS = {
    "Turbines_(3).kml": "7704b87af5d0d4945a01e23573cce0655ff1edd14948237561531ffeeca4824d",
    "raw_insect_data_tidied_27112023.csv": "f0dc944fccc73779dd5441510fa0a3d871baecaa87adc2aa14788ee13df3fcfb",
    "cleaed_manual.output_27.11.2023.csv": "5b38a948d10488702c99bae21dd65fb511100b3b2025822c2a838e18f9313a71",
    "Marker_night_inventory_0704.2022_edit_(2).csv": "dedcd14bffc2c29696b58b085ffd8de49fb7526eb24478eae13a5a73ed3a9561",
    "README.md": "ff378f60cdeaf8e2246bd3b219f8095459237b5045cc32988e5dfe3911b08109",
}
AUTHOR_COMMIT = "3239b70c7034d42f2a161cee2a73e0e65904b1e4"
GUILDS = {"BABA":"SRE", "SR1":"SRE", "PAUR":"SRE", "MR1":"MRE",
          "PINA":"MRE", "PIPY":"MRE", "EPNI":"LRE", "LR1":"LRE",
          "LR2":"LRE", "VEMU":"LRE", "NYNO":"LRE", "NoID":"NoID", "Noise":"Noise"}
REMAP = {"SRE":"SR1", "LRE1":"LR1", "EMU":"VEMU", "PIPI":"MR1",
         "MRE1":"MR1", "MRE2":"MR1", "MR2":"MR1", "UNK":"NoID",
         "UNK_BABA_EPNI":"NoID"}
COUNT_COLS = ["accepted_clip_count", "label_token_count", "SRE", "MRE", "LRE", "NoID",
              "feeding_tokens", "social_tokens", "commuting_tokens"]

def h256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def site_from_path(value):
    ss = set(re.findall(r"(?:^|\\)(Met[AB]|[CP]\d\d)(?=\\|$)", str(value)))
    assert len(ss) == 1, value
    return next(iter(ss))

def parse_label(raw, filename):
    """Literal separators and author-documented identities; no species inference."""
    if pd.isna(raw):
        return []
    value = str(raw)
    # These two manually rechecked recordings are explicitly documented in the author script.
    if filename == "S4U08483_20200808_002648_000.wav":
        assert value == "SRE_PAUR.B"
        value = "SRE_PAUR"
    if filename == "MARKER-2020_20200901_230046_000.wav":
        assert value == "SRE_BABA"
        value = "SRE"
    result = []
    for part in value.split("__"):
        part = part.strip("_")
        base, *tags = part.split(".")
        base = re.sub(r"^(?:SRE_|MRE_|LRE_)", "", base)
        label = REMAP.get(base, base)
        assert label in GUILDS, (raw, part, label)
        behaviour = "feeding" if "B" in tags else (
            "social" if any(t in {"S", "S/D", "S/A", "A/D"} for t in tags) else "commuting")
        result.append({"literal_token":part, "label":label, "guild":GUILDS[label], "behaviour":behaviour})
    return result

def coalesce_checked(df, first, second):
    both = df[first].notna() & df[second].notna()
    conflict = both & df[first].ne(df[second])
    assert not conflict.any(), (first, second)
    return df[first].combine_first(df[second]), {
        "both_filled":int(both.sum()), "conflicts":int(conflict.sum()),
        "second_only":int((df[first].isna() & df[second].notna()).sum()),
        "both_missing":int((df[first].isna() & df[second].isna()).sum())}

def build(source, out):
    source, out = Path(source), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, expected in PINS.items():
        p = source / name
        assert h256(p) == expected, name
        manifest.append({"filename":name, "bytes":p.stat().st_size, "sha256":expected})
    b = pd.read_csv(source / "cleaed_manual.output_27.11.2023.csv", low_memory=False)
    inv = pd.read_csv(source / "Marker_night_inventory_0704.2022_edit_(2).csv", sep=None, engine="python")
    bugs = pd.read_csv(source / "raw_insect_data_tidied_27112023.csv")
    assert len(b)==27516 and len(inv)==951 and len(bugs)==11420
    b["source_row"] = np.arange(2, len(b)+2)
    b["site"] = b["INDIR"].map(site_from_path)
    assert b["site"].equals(b["OUTDIR"].map(site_from_path))
    b["timestamp"] = pd.to_datetime(b["DATE"]+" "+b["TIME"], format="%Y-%m-%d %H:%M:%S")
    b["night"] = (b.timestamp-pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")
    assert (b.night == b["DATE.12"]).all()
    assert ((b.timestamp-pd.Timedelta(hours=12)).dt.strftime("%H:%M:%S") == b["TIME.12"]).all()
    assert (b.timestamp.dt.hour==b["HOUR"]).all()
    b["hour"] = b.timestamp.dt.floor("h")
    b["canonical_file"] = b["IN.FILE"].str.replace("_SREwLRE", "", regex=False)
    b["manual"], manual_audit = coalesce_checked(b, "MANUAL.ID", "MANUAL.ID.")
    b["automatic"], auto_audit = coalesce_checked(b, "AUTO.ID.", "AUTO.ID")
    assert not b.duplicated(["INDIR", "IN.FILE"]).any()
    clips, duplicates, noise_conflicts, dict_rows = [], [], [], []
    metadata_fields = ["DATE", "TIME", "DURATION", "automatic", "PULSES", "MATCH.RATIO"]
    for (site, filename), g in b.groupby(["site", "canonical_file"], sort=True):
        # All repeated file exports are retained in the provenance ledger.
        literal_options = sorted(set(g.manual.fillna("<MISSING>")))
        differing = [c for c in metadata_fields if g[c].nunique(dropna=False)>1]
        manual_conflict = len(literal_options)>1
        duplicate_conflict = manual_conflict or bool(differing)
        if len(g)>1:
            duplicates.append({"site":site, "canonical_file":filename, "source_rows":";".join(map(str,g.source_row)),
                "raw_rows":len(g), "manual_candidates_json":json.dumps(literal_options),
                "metadata_conflict_fields":";".join(differing), "manual_conflict":manual_conflict,
                "resolution":"EXCLUDED_AMBIGUOUS" if duplicate_conflict else "IDENTICAL_FIELDS_COLLAPSED"})
        first = g.iloc[0]
        manual = first.manual if not duplicate_conflict else None
        tokens = parse_label(manual, filename) if manual is not None else []
        auto_manual_conflict = bool((g.automatic.eq("Noise") & g.manual.notna() & g.manual.ne("Noise")).any())
        mixed_noise = any(t["label"]=="Noise" for t in tokens) and any(t["label"]!="Noise" for t in tokens)
        conflict = duplicate_conflict or auto_manual_conflict or mixed_noise
        if auto_manual_conflict or mixed_noise:
            noise_conflicts.append({"site":site,"canonical_file":filename,"night":first.night,
                "source_rows":";".join(map(str,g.source_row)),"manual_candidates_json":json.dumps(literal_options),
                "auto_candidates_json":json.dumps(sorted(set(g.automatic))),
                "duplicate_conflict_also":duplicate_conflict,"mixed_noise_token":mixed_noise,
                "resolution":"CLASSIFICATION_PENDING_FULL_COUNTS_UNKNOWN"})
        noise = first.automatic == "Noise" or any(t["label"]=="Noise" for t in tokens)
        eligible = not conflict and not noise and len(tokens)>0
        row = {"site":site, "canonical_file":filename, "night":first.night, "hour":first.hour,
               "raw_rows":len(g), "ambiguous_clip":int(conflict),
               "duplicate_metadata_conflict":int(duplicate_conflict),"manual_auto_noise_conflict":int(auto_manual_conflict),
               "auto_noise":int(first.automatic=="Noise"),
               "manual_missing":int(pd.isna(manual)), "accepted_clip_count":int(eligible),
               "label_token_count":np.nan if conflict else len(tokens) if eligible else 0,
               **{guild:np.nan if conflict else sum(t["guild"]==guild for t in tokens) if eligible else 0 for guild in ["SRE","MRE","LRE","NoID"]},
               **{x+"_tokens":np.nan if conflict else sum(t["behaviour"]==x for t in tokens) if eligible else 0 for x in ["feeding","social","commuting"]}}
        clips.append(row)
        if eligible:
            for t in tokens:
                dict_rows.append({"source_manual":str(manual), **t})
    clips = pd.DataFrame(clips)
    duplicates = pd.DataFrame(duplicates)
    pd.DataFrame(dict_rows).drop_duplicates().sort_values(["source_manual","literal_token"]).to_csv(out/"manual_code_dictionary.csv",index=False)
    duplicates.to_csv(out/"duplicate_clip_ledger.csv",index=False)
    pd.DataFrame(noise_conflicts).to_csv(out/"noise_classification_conflict_ledger.csv",index=False)
    assert clips.loc[clips.ambiguous_clip.gt(0),COUNT_COLS[1:]].isna().all().all()
    clips.to_csv(out/"normalized_clip_keys.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    inv = inv.rename(columns={"Site":"site", "active.night":"active_night"})
    inv["night"] = pd.to_datetime(inv.night,format="%d.%m.%Y").dt.strftime("%Y-%m-%d")
    assert not inv.duplicated(["site","night"]).any() and inv.active_night.eq(True).all()
    aggcols = ["raw_rows","ambiguous_clip","duplicate_metadata_conflict","manual_auto_noise_conflict","auto_noise","manual_missing"] + COUNT_COLS
    nightly = clips.groupby(["site","night"])[aggcols].sum().reset_index()
    nightly = inv.merge(nightly,on=["site","night"],how="outer",indicator=True,validate="one_to_one")
    unexpected = nightly[nightly["_merge"].eq("right_only")]
    unexpected_records = unexpected[["site","night"]].to_dict("records")
    for c in aggcols:
        nightly[c] = nightly[c].fillna(0).astype(int)
    nightly["archived_clip_present"] = nightly["_merge"].eq("both")
    nightly["archived_clip_present"] |= nightly["_merge"].eq("right_only")
    nightly["active_night_documented"] = nightly.active_night.eq(True)
    nightly["count_ready"] = nightly.ambiguous_clip.eq(0) & nightly.active_night_documented
    # Values on ambiguous sessions are safe-subset counts, NOT full activity counts.
    nightly["count_semantics"] = np.select(
        [~nightly.active_night_documented, nightly.ambiguous_clip.gt(0)],
        ["archived_events_without_active_night_record", "partial_counts_ambiguous_clips_present"],
        default="archived_observed_token_counts")
    nightly["actual_recording_duration_minutes"] = np.nan
    nightly.drop(columns="_merge").to_csv(out/"active_night_counts.csv",index=False)
    tower = nightly[nightly.site.isin(["MetA","MetB"])].copy()
    tower["height_method_m"] = tower.site.map({"MetA":45,"MetB":95})
    tower["microphone_orientation"] = tower.site.map({"MetA":"north","MetB":"east"})
    tower["height_caption_m"] = tower.site.map({"MetA":45,"MetB":90})
    tower["independent_forest_campaigns"] = 1
    tower.drop(columns="_merge").to_csv(out/"tower_night_counts.csv",index=False)
    wide = tower.pivot(index="night",columns="site",values=COUNT_COLS+["archived_clip_present","active_night","count_ready","ambiguous_clip","manual_auto_noise_conflict"])
    assert wide.notna().all().all() and len(wide)==70
    wide.columns = [f"{site}_{variable}" for variable,site in wide.columns]
    wide = wide.reset_index()
    wide["both_active_nights"] = True
    wide["fully_resolved_count_pair"] = wide["MetA_count_ready"] & wide["MetB_count_ready"]
    wide["actual_paired_uptime_known"] = False
    wide["height_MetA_method_m"] = 45
    wide["height_MetB_method_m"] = 95
    wide["height_MetB_caption_m"] = 90
    wide["matched_insect_observations"] = False
    wide.to_csv(out/"paired_tower_nights.csv",index=False)
    bugs["source_row"] = np.arange(2,len(bugs)+2)
    bugs["site"] = bugs.Site
    # Values include 07.19.2020; the raw source is MM.DD.YYYY despite README DD.MM.YYYY.
    bugs["timestamp"] = pd.to_datetime(bugs.Date+" "+bugs.Time,format="%m.%d.%Y %H:%M:%S")
    assert bugs.timestamp.notna().all() and (bugs.timestamp.dt.hour==bugs.Hour).all()
    bugs["night"] = (bugs.timestamp-pd.Timedelta(hours=12)).dt.strftime("%Y-%m-%d")
    bugs["hour"] = bugs.timestamp.dt.floor("h")
    bugs["valid_image"] = bugs.Viable.eq("Yes")
    assert not bugs.duplicated(["site","timestamp"]).any()
    assert bugs.loc[~bugs.valid_image,"Count"].isna().all()
    assert bugs.loc[bugs.valid_image,"Count"].notna().all()
    assert (bugs.loc[bugs.valid_image,"Count"]>=0).all()
    assert (bugs.loc[bugs.valid_image,"Count"]%1==0).all()
    assert (bugs.loc[bugs.valid_image,"InsectPresAbs"]==bugs.loc[bugs.valid_image,"Count"].gt(0).astype(int)).all()
    camera = bugs.groupby(["site","night","hour"]).agg(
        image_rows=("source_row","size"),valid_images=("valid_image","sum"),
        insect_count_observed=("Count",lambda x:x.sum(min_count=1))).reset_index()
    camera["invalid_images"] = camera.image_rows-camera.valid_images
    camera["insects_per_valid_image"] = camera.insect_count_observed/camera.valid_images.replace(0,np.nan)
    hourly = clips.groupby(["site","night","hour"])[aggcols].sum().reset_index()
    camera = camera.merge(inv,on=["site","night"],how="left",validate="many_to_one")
    camera = camera.merge(hourly,on=["site","night","hour"],how="left",validate="one_to_one",indicator=True)
    camera["archived_clip_present"] = camera["_merge"].eq("both")
    camera["active_night_documented"] = camera.active_night.eq(True)
    camera["hourly_recording_uptime_known"] = False
    camera["ambiguous_clip_present"] = camera.ambiguous_clip.fillna(0).gt(0)
    camera["event_join_ready"] = camera.active_night_documented & camera.archived_clip_present & camera.valid_images.gt(0) & ~camera.ambiguous_clip_present
    camera["full_hour_rate_ready"] = False
    # No absent bat-hour row is replaced with zero. No invalid camera row becomes zero.
    camera.drop(columns="_merge").to_csv(out/"camera_bat_hour_join.csv",index=False)
    audit = {
        "source":"10.5061/dryad.x0k6djhrp", "author_code_commit":AUTHOR_COMMIT,
        "status":"RAW_SOURCE_RECOVERED_PARTIAL_COUNTS_NORMALIZED_NO_MODEL_FIT",
        "rows":{"raw_bat":len(b),"unique_canonical_clip_keys":len(clips),"active_site_nights":len(inv),
            "camera_images":len(bugs),"camera_hours":len(camera)},
        "label_column_audit":{"manual":manual_audit,"automatic":auto_audit},
        "duplicates":{"canonical_duplicate_keys":len(duplicates),"extra_export_rows":int((duplicates.raw_rows-1).sum()),
            "identical_fields_collapsed":int(duplicates.resolution.eq("IDENTICAL_FIELDS_COLLAPSED").sum()),
            "ambiguous_duplicate_keys_excluded_from_full_counts":int(duplicates.resolution.eq("EXCLUDED_AMBIGUOUS").sum()),
            "manual_conflict_keys":int(duplicates.manual_conflict.sum()),
            "metadata_conflict_keys":int(duplicates.metadata_conflict_fields.ne("").sum()),
            "affected_sites":duplicates.groupby("site").size().to_dict()},
        "classification_pending":{"manual_bat_label_auto_noise_raw_rows":int((b.automatic.eq("Noise") & b.manual.notna() & b.manual.ne("Noise")).sum()),
            "manual_bat_label_auto_noise_clip_keys":int(clips.manual_auto_noise_conflict.sum()),
            "manual_noise_auto_nonnoise_raw_rows":int((b.automatic.ne("Noise") & b.manual.eq("Noise")).sum()),
            "all_ambiguous_clip_keys":int(clips.ambiguous_clip.sum()),
            "mixed_noise_token_keys":sum(r["mixed_noise_token"] for r in noise_conflicts),
            "nonnoise_auto_missing_manual_rows":int((b.automatic.ne("Noise") & b.manual.isna()).sum()),
            "policy":"AutoNoise/manualbat contradictions pending, not auto-priority or manual-priority. Ambiguous clip counts stayNA; aggregate safe-subset counts explicitly partial. ManualNoise/automaticbat is retained as an explicit manual rejection."},
        "count_semantics":"Count of normalized manually annotated acoustic label tokens, not individuals, abundance, occupancy or exact published pass totals; ambiguous clips excluded and affected sessions flagged partial.",
        "accepted_unique_clips":int(clips.accepted_clip_count.sum()),
        "accepted_label_tokens":int(clips.label_token_count.sum()),
        "active_nights":{"ground":int((~inv.site.str.startswith("Met")).sum()),
            "tower":int(inv.site.str.startswith("Met").sum()),"nightly_counts_without_ambiguity":int(nightly.count_ready.sum()),
            "nights_without_archived_clips":int((~nightly.archived_clip_present).sum()),
            "clip_nights_absent_from_active_inventory":unexpected_records},
        "tower":{"paired_nights":len(wide),"tower_sites":2,"physical_towers":1,"independent_campaigns":1,
            "fully_resolved_count_pairs":int(wide.fully_resolved_count_pair.sum()),
            "partial_count_pair_nights":wide.loc[~wide.fully_resolved_count_pair,"night"].tolist(),
            "start":wide.night.min(),"end":wide.night.max(),
            "accepted_label_tokens_by_height_safe_subset":tower.groupby("site").label_token_count.sum().to_dict(),
            "actual_uptime_known":False,"within_forest_understory_canopy_pair":False,
            "height_metadata":"MetA=45 m, MetB=95 m in author methods/code; figure caption says90 m for upper microphone. Orientations north/east. Both above canopy/rotor-zone monitoring; cannot calibrate within-canopy use.",
            "paired_height_effort_scope":"Both sites explicitly active on all70pairednights; exact recording minutes and detection kernels absent; no insects at tower."},
        "camera":{"sites":sorted(bugs.site.unique()),"valid_images":int(bugs.valid_image.sum()),
            "invalid_images_preserved_as_missing":int((~bugs.valid_image).sum()),
            "observed_insect_count":int(bugs.Count.sum()),
            "hours_without_any_valid_image":int(camera.valid_images.eq(0).sum()),
            "hours_without_active_bat_night":int((~camera.active_night_documented).sum()),
            "hours_with_archived_clip":int(camera.archived_clip_present.sum()),
            "hours_with_ambiguous_clips":int(camera.ambiguous_clip_present.sum()),
            "event_join_ready_hours":int(camera.event_join_ready.sum()),
            "rate_ready_hours":0,
            "date_format":"MM.DD.YYYY established from unambiguous raw dates; README DD.MM.YYYY mismatch retained",
            "missingness_policy":"Invalid images remain missing; no absent bat-hour count imputed; active-night inventory does not establish every-hour monitoring effort."},
        "corrections":"Literal parsing avoids regex .B treating BABA as a feeding suffix. Two documented author manual-review corrections applied; identity remains author code, not asserted taxonomic species.",
        "checks":{"all_source_sha256":True,"column_conflicts_zero":True,"night_date12_replayed":True,
            "hour_fields_replayed":True,"camera_presabs_replayed":True,"unique_image_keys":True,
            "unlisted_clip_nights_preserved_and_flagged":bool((~nightly.loc[nightly["_merge"].eq("right_only"),"count_ready"]).all()),"tower_pair_keys_complete":True,
            "tokens_sum_to_guild_counts":bool(clips.label_token_count.sum()==clips[["SRE","MRE","LRE","NoID"]].sum().sum())},
        "limits":["Source author filtering/model pipeline not reproduced; no confirmatory scoring.",
            "Classification and export conflicts remain unresolved and are excluded from complete-session readiness, not counted as zero.",
            "Weather restricted in source; not reconstructed.","DURATION is clip length, never monitoring effort.",
            "No bat-height or ecological detection calibration; only one wind-park campaign."]}
    assert all(audit["checks"].values())
    (out/"source_audit.json").write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n")
    outputs=[{"filename":p.name,"bytes":p.stat().st_size,"sha256":h256(p)} for p in sorted(out.glob("*")) if p.is_file() and p.suffix in {".csv",".gz",".json"} and p.name!="source_manifest.json"]
    (out/"source_manifest.json").write_text(json.dumps({"source_files":manifest,"outputs":outputs},indent=2)+"\n")
    return audit

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source_directory");ap.add_argument("output_directory")
    args=ap.parse_args()
    print(json.dumps(build(args.source_directory,args.output_directory),indent=2,allow_nan=False))
