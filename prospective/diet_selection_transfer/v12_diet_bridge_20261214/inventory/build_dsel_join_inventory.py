#!/usr/bin/env python3
"""Audit source keys and DSEL4 sample support only; never fit or score predictions."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent

def read(path, **kwargs):
    return pd.read_csv(ROOT / path, **kwargs)

def sha(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()

def joined(values):
    return ";".join(str(x) for x in sorted(set(values)))

species_map = {"BE": "Plecotus austriacus", "FL": "Plecotus austriacus",
               "NP": "Plecotus auritus", "WI": "Plecotus auritus"}
geo_map = {
    "BE": "St Peter's Church roof, Mechernich-Berg, Eifel, Germany",
    "FL": "Evangelical church nave, Flamersheim, Eifel, Germany",
    "NP": "Old forester's lodge near Schleiden-Wolfgarten, Eifel National Park, Germany",
    "WI": "Wildenburg Castle main hall near Hellenthal, Eifel, Germany",
}
round_dates = {2:"2022-07-19",3:"2022-08-02",4:"2022-08-16",5:"2022-08-30",6:"2022-09-13",7:"2022-09-27"}

roster = read("v12_bridge/dsel_species_roster.tsv", sep="\t")
v12 = read("v12_bridge/source_artifact/extracted/capture_gedi_diet_n5.csv")
assert len(v12) == 91 and v12.taxon_key.nunique() == 24
intersection = sorted(set(roster.taxon_key) & set(v12.taxon_key))
assert intersection == []

rows = []
ghana = read("dsel1b_recovered/coverage.tsv", sep="\t")
for stream in ["trap", "roost"]:
    g = ghana[ghana.stream.eq(stream)]
    eligible = g[g.matched_fruit_incidence.ge(5)]
    assert len(eligible) == 18
    rows.append(dict(dataset="DSEL1B", cohort=f"Ghana_{stream}", species="Epomophorus gambianus",
        species_source_label="Epomophorus gambianus", taxon_key="epomophorus_gambianus",
        geography="Golokuati, Volta region, Ghana", site_codes="Golokuati_colony",
        geography_precision="town / one colony; paper N06deg59.851min E000deg26.218min",
        temporal_join_keys="month (YYYY-MM); original collection dates collapsed",
        source_period="2014-01/2015-12", source_context_count=len(g),
        source_round_or_month_keys=joined(g.month),
        primary_admitted_context_count=len(eligible), primary_context_keys=joined(eligible.month),
        source_sample_unit=("capture record row" if stream=="trap" else "roost food-item occurrence; sample denominator unavailable"),
        source_sample_unit_count=(int(g.source_capture_rows.sum()) if stream=="trap" else ""),
        primary_sample_unit_count=(int(eligible.source_capture_rows.sum()) if stream=="trap" else ""),
        source_matched_diet_detections=int(g.matched_fruit_incidence.sum()),
        primary_matched_diet_detections=int(eligible.matched_fruit_incidence.sum()),
        diet_response="conditional incidence composition across 13 monitored fruit categories; no biomass or all-food fraction",
        resource_proxy="monthly mean fruiting abundance per monitored tree, 13 matched categories",
        individual_id_status="not retained in analysis; original workbook not locally available, unused capture column unverified",
        vertical_measurement_status="none in retained analysis; ground mist nets described in paper do not provide measured individual height",
        same_species_other_site_support="none: two sampling streams of one colony",
        same_site_other_species_support="none",
        prior_primary_status="admitted", v12_exact_species_overlap=0,
        v12_species_place_time_response_join="not supported",
        source_basis="dsel1b_recovered/analyze_ghana.py;coverage.tsv; DOI:10.1002/ece3.5150",
        limitation="original Ghana.xlsx not locally present; source-reading script and derived cohort tables verified"))

wc = read("dsel2_results/context_composition.tsv", sep="\t")
ws = read("dsel2_results/sample_coverage.tsv", sep="\t")
wc = wc[wc.treatment.eq("treatment")].copy()
ws = ws[ws.admitted_treatment_only.eq(True)].copy()
assert len(wc)==194 and len(ws)==211
wk = ["site","year","week","BL_sample"]
shared_keys = wc.groupby(wk).species.nunique().loc[lambda x:x.eq(2)].reset_index()[wk]
shared = wc.merge(shared_keys, on=wk).sort_values(wk+["species"])
shared[["context_id","species"]+wk+["sample_ids","n_diet_samples","min_date_gap_days","max_date_gap_days"]].to_csv(
    OUT/"wray_shared_resource_contexts.tsv",sep="\t",index=False)
assert len(shared_keys)==4 and len(shared)==8 and shared.site.unique().tolist()==["COO"]
for code, name in [("EPFU","Eptesicus fuscus"),("MYLU","Myotis lucifugus")]:
    g, s = wc[wc.species.eq(code)], ws[ws.species.eq(code)]
    rows.append(dict(dataset="DSEL2",cohort=f"Wray_{code}",species=name,species_source_label=code,
        taxon_key=name.lower().replace(" ","_"),geography="Southern Wisconsin, USA",
        site_codes=joined(g.site),geography_precision="private/sensitive roost sites; source withholds GPS",
        temporal_join_keys="species|site|year|julian_week; literal site and same year/week; date gap <=7 days",
        source_period=f"diet {s.diet_date.min()}/{s.diet_date.max()}; trap {s.trap_date.min()}/{s.trap_date.max()}",
        source_context_count=len(g),source_round_or_month_keys="2015-2018; observed weeks "+joined(g.week),
        primary_admitted_context_count=len(g),primary_context_keys=joined(g.context_id),
        source_sample_unit="pooled roost guano DNA sample (SampleID); not individual bat",
        source_sample_unit_count=len(s),primary_sample_unit_count=len(s),
        source_matched_diet_detections="",primary_matched_diet_detections="",
        diet_response="relative DNA reads across 9 shared arthropod orders; OTU incidence sensitivity; no biomass",
        resource_proxy="same site/year/week treatment blacklight trap arthropod count; near-roost 50-100m; sometimes extrapolated subsamples",
        individual_id_status="none in source sample metadata; SampleID is pooled guano identity",
        vertical_measurement_status="none in diet metadata or trap schema",
        same_species_other_site_support=f"{g.site.nunique()} primary sites; physical-site holdout possible but environmental confounding remains",
        same_site_other_species_support="COO 2018 weeks27,28,29,32 only; identical BL_705,BL_723,BL_743,BL_794; HOR is across years",
        prior_primary_status="admitted: treatment only",v12_exact_species_overlap=0,
        v12_species_place_time_response_join="not supported",
        source_basis="paired_insect_data/ee_supp_mat.xlsx:table.s1.metadata.Species;blacklight_with_meta_final_2024.csv;dsel2_results/context_composition.tsv;sample_coverage.tsv",
        limitation="Species comes from diet metadata; static trap bat_sp is not authoritative. Primary matching excludes date/year conflicts, missing OTU columns and control sites."))

meta = read("paired_guano/admission/extracted/community_matrix_metadata.csv")
matrix = read("paired_guano/admission/extracted/guano_MT_comm_matrix.csv",index_col=0)
taxa = read("paired_guano/admission/taxonomy_crosswalk.tsv",sep="\t")
cs = read("dsel3_results/context_support.tsv",sep="\t")
cs = cs[cs.setting.eq("primary") & cs.eligible.eq(True)]
assert meta.Sample_ID.is_unique and matrix.index.is_unique
assert set(meta.Sample_ID)==set(matrix.index)
assert set(matrix.columns)==set(taxa.Species_Name)
assert set(matrix.to_numpy().ravel())=={0,1}
gm = meta[meta.Type.eq("Guano")].copy()
gm["positive"] = gm.Sample_ID.map(matrix.sum(axis=1)).gt(0)
flagged_taxa = taxa.loc[taxa.Family.eq("Ischnopsyllidae") | taxa.Species_Name.eq("Demodex folliculorum"),"Species_Name"].tolist()
assert sorted(flagged_taxa)==["Demodex folliculorum","Ischnopsyllus indicus"]
remaining = matrix.drop(columns=flagged_taxa).sum(axis=1)
gm["nonprey_positive"] = gm.Sample_ID.map(remaining).gt(0)
gm["flagged_detections"] = gm.Sample_ID.map(matrix[flagged_taxa].sum(axis=1))
for col in ["BE","FL","NP","WI"]:
    g, p = gm[gm.Colony.eq(col)], cs[cs.colony.eq(col)]
    same = [c for c in species_map if c!=col and species_map[c]==species_map[col]]
    rows.append(dict(dataset="DSEL3_source_diet_only_candidate" if col=="WI" else "DSEL3",cohort=f"Hartke_{col}",
        species=species_map[col],species_source_label=f"Colony={col}; source Metadata.md maps species",
        taxon_key=species_map[col].lower().replace(" ","_"),geography=geo_map[col],site_codes=col,
        geography_precision="named roost; independent trap sites encoded separately; no height coordinate",
        temporal_join_keys="Colony|Sampling_round; round ordinal primary; calendar mapping conflict disclosed",
        source_period=f"rounds {joined(g.Sampling_round)}; explicit dates {round_dates[int(g.Sampling_round.min())]}/{round_dates[int(g.Sampling_round.max())]}",
        source_context_count=g.Sampling_round.nunique(),source_round_or_month_keys=joined(g.Sampling_round),
        primary_admitted_context_count=len(p),primary_context_keys=joined(f"{col}|{int(r)}" for r in p['round']),
        source_sample_unit="EP=single guano pellet; SP=pooled pellets; Sample_ID and Replicate are sample identifiers",
        source_sample_unit_count=len(g),primary_sample_unit_count=int(p.n_EP_positive.sum()),
        source_matched_diet_detections="",primary_matched_diet_detections="",
        diet_response="closure of mean detected source taxa per EP sample aggregated to family; 335-family vocabulary; not reads, biomass or animal intake",
        resource_proxy=("none: intended WI Malaise sites TE/HW/ZA failed; do not impute zeros" if col=="WI" else "Malaise-trap metabarcoding taxon detection composition; equal complete night bins and trap sites; no insect individual counts"),
        individual_id_status="none: guano sample IDs, not individual bats; unknown repeated contribution",
        vertical_measurement_status="none in 603x10 source metadata or binary community matrix",
        same_species_other_site_support="conspecific other colony="+joined(same)+("; WI has diet only" if col=="NP" else ""),
        same_site_other_species_support="none: one species label per colony; species and colony confounded",
        prior_primary_status=("not admitted to DSEL3 paired analysis; deposited guano is eligible for separately frozen diet-only analysis" if col=="WI" else "admitted paired primary; BE round7 fails complete night-bin criterion" if col=="BE" else "admitted paired primary"),
        v12_exact_species_overlap=0,v12_species_place_time_response_join="not supported",
        source_basis="paired_guano/Metadata.md;admission/extracted/community_matrix_metadata.csv;guano_MT_comm_matrix.csv;dsel3_results/context_support.tsv",
        limitation="Metadata prose says 2024 while explicit round dates and article say 2022; use round order. Source publication/deposit taxon counts unreconciled."))
pd.DataFrame(rows).to_csv(OUT/"dsel_join_inventory.tsv",sep="\t",index=False)

# DSEL4 admission support: no response vector, fitted prediction, or score is calculated.
common = gm[gm.Sampling_round.between(3,7) & gm.Colony.isin(species_map)].copy()
support=[]
for (col,rnd), g in common.groupby(["Colony","Sampling_round"]):
    ep, sp = g[g.Guano_Type.eq("EP")], g[g.Guano_Type.eq("SP")]
    support.append(dict(colony=col,species=species_map[col],round=int(rnd),
        source_explicit_date=round_dates[int(rnd)],date_warning="metadata prose 2024 conflicts with explicit 2022 dates; ordinal used",
        n_EP=len(ep),n_EP_positive=int(ep.positive.sum()),n_SP=len(sp),n_SP_positive=int(sp.positive.sum()),
        n_EP_positive_after_fixed_nonprey_exclusion=int(ep.nonprey_positive.sum()),
        n_EP_with_flagged_detections=int(ep.flagged_detections.gt(0).sum()),
        role_for_target6="train" if rnd<=5 else "test" if rnd==6 else "unused_future",
        role_for_target7="train" if rnd<=6 else "test",
        EP_sample_ids=joined(ep.Sample_ID),SP_sample_ids=joined(sp.Sample_ID),
        primary_eligible=bool(ep.positive.sum()>=5),resource_required=False))
sup=pd.DataFrame(support)
assert len(sup)==20 and sup.n_EP.sum()==185 and sup.n_EP_positive.sum()==185
assert sup.n_EP_positive.min()==5 and sup.primary_eligible.all()
assert (sup.n_EP_positive_after_fixed_nonprey_exclusion==sup.n_EP_positive).all()
sup.to_csv(OUT/"dsel4_prescore_context_support.tsv",sep="\t",index=False)

folds=[]
for col in species_map:
    same=[x for x in species_map if x!=col and species_map[x]==species_map[col]]
    other=[x for x in species_map if species_map[x]!=species_map[col]]
    for target in [6,7]:
        train=list(range(3,target))
        folds.append(dict(target_colony=col,species=species_map[col],target_round=target,
            SELF_donor=col,SAME_donor=joined(same),OTHER_donors=joined(other),
            common_training_rounds=joined(train),common_training_contexts_per_donor=len(train),
            fixed_window_sensitivity_rounds="3;4;5",
            target_n_EP=int(sup.loc[sup.colony.eq(col)&sup['round'].eq(target),'n_EP'].iloc[0])))
pd.DataFrame(folds).to_csv(OUT/"dsel4_prescore_fold_support.tsv",sep="\t",index=False)

source_paths=[
 "dsel1b_recovered/analyze_ghana.py","dsel1b_recovered/coverage.tsv",
 "dsel2_results/context_composition.tsv","dsel2_results/sample_coverage.tsv",
 "paired_insect_data/ee_supp_mat.xlsx","paired_insect_data/blacklight_with_meta_final_2024.csv",
 "paired_guano/Metadata.md","paired_guano/admission/extracted/community_matrix_metadata.csv",
 "paired_guano/admission/extracted/guano_MT_comm_matrix.csv","paired_guano/admission/taxonomy_crosswalk.tsv",
 "paired_guano/admission/extracted/99_data_wrangling.R","dsel3_results/context_support.tsv",
 "v12_bridge/source_artifact/extracted/capture_gedi_diet_n5.csv","v12_bridge/dsel_species_roster.tsv"]
receipt=dict(scope="source/key/support audit only; no new fits or scores",audit_date="2026-12-14",
    v12_rows=len(v12),v12_taxa=v12.taxon_key.nunique(),dsel_taxa=roster.taxon_key.nunique(),
    exact_species_intersection=intersection,v12_scope="frozen 91-row numerical cohort, not every historical BatVerticalDB entry",
    v12_pair_key="landscape_id|method|condition|taxon_key; campaign is represented in panel_id, not pair_id",
    wray_primary_contexts=len(wc),wray_primary_samples=len(ws),wray_shared_species_resource_keys=shared_keys.to_dict('records'),
    hartke_all_guano_samples=len(gm),hartke_all_EP_samples=int(gm.Guano_Type.eq('EP').sum()),
    hartke_all_guano_colony_rounds=len(gm.groupby(['Colony','Sampling_round'])),
    dsel4_common_contexts=len(sup),dsel4_common_EP_samples=int(sup.n_EP.sum()),
    dsel4_common_SP_samples=int(sup.n_SP.sum()),dsel4_min_EP_per_context=int(sup.n_EP.min()),
    dsel4_empty_EP_after_fixed_nonprey_exclusion=int((~common[common.Guano_Type.eq('EP')].nonprey_positive).sum()),
    input_sha256={p:sha(p) for p in source_paths})
(OUT/"dsel_join_inventory_receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False)+"\n")
print(json.dumps({k:v for k,v in receipt.items() if k!='input_sha256'},indent=2,ensure_ascii=False))
