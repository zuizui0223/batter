"""FG6 input-only guild/name screen. No range fractions or model outputs read."""
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
OLD = ROOT / "fg4_work"

def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))

def write(name, rows):
    with (OUT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

delaval = table(OLD / "guild_sources/delaval2005_complete_cf_uf_roster.csv")
diaz = table(OLD / "guild_sources/diazb2023_fruit_guild_labels.csv")
assert len(delaval) == 18 and len(diaz) == 5
marques = {
    "Artibeus planirostris": "canopy", "Artibeus lituratus": "canopy", "Artibeus obscurus": "canopy",
    "Vampyriscus brocki": "canopy", "Platyrrhinus helleri": "canopy", "Uroderma bilobatum": "canopy",
    "Rhinophylla pumilio": "understory", "Carollia castanea": "understory", "Sturnira tildae": "understory",
    "Carollia perspicillata": "understory"}
sources = []
for r in delaval:
    sources.append({"source": "Delaval2005_TableI", "source_doi": "10.3406/revec.2005.1253",
                    "original_name": r["species_original"], "guild": "canopy" if r["guild_code_original"] == "CF" else "understory",
                    "printed_code": r["guild_code_original"], "qualification": r["footnote_code_conflict"] + "; " + r["counterintuitive_label_review_flag"]})
for name, guild in marques.items():
    sources.append({"source": "Marques2012", "source_doi": "10.3161/150811012X654862", "original_name": name,
                    "guild": guild, "printed_code": "", "qualification": "Existing primary-source extraction in taxon_concept_audit.md; no transfer to daughter taxa"})
for r in diaz:
    sources.append({"source": "DiazB2023_TableS1", "source_doi": r["source_doi"], "original_name": r["species_original"],
                    "guild": r["guild_source_label"].lower(), "printed_code": r["guild_source_label"],
                    "qualification": "Literature-derived VS; Farneda2015 row-level provenance unresolved; not automatically adopted"})
write("candidate_source_rows.csv", sources)

with zipfile.ZipFile(OLD / "inputs/neobat.zip") as z:
    raw = list(csv.DictReader(io.StringIO(z.read("NeoBat_Interactions_Records.csv").decode("latin1"))))
    food = list(csv.DictReader(io.StringIO(z.read("neobat_binomial_interactions.csv").decode())))
ranges = {r["range_name"] for r in table(OLD / "inputs/range_taxonomy.csv")}
old6 = {"artibeus obscurus", "artibeus lituratus", "chiroderma villosum", "rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"}
specific = {
 "sturnira tildae": ("sturnira tildae", "ELIGIBLE_PENDING_FOOD", "Explicit Delaval UF and Henry2007 corroboration; exact range/name, no concrete split contradiction identified. Adds one understory genus if every food-support gate passes."),
 "artibeus concolor": ("artibeus concolor", "ELIGIBLE_PENDING_FOOD", "Literal Delaval CF and matching frozen names; limited named foods. Adds no genus to FG5."),
 "ametrida centurio": ("ametrida centurio", "ELIGIBLE_PENDING_FOOD", "Literal Delaval CF and matching names; only one named fruit taxon in original NeoBat."),
 "phylloderma stenops": ("phylloderma stenops", "ELIGIBLE_PENDING_FOOD", "Retain unusual UF exactly as published; no surprise-based exclusion. Zero named fruit links under literal unit."),
 "vampyrodes caraccioli": ("vampyrodes caraccioli", "ELIGIBLE_LITERAL_UNIT_PENDING_FOOD", "Retain Delaval UF as printed. Literal unit has zero named food links; do not borrow NeoBat records currently assigned to V.major, whose separate range key exists."),
 "vampyriscus brocki": ("vampyriscus brocki", "ELIGIBLE_PENDING_FOOD", "Literal Marques2012 CF matches range key; zero original NeoBat food links."),
 "artibeus planirostris": ("artibeus planirostris", "ELIGIBLE_LITERAL_SOURCE_ONLY_PENDING_FOOD", "Use Marques2012 literal CF without converting Delaval A.jamaicensis. Original literal planirostris has only one named fruit link (BPI2544 Psidium guajava); historical jamaicensis remappings are not admitted."),
 "artibeus jamaicensis": ("artibeus jamaicensis", "HOLD_TAXON_CONCEPT", "Preserve original historical source labels; no automatic transfer to A.planirostris. Separate range keys exist; source-series linkage is unresolved."),
 "platyrrhinus helleri": ("platyrrhinus helleri", "HOLD_TAXON_CONCEPT", "Historical Guiana/Amazon label can involve later split taxa; no source-series bridge to current narrow range concept. No Platyrrhinus sp pooling."),
 "carollia castanea": ("carollia castanea", "HOLD_TAXON_CONCEPT", "Amanã2007 guild series not linked to benkeithi reidentification; separate NeoBat benkeithi records do not validate the guild series."),
 "uroderma bilobatum": ("uroderma bilobatum", "HOLD_RANGE_CONCEPT_GRAIN", "NeoBat separately assigns U.convexum but frozen range names lack convexum; do not assume identical concept grain or silently pool/transfer guild labels."),
 "chiroderma trinitatum": ("chiroderma trinitatum", "HOLD_RANGE_CONCEPT_GRAIN", "Gorgasi was split from trinitatum; NeoBat has a gorgasi remapping but range names lack gorgasi. Literal trinitatum has zero named food links."),
 "artibeus gnomus": ("dermanura gnoma", "HOLD_NOMENCLATURAL_BRIDGE_NOT_ADOPTED", "Candidate genus/epithet conversion to Dermanura gnoma is not activated without a documented bridge. Historical food count retained separately under Artibeus gnomus."),
 "ectophylla macconnelli": ("mesophylla macconnelli", "HOLD_NOMENCLATURAL_BRIDGE_NOT_ADOPTED", "Candidate generic transfer retained as proposal; source and range binomials differ. Only two named foods under frozen Mesophylla name."),
 "vampyressa brocki": ("vampyriscus brocki", "HOLD_NOMENCLATURAL_BRIDGE_NOT_ADOPTED", "Do not silently alias Delaval. A separate literal Marques2012 Vampyriscus brocki CF row is available; no original NeoBat foods."),
 "dermanura anderseni": ("dermanura anderseni", "PENDING_ADDITIONAL_SOURCE_ADOPTION", "DiazB literal Canopy VS and range key present; source-imputation provenance remains unresolved, zero original NeoBat foods. No genus-based food/guild propagation."),
 "sturnira lilium": ("sturnira lilium", "HOLD_TAXON_CONCEPT", "DiazB Colombian literal label and historical lilium/giannae food concept are not harmonized. Frozen range lacks giannae; do not infer synonym pooling or transfer all Sturnira labels.")}

ledger = []
for name in sorted({r["original_name"].lower() for r in sources}):
    sr = [r for r in sources if r["original_name"].lower() == name]
    guilds = sorted({r["guild"] for r in sr})
    assert len(guilds) == 1, (name, guilds)
    if name in old6:
        target, status = name, "KEEP_FG5_OPERATIONAL_UNIT"
        note = "Preserve FG4/FG5 concept and all source-scoped exclusions."
        if name == "artibeus lituratus": note += " Historical broad lituratus unit, not certified modern narrow concept."
        if name == "carollia brevicauda": note += " Retain13 Central American diet-row holds; do not reassign to sowelli."
    else:
        target, status, note = specific[name]
    current_name = name if name == "artibeus gnomus" else target
    a = [r for r in raw if r["CurrentBatSpecies"].strip().lower() == current_name]
    b = [r for r in food if r["bat"].lower() == current_name and r["Interaction"] == "Frugivory"]
    ledger.append({"source_literal_name": name, "guild_as_published": guilds[0], "source_rows": len(sr),
                   "source_ids": ";".join(r["source"] for r in sr), "proposed_operational_name": target,
                   "range_key": target.replace(" ", "_"), "range_key_exists": target.replace(" ", "_") in ranges,
                   "concept_screen": status, "raw_neobat_current_name_count": len(a),
                   "raw_binomial_fruit_count_before_any_exclusions": len(b), "raw_named_food_count_before_any_exclusions": len({r["plant"] for r in b}),
                   "raw_food_refs": ";".join(sorted({r["RefCode"] for r in b})), "decision_rationale": note,
                   "food_support_admission": "separate complete-reference/fold audit required; raw counts are not eligibility"})
assert len(ledger) == 23 and len(sources) == 33
write("candidate_species_screen.csv", ledger)

with zipfile.ZipFile(OLD / "FG4_later_intake.zip") as z:
    census = list(csv.DictReader(io.StringIO(z.read("munster2011/table2_bat_census.tsv").decode()), delimiter="\t"))
munster = []
for r in census:
    n = r["bat_species_source"].lower()
    keep = n in old6 or n == "sturnira tildae"
    munster.append({"original_name": r["bat_species_source"], "positive_named_plants_source": r["positive_named_plant_species"],
                    "matches_proposed_focal_unit": keep,
                    "handling": "literal focal name; food author/native/source exclusions still apply" if keep else "outside proposed focal roster; no inferred guild or modern alias",
                    "concept_note": "historical broad lituratus unit retained" if n == "artibeus lituratus" else "no new bat-name remapping"})
write("munster_focal_name_screen.csv", munster)
literal_plani = [r for r in raw if r["BatSpecies"].strip().lower() == "artibeus planirostris" and r["CurrentBatSpecies"].strip().lower() == "artibeus planirostris"]
write("literal_planirostris_source_records.csv", literal_plani)
asperum = [r for r in raw if r["RefCode"] == "BPR158" and r["CurrentPlantSpecies"].strip().lower() == "solanum asperum"]
write("bpr158_asperum_source_records.csv", asperum)
assert len(asperum) == 2
inputs = [OLD / "inputs/neobat.zip", OLD / "inputs/range_taxonomy.csv", OLD / "guild_sources/delaval2005_complete_cf_uf_roster.csv",
          OLD / "guild_sources/diazb2023_fruit_guild_labels.csv", OLD / "taxon_concept_audit.md", OLD / "selected_roster_taxon_compatibility.md", OLD / "FG4_later_intake.zip",
          ROOT / "fg3_work/source_audit/authored_plant_evidence.csv", ROOT / "fg3_work/source_audit/candidate_exact_names.csv",
          ROOT / "fg3_work/source_audit/candidate_native_areas.csv", OLD / "munster2011_wcvp/README.md"]
receipt = {"source_audit_only": True, "outcome_values_read": False, "new_model_fits": 0, "raw_sources_modified": False,
           "source_rows": len(sources), "literal_names_screened": len(ledger), "fg5_units_preserved": 6,
           "clearest_new_genus_candidate": "Sturnira tildae; conditional on unchanged food-support gates",
           "no_validated_within_genus_opposite_guild_contrast": True,
           "if_tildae_admitted": {"species": 7, "canopy_species": 3, "understory_species": 4, "canopy_genera": 2, "understory_genera": 3, "total_genera": 5, "guild_genus_confounded": True},
           "munster_focal_source_names": [r["original_name"] for r in munster if r["matches_proposed_focal_unit"]],
           "bpr158_asperum_record_ids": [r["IDCode"] for r in asperum],
           "inputs": {str(p.relative_to(ROOT)): {"bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in inputs}}
(OUT / "roster_audit_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps({"source_rows":len(sources),"literal_names":len(ledger),"asperum_ids":receipt["bpr158_asperum_record_ids"]}))
