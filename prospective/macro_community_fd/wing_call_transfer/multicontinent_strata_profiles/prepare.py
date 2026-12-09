"""Prepare the three comparable interior detector strata and independent species traits."""
import hashlib
import json
from pathlib import Path
import sys
import pandas as pd
from docx import Document

ROOT = Path(__file__).resolve().parent
workspace = Path(sys.argv[1])
cache = workspace / "work/strata_macro_screen"


def checked(path, digest):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    return path


de = json.loads(checked(cache / "muller.json", "9630311a6cffce4c6468623a1f6eb48afcbcf3500fbfe95a609d1f15e2582cc1").read_text(encoding="utf-8-sig"))
german = pd.DataFrame([(name, ground, sub, canopy) for name, _, _, exact, ground, _, sub, canopy, _ in de["rows"]
                       if exact], columns=["species","ground","subcanopy","canopy"])
brazil = pd.read_csv(ROOT / "amana_forest.csv")
records = pd.concat([german.assign(forest="Bavarian", continent="Europe"),
                     brazil.assign(forest="Amana", continent="South_America")], ignore_index=True)
records.species = records.species.str.lower().str.replace(" ","_")
spellings = {"myotis_daubentoni":"myotis_daubentonii","lasiurus_blossevilli":"lasiurus_blossevillii"}
records["original_name"] = records.species
records.species = records.species.replace(spellings)
assert len(german) == 12 and len(brazil) == 22 and not records.duplicated(["forest","species"]).any()
assert (records[["ground","subcanopy","canopy"]] >= 0).all().all()
# Verify all the overlapping endpoint counts against the preceding 4-continent comparison.
old = pd.read_csv(ROOT.parent / "multicontinent_observed_strata/records.csv")
old.species = old.species.replace(spellings)
check = records.merge(old[old.study.isin(["Mueller","Marques"])],on=["species","continent"],validate="one_to_one")
assert len(check) == 17 and check.ground.eq(check.lower).all() and check.canopy.eq(check.upper).all()
records.to_csv(ROOT / "profiles.csv", index=False)

wing = pd.read_csv(checked(workspace / "work/optimal_wing/primary_LSA_physical.csv",
    "99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")).rename(columns={"scientificName.iucn":"species"})
calls = pd.read_csv(checked(cache/"candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")).rename(columns={"Species":"species","Call  Dur":"duration"})
diet = pd.read_csv(checked(workspace/"work/combine_reported_v4.csv","14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92")).query("order=='Chiroptera'").rename(columns={"species":"epithet","iucn2020_binomial":"species"})
traits = records[["species"]].drop_duplicates().sort_values("species")
for frame, features in [(wing,["mass_g_physical","WL_N_m2","AR"]),(calls,["PF","duration","Band"]),(diet,["dphy_plant","dphy_invertebrate"])]:
    frame["species"] = frame.species.str.strip().str.lower().str.replace(r"\s+", "_",regex=True)
    traits = traits.merge(frame.loc[frame.species.isin(traits.species),["species",*features]],on="species",how="left",validate="one_to_one")
traits.to_csv(ROOT / "traits.csv",index=False)

supp = Document(checked(workspace / "work/height_macro_inputs/official_supplement.docx",
    "9ebb619961bda9dc06b042d98b7fbe668563565e54ff16ceeaa6dd3c628e72aa"))
single = {r.cells[0].text.strip() for r in supp.tables[0].rows
          if r.cells[0].text.strip() == r.cells[1].text.strip()}
local = []
for row in supp.tables[2].rows[1:]:
    name = row.cells[0].text.strip()
    if name in single and name in set(brazil.species):
        local.append((name.lower().replace(" ","_"),1000*float(row.cells[5].text),float(row.cells[6].text)))
pd.DataFrame(local,columns=["species","mass_g_physical","AR"]).to_csv(ROOT/"regional_aspect.csv",index=False)

# Müller Supplementary Table S1. Read the Word-converted copy only after checking the
# publisher's legacy Word file. Coordinates of individual sample trees are not needed.
checked(cache/"muller_supp.doc","30e1f0d00b006e97640c9e087f987d8a07f78d9ee00dcee09eeb6f5dab151803")
tab = Document(cache/"muller_supp.docx").tables[0]
heights = pd.DataFrame([[float(row.cells[i].text.strip().replace(",",".")) for i in [1,3,4]]
                       for row in tab.rows[1:]],columns=["ground","subcanopy","canopy"])
assert heights.shape == (10,3)
heights.to_csv(ROOT/"germany_instrument_heights_m.csv",index=False)
