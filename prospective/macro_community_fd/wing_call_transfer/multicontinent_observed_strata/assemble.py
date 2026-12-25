"""Assemble forest-stratum records from published tables and pinned batter summaries."""
from pathlib import Path
import json
import re
import sys

import numpy as np
import pandas as pd
from lxml import etree
from hashlib import sha256

OUT = Path(__file__).resolve().parent
cache, workspace = map(Path, sys.argv[1:])
rows = []


def add(continent, method, landscape, study, context, species, lower, upper, unit="count"):
    species = species.strip().lower().replace(" ", "_")
    if not re.fullmatch(r"[a-z]+_[a-z]+", species):
        raise ValueError(species)
    rows.append((continent, method, landscape, study, context, species, lower, upper, unit))


src = pd.read_csv(OUT / "new_tables.csv")
assert src.query("study=='Ingle'")[["lower","upper"]].sum().tolist() == [12,1313]
assert src.query("study=='Duya'")[["lower","upper"]].sum().tolist() == [91,1152]
for r in src.itertuples():
    if r.study == "Menzel":
        add("North_America","acoustic","South_Carolina",r.study,"above_below",r.species,r.lower,r.upper,"calls_per_night")
    else:
        add("Asia","net",{"Ingle":"Makiling","Duya":"Palanan"}[r.study],r.study,"forest",r.species,r.lower,r.upper)

old = pd.read_csv(OUT.parent / "stratified_sdm/species_context.csv")
for r in old.itertuples():
    add("South_America","net",r.landscape,r.study,r.context,r.id,r.lower,r.upper)
# Plank Table 1, pooled periods: all exact species; four indeterminate units excluded.
field = pd.read_csv(workspace / "outputs/cross_scale_height/field.csv")
for r in field.query("study=='Plank'").itertuples():
    add("Europe","acoustic","Thayatal","Plank","forest",r.species,r.lower,r.upper)
for sp, lo, hi in [("Myotis alcathoe",35,91),("Pipistrellus pygmaeus",64,30)]:
    add("Europe","acoustic","Thayatal","Plank","forest",sp,lo,hi)
for name, group, guild, exact, lo, _, _, hi, above in json.loads((cache/"muller.json").read_text(encoding="utf-8-sig"))["rows"]:
    if exact:
        add("Europe","acoustic","Bavarian_forest","Mueller","canopy_ground",name,lo,hi,"minutes")

# Primary/secondary forest only, not edge. Keep published exclusions and complexes out.
doc = etree.parse(str(cache/"yoh.xml"))
table = doc.xpath("//table-wrap")[0]
for tr in table.xpath(".//tr"):
    cells = [" ".join(c.itertext()).strip() for c in tr]
    if cells[0] == "Excluded from analysis":
        break
    if len(cells)!=9 or not re.fullmatch(r"[A-Z][a-z]+ [a-z]+", cells[1]):
        continue
    counts = list(map(lambda v:int(v.replace(",","")), cells[2:]))
    assert sum(counts[:6]) == counts[6]
    for label, i in [("primary",2),("secondary",0)]:
        add("South_America","acoustic","BDFFP","Yoh",label,cells[1],counts[i],counts[i+3])
base = workspace/"outputs/height_trait_transfer"
sp = pd.read_csv(base/"species_scores.csv").set_index("label").species
for r in pd.read_csv(base/"forest_extension/source_counts.csv").query("site=='Amana_forest'").itertuples():
    add("South_America","acoustic","Amana","Marques","forest",sp[r.label],r.lower,r.upper)
for r in pd.read_csv(base/"paired_hour_counts.csv").itertuples():
    add("South_America","acoustic","Nouragues","Gomes",r.tower,r.species,r.below,r.above)
df=pd.DataFrame(rows,columns=["continent","method","landscape","study","context","species","lower","upper","unit"])
assert not df.duplicated(["study","context","species"]).any() and (df[["lower","upper"]]>=0).all().all()
df.loc[df.method.eq("net"),"unit"] = "captures"
df.loc[df.study.eq("Plank"),"unit"] = "call_sequences"
df.loc[df.study.isin(["Yoh","Marques"]),"unit"] = "bat_passes"
df.loc[df.study.eq("Gomes"),"unit"] = "acoustic_records"
df["above_canopy"] = df.study.isin(["Gomes","Menzel"])
df.to_csv(OUT/"records.csv",index=False)

for file, expected in [
    (workspace/"work/optimal_wing/primary_LSA_physical.csv", "99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"),
    (workspace/"work/combine_reported_v4.csv", "14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"),
    (cache/"candidate_table.csv", "69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")
]:
    assert sha256(file.read_bytes()).hexdigest() == expected, file
wing=pd.read_csv(workspace/"work/optimal_wing/primary_LSA_physical.csv").rename(columns={"scientificName.iucn":"species"})
calls=pd.read_csv(cache/"candidate_table.csv").rename(columns={"Species":"species","Call  Dur":"duration"})
diet=pd.read_csv(workspace/"work/combine_reported_v4.csv").query("order=='Chiroptera'").rename(columns={"species":"epithet","iucn2020_binomial":"species"})
joined=df[["species"]].drop_duplicates().sort_values("species")
for source, cols in [(wing,["mass_g_physical","WL_N_m2","AR"]),(calls,["PF","duration","Band"]),(diet,["dphy_plant","dphy_invertebrate"])]:
    source["species"]=source.species.str.lower().str.strip().str.replace(r"\s+","_",regex=True)
    joined=joined.merge(source.loc[source.species.isin(joined.species),["species",*cols]],on="species",how="left",validate="one_to_one")
joined.to_csv(OUT/"traits.csv",index=False)
