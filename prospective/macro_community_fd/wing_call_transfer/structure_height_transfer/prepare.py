"""Extract published count tables and attach measured traits without filling missing species."""
from hashlib import sha256
from pathlib import Path
import sys

from bs4 import BeautifulSoup
from docx import Document
import pandas as pd

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.parent / "multicontinent_strata_profiles"
sys.path.insert(0, str(PREVIOUS))
from belarus import CODES

work = Path(sys.argv[1]).resolve() / "work"
cache = work / "strata_macro_screen"


def checked(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest, path
    return path


def cells(source, digest):
    soup = BeautifulSoup(checked(cache / source, digest).read_bytes(), "xml")
    return [[v.get_text(" ", strip=True) for v in row.find_all("td", recursive=False)]
            for row in soup.select("table-wrap")[0].select("tbody tr")]


swiss = []
for row in cells("froidevaux_eutils.xml", "06cf7ea6b99ef2bbbe83335caa70fbe28dc9beb55ad569d058ff9656222dfce4"):
    if row[0] == "Total":
        continue
    counts = [int(row[j].replace(",", "")) for j in (2, 4, 6, 8)]
    assert sum(counts[:3]) == counts[3]
    swiss.append([row[0], "spec" not in row[0], *counts[:3]])
swiss = pd.DataFrame(swiss, columns=["taxon", "exact", "gap_low", "closed_low", "closed_high"])
assert swiss.iloc[:, 2:].sum().tolist() == [52547, 41850, 35630]
swiss.to_csv(ROOT / "swiss.csv", index=False)

bdffp = []
for row in cells("yoh.xml", "dac1ab757a26167f45185b45753d31cd8cd98c4d23cd35a217a9c74790ddd599"):
    if row[0] == "Excluded from analysis":
        break
    if row[1] and "/" not in row[1] and "cf." not in row[1]:
        counts = [int(v.replace(",", "")) for v in row[2:]]
        assert sum(counts[:6]) == counts[6]
        bdffp.append([row[1], *counts[:6]])
bdffp = pd.DataFrame(bdffp, columns=["taxon", "secondary_low", "edge_low", "primary_low",
                                     "secondary_high", "edge_high", "primary_high"])
assert len(bdffp) == 10
bdffp.to_csv(ROOT / "bdffp.csv", index=False)

doc = Document(checked(cache / "erasmy_tables.docx", "3fc89ffe00cc519ea4ce15ae113b2a5f234cfed0ebadff1dcbab5fb9425af759"))
effort = {}
for row in doc.tables[0].rows[1:13]:
    habitat, structure, height, first, _, second, _ = [c.text.lower() for c in row.cells]
    habitat = habitat.replace("mixed ", "")
    effort[(habitat, structure, height)] = (int(first), int(second))
assert tuple(map(sum, zip(*effort.values()))) == (192, 196)
belarus = []
for row in doc.tables[2].rows[16:28]:
    env, height, *rest = [c.text for c in row.cells]
    habitat, structure = env.split(" ", 1)
    for taxon, count in [("Barbastella barbastellus", rest[2]), ("Pipistrellus pygmaeus", rest[5])]:
        belarus.append([habitat, structure, height, taxon, int(count), *effort[(habitat, structure, height)]])
pd.DataFrame(belarus, columns=["habitat", "structure", "height", "taxon", "minutes_active",
                               "nights_period_1", "nights_period_2"]).to_csv(ROOT / "belarus_full_two_species.csv", index=False)


def key(values):
    return values.str.strip().str.lower().str.replace(r"\s+", "_", regex=True)


source_species = set(key(swiss.loc[swiss.exact, "taxon"])) | set(key(bdffp.taxon)) | set(CODES.values())
source_species.update(pd.read_csv(PREVIOUS / "profiles.csv").species)
traits = pd.DataFrame({"species": sorted(source_species)})
wing = pd.read_csv(checked(work / "optimal_wing/primary_LSA_physical.csv",
    "99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"))
call = pd.read_csv(checked(cache / "candidate_table.csv",
    "69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")).rename(columns={"Call  Dur": "duration"})
diet = pd.read_csv(checked(work / "combine_reported_v4.csv",
    "14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92")).query("order=='Chiroptera'")
for source, name, columns in [(wing, "scientificName.iucn", ["mass_g_physical", "AR"]),
                              (call, "Species", ["PF", "duration", "Band"]),
                              (diet, "iucn2020_binomial", ["dphy_plant", "dphy_invertebrate"])]:
    source = source.assign(species=key(source[name]))
    traits = traits.merge(source.loc[source.species.isin(source_species), ["species", *columns]],
                          how="left", validate="one_to_one")
traits.to_csv(ROOT / "traits.csv", index=False)

capture_dir = ROOT.parent / "multicontinent_observed_strata"
capture_species = set(pd.read_csv(capture_dir / "traits.csv").species)
capture_species.update(pd.read_csv(ROOT / "guacharacal.csv").species)
detailed = diet.assign(species=key(diet.iucn2020_binomial))
detailed = detailed.loc[detailed.species.isin(capture_species), ["species", "det_fruit", "det_nect"]]
assert detailed.species.is_unique
detailed.sort_values("species").to_csv(ROOT / "fruit_nectar.csv", index=False)
