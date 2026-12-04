"""Rebuild the common trait table from the same source versions as the acoustic analysis."""
from hashlib import sha256
from pathlib import Path
import sys

import pandas as pd

HERE = Path(__file__).resolve().parent
WING = ["AR", "WL_N_m2"]
CALL = ["PF", "duration", "Band"]
DIET = ["dphy_plant", "dphy_invertebrate"]


def key(series):
    return series.str.strip().str.lower().str.replace(r"\s+", "_", regex=True)


def rebuild(workspace):
    wing_path = workspace / "work/optimal_wing/primary_LSA_physical.csv"
    diet_path = workspace / "work/combine_reported_v4.csv"
    call_path = workspace / "work/strata_macro_screen/candidate_table.csv"
    for path, digest in [
        (wing_path, "99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"),
        (diet_path, "14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"),
        (call_path, "69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74"),
    ]:
        assert sha256(path.read_bytes()).hexdigest() == digest, path
    old = HERE.parent / "multicontinent_observed_strata"
    field = pd.read_csv(old / "records.csv").query("method == 'acoustic' and study != 'Marques'").copy()
    field.species = field.species.replace({"myotis_daubentoni": "myotis_daubentonii"})
    amana = pd.read_csv(HERE.parent / "multicontinent_strata_profiles/profiles.csv").query("forest == 'Amana'")
    amana = amana.rename(columns={"ground":"lower", "canopy":"upper"}).assign(
        method="acoustic", landscape="Amana", study="Marques", context="forest", unit="bat_passes", above_canopy=False)
    train = pd.concat([field, amana[field.columns]], ignore_index=True)
    assert not train.duplicated(["study", "context", "species"]).any()
    train.to_csv(HERE / "acoustic_training.csv", index=False)
    species = set(train.species) | set(pd.read_csv(HERE.parent / 'multicontinent_strata_profiles/profiles.csv').species)
    us = ['eptesicus_fuscus', 'lasiurus_borealis', 'lasiurus_cinereus', 'lasionycteris_noctivagans',
          'nycticeius_humeralis', 'perimyotis_subflavus', 'tadarida_brasiliensis']
    species.update(us)
    for filename in ["mangrove.csv", "pafuri.csv", "tracking.csv"]:
        species.update(pd.read_csv(HERE / filename).species.dropna())
    data = pd.DataFrame({"species": sorted(species)})

    wing = pd.read_csv(wing_path)
    calls = pd.read_csv(call_path).rename(columns={"Call  Dur":"duration"})
    diet = pd.read_csv(diet_path).query("order == 'Chiroptera'").copy()
    wing["species"] = key(wing["scientificName.iucn"])
    calls["species"] = key(calls.Species).replace({
        "afronycteris_nanus":"neoromicia_nana", "laephotis_capensis":"neoromicia_capensis",
        "nycticeinops_schlieffenii":"nycticeinops_schlieffeni"})
    diet["species"] = key(diet.iucn2020_binomial)
    for source, cols in [(wing, WING), (calls, CALL), (diet, ["adult_mass_g", *DIET])]:
        keep = source.loc[source.species.isin(species), ["species", *cols]]
        data = data.merge(keep, on="species", how="left", validate="one_to_one")
    data.to_csv(HERE / "traits.csv", index=False)
    data.loc[data.species.isin(us)].merge(wing[['species','mass_g_physical']], on='species',
        how='left', validate='one_to_one').to_csv(HERE / 'greensboro_traits.csv', index=False)


if __name__ == "__main__":
    rebuild(Path(sys.argv[1]))
