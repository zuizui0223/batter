"""Rebuild compact primary-source tables and the 20 dated matrices."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
FIELD = BASE / "sister_vertical_contact/field"
LAG = BASE / "foraging_transfer/lagged_activity"
SALTO = BASE / "functional_layer_manuscript/plant_wing_height/resource_reversal"

# Gomes et al. Table 1: 13 named species (codes cen1 and mol1 checked against
# the two published stratum counts); unresolved acoustic complexes stay out.
FG = dict(cen1="centronycteris_maximiliani", corbre="cormura_brevirostris",
          mol1="molossus_molossus", myorip="myotis_riparius", perkap="peropteryx_kappleri",
          permac="peropteryx_macrotis", pertri="peropteryx_trinitatis", pteali="pteronotus_alitonus",
          ptegym="pteronotus_gymnonotus", pterub="pteronotus_rubiginosus", sacbil="saccopteryx_bilineata",
          sacgym="saccopteryx_gymnura", saclep="saccopteryx_leptura")
ALIASES = {"artibeus_glaucus":"dermanura_glauca", "artibeus_phaeotis":"dermanura_phaeotis",
           "artibeus_anderseni":"dermanura_anderseni", "vampiressa_bidens":"vampyriscus_bidens",
           "vampiressa_brocki":"vampyriscus_brocki", "vampiressa_pusilla":"vampyressa_pusilla",
           "demanura_cinerea":"dermanura_cinerea", "vampyressa_pussila":"vampyressa_pusilla",
           "mesophylla_macconelli":"mesophylla_macconnelli"}


def canonical(name):
    key = name.strip().lower().replace(" ", "_")
    return ALIASES.get(key, key)


def prepare_salto():
    url = "https://raw.githubusercontent.com/karolportosupi/Bat-fruit-interaction/3d4ede895b9c5c2b9419f94458e3badb7440d932/Matriz_tres_estratos.txt"
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    assert sha256(response.content).hexdigest() == "5d2145aac9605d474333f3d560451a336254b529254be215bfcb244f06e2052c"
    from io import BytesIO
    diet = pd.read_csv(BytesIO(response.content), sep="\t", index_col=0)
    diet.columns = diet.columns.map(canonical)
    diet.index = diet.index.str.strip()
    diet.index.name = "plant_type"
    assert diet.shape == (37, 9) and diet.index.is_unique
    previous = pd.read_csv(SALTO / "salto_diet_genus.csv").set_index("species")
    assert (diet.sum().sort_index() == previous.all_interactions.sort_index()).all()
    diet.to_csv(HERE / "salto_food_types.csv", lineterminator="\n")


def prepare_guiana(raw_path):
    assert sha256(raw_path.read_bytes()).hexdigest() == "2fc73130d23ae4bbc173ce2c7d92bad50a171eb8887b9af64d1f22d88d26a902"
    src = pd.read_csv(raw_path)
    src["species"] = src.MANUAL_ID.str.lower().map(FG)
    src = src.dropna(subset="species")
    counts = src.groupby(["MANUAL_ID","Position_color"]).size().reset_index(name="n")
    counts["layer"] = counts.Position_color.str.split(".").str[0]
    table = counts.pivot_table(index="MANUAL_ID",columns="layer",values="n",aggfunc="sum",fill_value=0)
    assert tuple(table.loc["cen1",["below","above"]]) == (1270,944)
    assert tuple(table.loc["mol1",["below","above"]]) == (0,20)
    labels = pd.read_csv(LAG / "file_positions.csv.gz")
    src = src.merge(labels, left_on=["IN.FILE","Position_color"],right_on=["file","position"],
                    how="left",validate="many_to_one")
    assert src.unique_match.notna().all()
    src = src[src.unique_match].copy()
    src[["layer","station"]] = src.position.str.split(".",regex=False,expand=True)
    src["timestamp"] = pd.to_datetime(src.DATE+" "+src.TIME,format="%d/%m/%Y %H:%M:%S").dt.floor("h")
    reference = pd.read_csv(LAG / "recording_checked/paired_windows.csv.gz").query("landscape=='Nouragues'")
    windows = reference[["station","date","hour"]].drop_duplicates().copy()
    assert len(windows) == 124 and windows.date.nunique() == 9
    windows["timestamp"] = pd.to_datetime(windows.date) + pd.to_timedelta(windows.hour + 24*(windows.hour<12),unit="h")
    events = src.merge(windows,on=["station","timestamp"],validate="many_to_one")
    group = ["station","date","hour","species"]
    data = events.groupby(group + ["layer"]).size().unstack(fill_value=0).reset_index().rename(
        columns={"above":"high","below":"low"})
    check = reference.merge(data,on=group,how="left",suffixes=("_old",""),validate="one_to_one").fillna(0)
    assert all((check[col] == check[col+"_old"]).all() for col in ["low","high"])
    data[group+["low","high"]].to_csv(HERE/"nouragues_counts.csv",index=False,lineterminator="\n")


def prepare_trees(archive):
    sys.path.insert(0,str(BASE/"sister_species_layers"))
    from dated_layers import extract
    src = pd.read_csv(FIELD/"itaya_table2.csv")
    taxa = set(src.species.map(canonical)) | set(FG.values()) | set(pd.read_csv(HERE/"salto_food_types.csv").columns[1:])
    extract(archive, taxa, HERE/"ages.npz")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("phylo_archive_dir",type=Path)
    ap.add_argument("guiana_annotations",type=Path)
    args = ap.parse_args()
    prepare_salto()
    prepare_guiana(args.guiana_annotations)
    prepare_trees(args.phylo_archive_dir)
