"""Extract the Italian supplements with fixed source hashes, explicit taxa and effort."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
from urllib.request import urlopen

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
STEM = "https://ars.els-cdn.com/content/image/1-s2.0-S0378112726008807-mmc"
DIGESTS = ["7220410f012954b82ae12d33a06d0a6ff70abb66aaa7e17a5aaaf874242f9259",
           "adcfc18635b5f7d804dad496f3f5108f642a86ba4aaec6d90a932c724148531d"]
MOTHS = ["Agrotis ipsilon","Alcis bastelbergi","Amata phegea","Arctornis l-nigrum",
         "Biston betularia","Lymantria monacha","Crambus pascuella","Tuta absoluta",
         "Eilema caniola","Orgyia antiqua","Catocala ilia","Pscoparia basistrigalis",
         "Eudonia lacustrata","Tineola bisselliella"]
FLIES = ["Scathophaga stercoraria","Brevicornu foliatum","Pseudolynchia canariensis","Cylindromyia rufipes"]


def extract(folder):
    sheets=[]
    folder.mkdir(exist_ok=True,parents=True)
    for i,digest in enumerate(DIGESTS,1):
        path=folder/f"cistrone_s{i}.xlsx"
        raw=path.read_bytes() if path.exists() else urlopen(f"{STEM}{i}.xlsx",timeout=40).read()
        assert sha256(raw).hexdigest()==digest
        if not path.exists():
            path.write_bytes(raw)
        sheets.append(pd.read_excel(path,sheet_name="Data",skiprows=[1] if i==1 else None))
    insect,bat=sheets
    keys=["Plot","Stratum"]
    assert len(insect)==40 and not insect.duplicated(keys).any() and insect.n_traps.eq(1).all()
    assert len(bat)==80 and not bat.duplicated(keys+["Night"]).any() and bat.groupby(keys).Night.nunique().eq(2).all()
    assert set(bat.Night)=={1,2} and set(insect.Stratum)==set(bat.Stratum)=={"ground","canopy"}
    taxa=insect.columns[6:29]
    assert len(taxa)==23 and (insect[taxa].sum(axis=1)==insect.Total_individuals).all() and insect.Total_individuals.sum()==1123
    insect["moths"]=insect[MOTHS].sum(axis=1)
    insect["flies"]=insect[FLIES].sum(axis=1)
    bats=bat.columns[3:20]
    assert len(bats)==17 and (bat[bats].sum(axis=1)==bat.Total_bat_passes).all() and bat.Total_bat_passes.sum()==1301
    assert np.allclose(insect["Clear_canopy_%"]+insect["Canopy_cover_%"],100,atol=.1)
    assert "Recorder_height_m" not in bat.columns
    named=[s for s in bats if re.fullmatch("[A-Z][a-z]+ [a-z]+",s)]
    bat.groupby(keys)[list(bats)].sum().stack().rename("passes").rename_axis(["plot","layer","taxon"]).reset_index().assign(
        exact_species=lambda x:x.taxon.isin(named)).to_csv(HERE/"italy_passes.csv",index=False)
    site=bat[keys+["Mean_tree_height_m","Mean_basal_area_m2_ha","Mean_DBH_cm"]].drop_duplicates()
    merged=insect[keys+["n_traps","Height_m","Clear_canopy_%","moths","flies","Total_individuals"]].merge(
        site,on=keys,how="outer",validate="one_to_one",indicator=True)
    assert len(merged)==40 and merged._merge.eq("both").all()
    merged.drop(columns="_merge").rename(columns={"Plot":"plot","Stratum":"layer","Height_m":"trap_height_m",
          "Clear_canopy_%":"open_sky_pct"}).to_csv(HERE/"italy_structure_prey.csv",index=False)
    print(len(named),"exact taxa;",len(bats)-len(named),"uncertain or grouped;",len(merged),"plot-layers")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("source_folder",type=Path)
    extract(parser.parse_args().source_folder)
