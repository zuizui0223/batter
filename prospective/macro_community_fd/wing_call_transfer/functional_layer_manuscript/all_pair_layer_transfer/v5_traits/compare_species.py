"""Join V2/V3 GPS taxa to existing trait sources, and recompute unrelated trait tests."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd

from replay import HERE

PAPER=HERE.parents[1]
BASE=PAPER.parent
TAXA=["eidolon_helvum","hypsignathus_monstrosus","phyllostomus_hastatus"]


def main(combine_file, mapfile):
    wing=pd.read_csv(BASE/"outputs/macro_foraging_wings/species.csv").set_index("id")
    assert sha256(combine_file.read_bytes()).hexdigest()=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92"
    diet=pd.read_csv(combine_file,low_memory=False)
    diet["species"]=diet.phylacine_binomial.str.lower().str.replace(" ","_")
    diet=diet[diet.species.isin(TAXA)].set_index("species")
    assert diet.index.is_unique
    voice=pd.read_csv(BASE/"sister_vertical_contact/macro_traits/conenna_species.csv").set_index("species")
    frame=wing.loc[TAXA,["AR","WL_N_m2","reference_count"]].join(
        diet[["dphy_plant","dphy_invertebrate","dphy_vertebrate"]]).join(voice[["peak.f","duration"]])
    frame["in_behavior_v5"]=[True,False,False]
    frame.index.name="species"
    frame.to_csv(HERE/"species_traits.csv",float_format="%.10g",lineterminator="\n")
    rows=[]
    for cutoff in (5,10):
        base=PAPER/"acoustic_resource_validation"
        s=pd.read_csv(base/"component_scores.csv").query("source=='core' and split=='forest' and domain=='original' and cutoff==@cutoff")
        y=pd.read_csv(base/"species_predictions.csv").query("source=='core' and split=='forest' and cutoff==@cutoff and model=='all'")
        assert not set(TAXA)&set(y.species)
        for outcome in ["logloss","gap_mae"]:
            w=s.pivot(index="forest",columns="model",values=outcome)
            rows.append(dict(test="upper_activity_calls_given_wing",response=outcome,minimum=cutoff,
                             species=y.species.nunique(),forest=w.shape[0],cells=len(y),baseline=w.wing.mean(),
                             traits=w["all"].mean(),forests_improved=(w["all"]<w.wing).sum()))
    atlas=pd.read_csv(PAPER/"height_sdm/trait_validation.csv")
    y=atlas.pivot(index=["forest","species"],columns="model",values="log_loss")
    s=y.groupby("forest").mean()
    assert not set(TAXA)&set(atlas.species)
    rows.append(dict(test="stratified_height_given_phylogeny",response="logloss",minimum=np.nan,
                     species=atlas.species.nunique(),forest=len(s),cells=len(y),baseline=s.phylogeny.mean(),
                     traits=s.wing_call_phylogeny.mean(),forests_improved=(s.wing_call_phylogeny<s.phylogeny).sum()))
    pd.DataFrame(rows).to_csv(HERE/"independent_species_scores.csv",index=False,float_format="%.10g",lineterminator="\n")
    file=pd.read_csv(mapfile)
    p=file.pivot(index=["east_m","north_m","recorded_height_lo","recorded_height_hi"],columns="condition",values="probability")
    assert file.shape[0]==58960 and p.shape==(29480,2) and np.allclose(p.sum(),1)
    height=p.groupby("recorded_height_lo").sum()
    horiz=p.groupby(level=["east_m","north_m"]).sum()
    assert len(horiz)==2948 and len(height)==10
    check=dict(rows=len(file),horiz_cells=len(horiz),height_bins=len(height),tv=abs(p.C-p.F).sum()/2,
               horizontal_tv=abs(horiz.C-horiz.F).sum()/2,
               above_100=height.loc[height.index>=100].sum().to_dict(),
               below_zero=height.loc[height.index<0].sum().to_dict())
    assert np.isclose(check["tv"],.065773,atol=1e-6)
    (HERE/"map_verification.json").write_text(json.dumps(check,indent=2)+"\n",encoding="utf8")
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("combine_reported_v4",type=Path)
    ap.add_argument("v5_voxel_csv",type=Path)
    args=ap.parse_args()
    main(args.combine_reported_v4,args.v5_voxel_csv)
