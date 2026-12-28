"""Compare 2D and 3D on identical mapped cells and record presence-only field support."""
from argparse import ArgumentParser
from pathlib import Path
from zipfile import ZipFile
import sys

from netCDF4 import Dataset
import numpy as np
import pandas as pd

from analysis import HERE,save
sys.path.insert(0,str(HERE.parent.parent/"sister_species_layers"))
from extract_sisters import read_ranges


def audit(archive):
    meta=pd.read_csv(HERE/"sdm_forest_inputs.csv")
    field=pd.read_csv(HERE/"field_inventory.csv").query("method=='capture' and tree_match and records>=5")
    field=field[field.groupby(["forest","condition"]).forest.transform("size")>=2]
    d=field.merge(meta,on="forest",validate="many_to_one")
    pairs=pd.read_csv(HERE/"pair_scores.csv.gz").query("method=='capture' and scenario=='primary'")
    report=[]
    with Dataset(HERE/"bat_layer_sdm.nc") as ds:
        names=list(ds["species"][:])
        ix={s:i for i,s in enumerate(names)}
        H=ds["horizontal_suitability"][:].filled(np.nan)
        Z=ds["relative_suitability"][1].filled(np.nan)
        ranked=set(d.species)
        with ZipFile(archive) as z:
            masks=read_ranges(z,sorted(ranked))
        presence=d[["forest","species","row","column"]].drop_duplicates().copy()
        presence["in_horizontal_range"]=[masks[r.species][r.row,r.column] for r in presence.itertuples()]
        presence["in_exported_volume"]=[np.isfinite(H[ix[r.species],r.row,r.column]) for r in presence.itertuples()]
        presence=presence.merge(meta[["forest","wood_fraction","canopy"]],on="forest",validate="many_to_one")
        presence["enough_woody_cover"]=presence.wood_fraction>=.5
        assert np.array_equal(presence.in_exported_volume,presence.in_horizontal_range & presence.enough_woody_cover)
        save(presence,"map_field_presence.csv")
        for r in pairs.itertuples():
            if r.a not in ix or r.b not in ix:
                continue
            ids=[ix[r.a],ix[r.b]]
            hs=H[ids]
            ok=np.isfinite(hs).all(axis=0)
            if not ok.any():
                continue
            h=hs[:,ok].astype(float)
            v=Z[ids][:,:,ok].astype(float)
            hd=np.minimum(*(h/h.sum(axis=1)[:,None])).sum()
            zd=np.minimum(*(v/v.sum(axis=(1,2))[:,None,None])).sum()
            assert zd<=hd+1e-7 and 0<=zd<=1+1e-7
            report.append((r.a,r.b,int(ok.sum()),hd,zd,r.eligible_forests,r.BM_positive,r.BM))
    save(pd.DataFrame(report,columns=["a","b","shared_cells","horizontal_D","layered_D",
                                      "scored_forests","positive_forests","mean_BM_holdout_gain"]),
         "map_pair_overlap.csv.gz")


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("archive",type=Path)
    audit(p.parse_args().archive)
