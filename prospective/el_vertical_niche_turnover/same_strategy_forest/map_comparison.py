"""Match real dyads to the archived 71-species map and independent forest folds."""
import netCDF4 as nc
import numpy as np
import pandas as pd
from inputs import HERE,ROOT,write,database
from forest_pairs import comparisons,recurrent,balanced,credit,SITE

SDM=ROOT/"prospective/age_vertical_separation"


def arrays():
    with nc.Dataset(SDM/"bat_divergence_layer_sdm.nc") as ds:
        state=list(ds["scenario"][:]).index("brownian")
        names=list(ds["species"][:])
        q=ds["upper_fraction"][state].filled(np.nan)
        h=ds["horizontal_suitability"][:].filled(np.nan)
        rel=ds["relative_suitability"][state].filled(np.nan)
        match=np.isfinite(h)&np.isfinite(q)
        assert np.nanmax(np.abs((rel.sum(axis=1)-h)[match]))<2e-6
        return names,np.where((h>0)&np.isfinite(h),q,np.nan),ds["lon"][:],ds["lat"][:]


def main():
    names,q,_,_=arrays()
    data,panels=comparisons(database()[0])
    field=recurrent(data)
    field=field[field.method=="capture"].copy()
    maps=[]
    for (a,b),g in field.groupby(["a","b"]):
        cells=np.array([])
        if a in names and b in names:
            v=100*(q[names.index(b)]-q[names.index(a)])
            cells=v[np.isfinite(v)]
        if len(cells):
            vals=np.quantile(cells,[0,.5,1])
            agree=credit(vals[1],g.delta).mean()
        else:
            vals=[np.nan]*3
            agree=np.nan
        maps.append((a,b,len(g),g.delta.min(),g.delta.max(),len(cells),*vals,agree))
    write(pd.DataFrame(maps,columns=["a","b","forests","observed_min","observed_max","positive_common_cells","map_min","map_median","map_max","map_order_agreement"]),"map_dyads")
    panel=panels.merge(field[SITE],on=SITE,validate="many_to_one")
    scores=pd.read_csv(SDM/"sdm_held_pairs.csv.gz").query("cut==5 and split=='forest'")
    keys=["forest","condition","a","b"]
    assert not panel.duplicated(keys).any() and not scores.duplicated(keys).any()
    matched=panel.merge(scores,on=keys,how="left",validate="one_to_one")
    write(matched,"map_held_panel_join")
    rows=[]
    for name,g in [("all_held",matched),("mapped_high_overlap",matched[matched.projection_support.eq(True)&(matched.climate_D>=.8)&(matched.Jaccard>0)])]:
        g=g.dropna(subset=["brownian"])
        by=g.groupby(["forest","a","b"],as_index=False).agg(gain=("brownian","mean"),identity=("species_identity","mean"))
        if by.empty: continue
        rows.append(dict(scope=name,panels=len(g),forest_pairs=len(by),pairs=len(by[["a","b"]].drop_duplicates()),
                  forests=by.forest.nunique(),bm_gain=balanced(by,by.gain),identity_gain=balanced(by,by.identity),
                  forests_bm_improved=int((by.groupby("forest").gain.mean()>0).sum())))
    write(pd.DataFrame(rows),"map_held_summary")


if __name__=="__main__":
    main()
