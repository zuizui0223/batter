"""Map two-layer allocations on the atlas' fixed Amazonian evergreen comparison window."""
from argparse import ArgumentParser
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import binary_dilation
from scipy.special import expit

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
GUIANAS = BASE / "functional_layer_manuscript/guianas_layer_forecast"
sys.path[:0] = [str(BASE/"resource_climate_layers"),str(BASE/"sister_species_layers")]
from extract_sisters import read_ranges
from map_layers import range_prediction

FOCAL = ("phyllostomus_elongatus","phyllostomus_hastatus")


def main(archive):
    df = pd.read_csv(HERE/"exact_pair_counts.csv")
    f = df[(df.minimum>=5)&df.effort_ratio.gt(0)&(df.low_a+df.low_b>0)&(df.high_a+df.high_b>0)].copy()
    for s in ("a","b"):
        hi,lo = f["high_"+s]+.5, f["low_"+s]+.5
        f["q_"+s] = hi/(hi+lo*f.effort_ratio)
        hi,lo = f["high_"+s], f["low_"+s]
        f["raw_"+s] = hi/(hi+lo*f.effort_ratio)
    scenarios = []
    for (a,b),part in f.groupby(["a","b"]):
        if (a,b)==FOCAL:
            part=part[part.forest.isin(["BDFFP","Amana","Catuaba"])]
        q = part.groupby("forest")[["q_a","q_b"]].mean()
        if len(q):
            scenarios.append((a,b,"observed_donors","|".join(q.index),*q.mean()))
            raw = part.groupby("forest")[["raw_a","raw_b"]].mean()
            scenarios.append((a,b,"observed_no_pseudocount","|".join(raw.index),*raw.mean()))
    held = pd.read_csv(HERE/"forest_holdouts.csv").query("minimum==5 and forest=='Paracou' and cohort=='joint_HME3'")
    for m in held.itertuples():
        scenarios.append((m.a,m.b,"holdout_"+m.model,"exclude_Paracou_and_focal_genera",m.predicted_q_a,m.predicted_q_b))
    names = sorted({s for a,b,*_ in scenarios for s in (a,b)})
    with ZipFile(archive) as z:
        masks = read_ranges(z,names)
    grid=np.load(BASE/"resource_climate_layers/climate_grid.npz")
    climate=np.stack([grid["temp"],np.log1p(grid["rain"])],axis=-1)
    land=np.isfinite(climate).all(axis=-1)
    with rasterio.open(GUIANAS/"paired_forest_layers.tif") as src:
        profile=src.profile
        window=src.read(1)!=src.nodata
        old_h=np.stack((src.read(1)+src.read(2),src.read(3)+src.read(4)))
    assert window.sum()==686 and window.shape==land.shape
    horizontal={}
    for s in names:
        area=masks[s]&window&land
        vals=np.full(window.shape,np.nan)
        if area.any():
            fit=land&binary_dilation(masks[s],structure=np.ones((3,3)),iterations=10)
            vals[area]=expit(range_prediction(climate[fit].astype(float),masks[s][fit],climate[area]))
        horizontal[s]=vals
    for j,s in enumerate(FOCAL):
        assert np.max(np.abs(horizontal[s][window]-old_h[j][window])) < 1e-5
    output=[];metadata=[]
    for a,b,label,donors,qa,qb in scenarios:
        h=np.stack([horizontal[a],horizontal[b]]); valid=np.isfinite(h).all(axis=0)
        if not valid.any():
            metadata.append(dict(a=a,b=b,model=label,source=donors,cells=0));continue
        h=h[:,valid]; norm=h/h.sum(axis=1)[:,None]
        probs=np.array([qa,qb])[:,None]
        dh=np.minimum(*norm).sum()
        dz=sum(np.minimum(*(norm*pr)).sum() for pr in (1-probs,probs))
        assert 0<=dz<=dh+1e-9
        id=len(metadata)+1
        for j in range(2):
            for name,weight in [("lower",1-probs[j,0]),("upper",probs[j,0])]:
                arr=np.full(window.shape,-9999,dtype="float32")
                arr[valid]=h[j]*weight
                output.append((f"{id}_{[a,b][j]}_{name}",arr))
        metadata.append(dict(a=a,b=b,model=label,source=donors,cells=int(valid.sum()),q_a=qa,q_b=qb,
                             horizontal_D=dh,two_layer_D=dz,first_band=len(output)-3))
    scores=pd.DataFrame(metadata)
    scores.to_csv(HERE/"layer_overlap.csv",index=False,float_format="%.10g",lineterminator="\n")
    profile.update(dtype="float32",count=len(output),nodata=-9999,compress="deflate")
    with rasterio.open(HERE/"sister_layer_scenarios.tif","w",**profile) as dst:
        for i,(name,arr) in enumerate(output,1):
            dst.write(arr,i);dst.set_band_description(i,name)
        dst.update_tags(horizontal="balanced climate range-map score; same 686-cell comparison window; restrict to shared mapped range",
                        vertical="forest capture stratum, not exact elevation or absolute occupancy; allocations constant by scenario",
                        source="PHYLACINE, WorldClim, EarthEnv full broadleaf occurrence >=50%, published field counts",
                        metadata="layer_overlap.csv")
    print(scores[["a","b","model","cells","horizontal_D","two_layer_D"]].to_string(index=False))


if __name__=="__main__":
    parser=ArgumentParser();parser.add_argument("phylacine",type=Path)
    main(parser.parse_args().phylacine)
