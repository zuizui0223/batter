"""Partition horizontal climatic suitability across two layers and compare overlap on common support."""
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

HERE = Path(__file__).resolve().parent
MAP = HERE.parent / "sister_species_layers/phyllostomus_layers.tif"
TAXA = ("elongatus","hastatus")


def main():
    with rasterio.open(MAP) as src:
        grid = dict(zip(src.descriptions,src.read(masked=True).astype(float)))
        profile = src.profile.copy()
    domain = ~np.ma.getmaskarray(grid["elongatus_observed_BDFFP_upper"])
    assert domain.sum()==211
    h = np.stack([grid[s+"_horizontal"][domain].data for s in TAXA])
    # Normalize each species over the same 211 cells before computing Schoener D.
    horizontal = h / h.sum(axis=1,keepdims=True)
    shared = np.min(horizontal,axis=0)
    scenarios = {"common_layer":np.full_like(horizontal,.5)}
    for model in ("observed_BDFFP","phylogeny_mass","interaction"):
        bands = [grid[s+"_"+model+"_upper"] for s in TAXA]
        assert all(np.array_equal(~np.ma.getmaskarray(b),domain) for b in bands)
        scenarios[model] = np.stack([b[domain].data for b in bands])/h
    observed = pd.read_csv(HERE/"sister_layers.csv").query(
        "a=='phyllostomus_elongatus' and source=='external' and cutoff==5"
    )
    for row in observed.itertuples():
        scenarios[row.forest+"_"+row.effort] = np.broadcast_to([[row.q_a],[row.q_b]],h.shape)
    results = []
    images = {}
    for name,q in scenarios.items():
        assert ((q>=0)&(q<=1)).all()
        weights = np.stack([horizontal*(1-q),horizontal*q])
        np.testing.assert_allclose(weights.sum(axis=0),horizontal)
        overlap = weights.min(axis=1).sum(axis=0)
        assert np.all(overlap <= shared+1e-12)
        results.append(dict(scenario=name,cells=int(domain.sum()),horizontal_D=shared.sum(),
                            two_layer_D=overlap.sum(),fraction_of_horizontal_overlap=overlap.sum()/shared.sum()))
        # Different physical heights at Catuaba enter only as a sensitivity in the table.
        if not name.startswith("Catuaba"):
            image=np.full(domain.shape,-9999.,dtype=np.float32)
            image[domain]=overlap/shared
            images[name]=image
    profile.update(count=len(images),nodata=-9999.,dtype="float32",compress="deflate")
    with rasterio.open(HERE/"paired_overlap.tif","w",**profile) as dst:
        for band,(name,image) in enumerate(images.items(),1):
            dst.write(image,band)
            dst.set_band_description(band,name)
        dst.update_tags(metric="fraction of horizontal overlap retained after two-layer allocation",
                        domain="same 211 shared climate-supported equal-area cells; normalized by species",
                        response="relative capture-space scenarios; no occupancy or mating probability")
    pd.DataFrame(results).to_csv(HERE/"geographic_overlap.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
