"""Independent checks of the evidence, external scores, GIS support and record linkage."""
from pathlib import Path
import re

import numpy as np
import pandas as pd
import rasterio

HERE=Path(__file__).resolve().parent
BASE=HERE.parent.parent


def main():
    p=pd.read_csv(HERE/"paracou_t69.csv").set_index("species")
    sel=["phyllostomus_elongatus","phyllostomus_hastatus"]
    np.testing.assert_array_equal(p.loc[sel,["low","high"]],[[157,1],[34,22]])
    assert p.loc[sel].sum().sum()==214
    assert (p.sum().to_numpy()==[2444-30,304-2]).all()
    # Compare normalized capture rates directly against stored formulas using odds offsets.
    rate_high=(p.loc[sel,"high"]+.5)/2722
    rate_low=(p.loc[sel,"low"]+.5)/24957
    gap=np.diff(rate_high/(rate_high+rate_low)).item()
    s=pd.read_csv(HERE/"sister_forecasts.csv")
    q=s.query("target=='Paracou_all' and observation=='corrected' and model=='three_forests'").iloc[0]
    np.testing.assert_allclose(q.observed_gap,gap)
    old=pd.read_csv(BASE/"integrated_layer_transfer/sister_layers.csv")
    d=old[(old.a==sel[0]) & (old.cutoff==5) & (old.effort!="results_text")]
    np.testing.assert_allclose(q.predicted_gap,d.signed_gap.mean())
    assert np.isclose(q.overlap_error,q.gap_error)
    iw=pd.read_csv(HERE/"iwokrama_denominators.csv").set_index("species")
    assert tuple(iw.loc[sel[0],["solutions","minimum","maximum"]])==(24,1,24)
    assert tuple(iw.loc[sel[1],["solutions","minimum","maximum"]])==(1,11,11)
    e=pd.read_csv(HERE/"iwokrama_effort.csv")
    assert (e.gap_min>0).all()
    for forest, spp in [("Paracou",27),("Iwokrama",17)]:
        preds=pd.read_csv(HERE/"community_predictions.csv")
        pred=preds[(preds.forest==forest)&(preds.cutoff==5)&(preds.model=="three_forests")]
        assert len(pred)==spp
        a=pred.observed.to_numpy(); b=pred.predicted.to_numpy()
        idx=np.triu_indices(spp,1)
        deltas=np.subtract.outer(a,a)[idx]
        yhat=np.subtract.outer(b,b)[idx]
        scores=pd.read_csv(HERE/"community_scores.csv")
        rec=scores[(scores.forest==forest)&(scores.cutoff==5)&(scores.model=="three_forests")
                   &(scores["sample"]=="all")&(scores.scale=="observed")].iloc[0]
        np.testing.assert_allclose([rec.gap_mae,rec.shared_layer_mae,rec.overlap_mae],
             [abs(deltas-yhat).mean(),abs(deltas).mean(),abs(abs(deltas)-abs(yhat)).mean()])
    spatial=pd.read_csv(HERE/"spatial_overlap.csv")
    with rasterio.open(HERE/"paired_forest_layers.tif") as new,rasterio.open(BASE/"sister_species_layers/phyllostomus_layers.tif") as src:
        assert new.crs==src.crs and new.transform==src.transform and new.count==8
        for k,(model,cells) in enumerate([("constant",686),("height_ridge_25",68)]):
            grid=new.read()[4*k:4*k+4].astype(float).reshape(2,2,new.height,new.width)
            valid=grid[0,0]!=new.nodata
            assert valid.sum()==cells and np.all((grid!=new.nodata)==valid)
            joint=grid[:,:,valid]
            h=src.read([1,8])[:,valid]
            np.testing.assert_allclose(joint.sum(axis=1),h,rtol=1e-6)
            norm=joint / h.astype(float).sum(axis=1)[:,None,None]
            rec=spatial[(spatial.model==model)&(spatial.forest_threshold==50)].iloc[0]
            np.testing.assert_allclose(rec.two_layer_D,norm.min(axis=0).sum(),atol=1e-7)
    field=pd.read_csv(HERE/"site_support.csv")
    held=field[~field.site.eq("study_coordinate")]
    assert held.old_horizontal.all() and not held.old_vertical.any()
    assert len(held)==10 and len(held.drop_duplicates(["row","column"]))==5
    loc=pd.read_csv(HERE/"local_scores.csv")
    pa=loc.query("forest=='Paracou' and radius_km==3 and observation=='corrected'").set_index("model")
    assert pa.loc["height_25","error_min"] < pa.loc["constant","error_min"]
    assert pa.loc["height_25_masked_donors","error_min"] > pa.loc["constant_masked_donors","error_min"]
    m=pd.read_csv(HERE/"matched_vouchers.csv").query("same_year")
    assert m.voucher.is_unique and m.groupby("species").size().to_dict()=={"elongatus":16,"hastatus":3}
    assert set(m.groupby("site").species.nunique().loc[lambda x:x==2].index)=={"Cowfly_Camp","Pakatau_Falls"}
    cross=pd.read_csv(HERE/"shared_voucher_dates.csv")
    assert len(cross)==1 and not cross.both_exact_station_names.any()
    assert cross.iloc[0].elongatus_accessions=="JF455327.1" and cross.iloc[0].hastatus_accessions=="JF459228.1"
    for path in [HERE/"RESULTS_JA.md",HERE/"README.md",HERE.parent/"MANUSCRIPT_JA.md",
                 HERE.parent/"acoustic_resource_validation/MANUSCRIPT_EN.md"]:
        for url in re.findall(r"\]\(([^)]+)\)",path.read_text(encoding="utf-8")):
            if not url.startswith(("http:","https:","#")): assert (path.parent/url.split("#")[0]).exists(),url
    print("Verified capture totals, focal and community errors, reporting bounds, georeferenced bands, height sensitivity, vouchers and manuscript links.")


if __name__=="__main__":
    main()
