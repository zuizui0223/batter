"""Fit three geographic two-stratum capture models and score held forests."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace
import sys
import json
import hashlib

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.special import expit
from threadpoolctl import threadpool_limits
from evolution import BASE,OUT

MODELS=["species_identity","brownian","saturating_10Ma"]


def correlations(ages):
    root=ages.max(axis=(1,2),keepdims=True)
    result=[np.eye(ages.shape[1]),(1-ages/root).mean(0),
            ((2**(-ages/10)-2**(-root/10))/(1-2**(-root/10))).mean(0)]
    for k in result:
        np.testing.assert_allclose(np.diag(k),1)
        assert np.linalg.eigvalsh(k).min()>-1e-9
    return result


def validate(data,ks,geo,masktable,source):
    from analysis import table_gains
    from layer_sdm import CANOPY,EXTERNAL,make_predictor
    rows=[]
    for cut in (5,10):
        g=data[data.records>=cut]
        g=g[g.groupby(["forest","condition"]).species.transform("size")>=2]
        for split in ["forest","five_together"]:
            for forest in sorted(g.forest.unique() if split=="forest" else EXTERNAL):
                train=g[g.forest!=forest] if split=="forest" else g[~g.forest.isin(EXTERNAL)]
                test=g[g.forest==forest].reset_index(drop=True)
                assert forest not in train.forest.unique()
                if test.empty:continue
                predict=np.stack([make_predictor(train,k,CANOPY)(test) for k in ks],axis=1)
                for cond,panel in test.groupby("condition"):
                    assert panel.effort_ratio.nunique()==1
                    for a,b in combinations(panel.itertuples(),2):
                        h=int(a.high+b.high);n1,n2=int(a.records),int(b.records)
                        if max(0,h-n1)==min(h,n2):continue
                        r=SimpleNamespace(upper=h,n_a=n1,n_b=n2,upper_b=int(b.high))
                        ds=predict[b.Index]-predict[a.Index]
                        score=np.array(table_gains(r,ds))/(n1+n2)
                        pair=tuple(sorted((a.species,b.species)));distance=geo.get(pair,(np.nan,np.nan))
                        supported=(masktable.get((forest,a.species),False) and masktable.get((forest,b.species),False)
                                   and train.canopy.min()<=a.canopy<=train.canopy.max())
                        rows.append((cut,split,forest,cond,*pair,*distance,supported,*score))
    detail=pd.DataFrame(rows,columns=["cut","split","forest","condition","a","b","climate_D","Jaccard","projection_support",*MODELS])
    detail.to_csv(OUT/"sdm_held_pairs.csv.gz",index=False)
    forests=[];results=[]
    for scope,h in [("all",detail),("high_overlap",detail.query("climate_D>=.8 and Jaccard>0"))]:
        for support,s in [("all_records",h),("in_map_and_training_envelope",h[h.projection_support])]:
            for (cut,split),g in s.groupby(["cut","split"]):
                by=g.groupby(["forest","condition"])[MODELS].mean().groupby(level="forest").mean()
                forests.append(by.reset_index().assign(cut=cut,split=split,scope=scope,support=support))
                results.append(dict(cut=cut,split=split,scope=scope,support=support,n_forests=len(by),
                    pairs=len(g[["a","b"]].drop_duplicates()),pair_panels=len(g),**by.mean().to_dict(),
                    bm_vs_id=(by.brownian-by.species_identity).mean(),
                    ou_vs_id=(by.saturating_10Ma-by.species_identity).mean(),
                    n_bm_beats_id=int((by.brownian>by.species_identity).sum())))
    forest=pd.concat(forests,ignore_index=True)
    forest.to_csv(OUT/"sdm_held_forests.csv",index=False)
    summary=pd.DataFrame(results)
    summary.to_csv(OUT/"sdm_validation.csv",index=False)
    # Replay identical point predictions for the reference member across all eligible held forests.
    gold=pd.read_csv(source/"sdm_held_forests.csv").query("roster=='all' and model=='canopy_BM'").rename(columns={"holdout":"split"})
    gold["split"]=gold.split.replace({"one_forest":"forest"})
    # The archive first averaged repeat conditions per pair, then averaged pairs.
    # The new primary result gives its two conditions equal weight.
    old_weight=(detail.query("cut==5").groupby(["split","forest","a","b"]).brownian.mean()
                .groupby(level=["split","forest"]).mean().reset_index())
    replay=old_weight.merge(gold,on=["split","forest"],validate="one_to_one")
    assert len(replay)==len(gold)==18
    np.testing.assert_allclose(replay.brownian,replay.gain,atol=1e-8)
    print(summary.query("cut==5 and support=='all_records'").round(6).to_string(index=False))
    return float((replay.brownian-replay.gain).abs().max())


def geographic(source,train,ks,names,ages,geo):
    from layer_sdm import CANOPY,make_predictor
    nc=source/"bat_layer_sdm.nc"
    with Dataset(nc) as inp:
        avail=inp["horizontal_suitability"][:]
        keep=~np.ma.getmaskarray(avail).all(axis=(1,2))
        sp=np.asarray(inp["species"][:])[keep]
        rook=avail[keep].filled(np.nan)
        r,c=np.where(np.any(np.isfinite(rook),axis=0))
        ys=slice(r.min(),r.max()+1);xs=slice(c.min(),c.max()+1)
        h=rook[:,ys,xs].astype(np.float64)
        ref=inp["relative_suitability"][1][:,1,:,:][keep,ys,xs].filled(np.nan)
        old95=inp["upper_fraction_bounds"][1][keep,:,ys,xs].filled(np.nan)
        x=inp["x"][xs];y=inp["y"][ys]
        lat=inp["lat"][ys,xs];lon=inp["lon"][ys,xs]
        ht=inp["woody_canopy_height"][ys,xs].filled(np.nan)
        cover=inp["woody_fraction"][ys,xs].filled(np.nan)
        crs={k:inp["crs"].getncattr(k) for k in inp["crs"].ncattrs()}
        resolution=inp.horizontal_resolution_m
        assert list(inp["layer"][:])==["lower","upper"] and inp["model"][1]=="canopy_BM"
    support=np.isfinite(h); places=support.any(0)
    assert keep.sum()==71 and support.sum()==28810 and places.sum()==619
    assert np.all((ht[places]>=train.canopy.min()-1e-5)&(ht[places]<=train.canopy.max()+1e-5))
    assert np.min(cover[places])>=.5
    si,iy,ix=np.where(support);tip=np.array([list(names).index(n) for n in sp])
    q=np.full((3,*h.shape),np.nan);intervals=np.full((3,2,*h.shape),np.nan)
    for model,k in enumerate(ks):
        fit=make_predictor(train,k,CANOPY)
        for idx in np.array_split(np.arange(len(si)),12):
            s,j,i=si[idx],iy[idx],ix[idx]
            eta,sd=fit(pd.DataFrame({"tip":tip[s],"canopy":ht[j,i].astype(float)}),interval=True)
            q[model,s,j,i]=expit(eta)
            intervals[model,0,s,j,i]=expit(eta-1.96*sd); intervals[model,1,s,j,i]=expit(eta+1.96*sd)
    volume=np.stack([h*(1-q),h*q],axis=2)
    error=float(np.nanmax(np.abs(ref-volume[1,:,1])))
    np.testing.assert_allclose(volume[1,:,1],ref,atol=2e-6,equal_nan=True)
    np.testing.assert_allclose(intervals[1],old95.transpose(1,0,2,3),atol=2e-6,equal_nan=True)
    # Informative age pairs depend only on geographical co-support, not their predicted values.
    ai,bi=np.triu_indices(len(sp),1)
    ok=np.array([((v:=geo.get(tuple(sorted((sp[a],sp[b]))))) is not None and v[0]>=.8 and v[1]>0) for a,b in zip(ai,bi)])
    ai,bi=ai[ok],bi[ok]
    logt=np.log2(ages[:,tip[ai],tip[bi]]).mean(axis=0)
    slope=np.full((3,*places.shape),np.nan)
    pair_count=np.zeros(places.shape,int)
    for r,c in zip(*np.where(places)):
        good=support[ai,r,c]&support[bi,r,c];pair_count[r,c]=good.sum()
        if good.sum()<3 or np.ptp(logt[good])<1e-9:continue
        tx=logt[good]-logt[good].mean()
        delta=np.abs(q[:,ai[good],r,c]-q[:,bi[good],r,c])
        slope[:,r,c]=(delta@tx)/(tx@tx)

    target=OUT/"bat_divergence_layer_sdm.nc"
    with Dataset(target,"w",format="NETCDF4") as ds:
        ds.Conventions="CF-1.8";ds.title="Dated-phylogeny scenarios for forest-layer capture suitability"
        ds.description="Upper/lower are survey strata, not fixed meter bins. H is inherited climate/range relative suitability. New layer model refits use the same training archive. Not speciation rates."
        ds.horizontal_resolution_m=resolution
        ds.source_horizontal_sha256=hashlib.sha256(nc.read_bytes()).hexdigest()
        for name,l in [("scenario",3),("species",len(sp)),("layer",2),("bound",2),("y",len(y)),("x",len(x))]:
            ds.createDimension(name,l)
        for name,s in [("scenario",MODELS),("species",sp),("layer",["lower","upper"]),("bound",["p025","p975"])]:
            ds.createVariable(name,str,(name,))[:]=np.array(s,dtype=object)
        for name,data,std in [("x",x,"projection_x_coordinate"),("y",y,"projection_y_coordinate")]:
            v=ds.createVariable(name,"f8",(name,));v[:]=data;v.standard_name=std;v.units="m"
        ds.createVariable("crs","i4").setncatts(crs)
        def write(name,arr,dims,unit,description):
            v=ds.createVariable(name,"f4",dims.split(),zlib=True,complevel=5,fill_value=-9999.)
            v[:]=np.ma.masked_invalid(arr);v.units=unit;v.long_name=description
            if name not in ["lon","lat"]:
                v.grid_mapping="crs";v.coordinates="lat lon"
        write("lat",lat,"y x","degrees_north","latitude");write("lon",lon,"y x","degrees_east","longitude")
        write("canopy_height",ht,"y x","m","Mean woody canopy height within the coarse cell")
        write("woody_fraction",cover,"y x","1","Woody cover fraction")
        write("horizontal_suitability",h,"species y x","1","Previous relative range and climate suitability")
        write("upper_fraction",q,"scenario species y x","1","Equal-effort predicted upper fraction of captures")
        write("upper_fraction_bounds",intervals,"scenario bound species y x","1","Working 95% interval for the fraction in a new forest")
        write("relative_suitability",volume,"scenario species layer y x","1","Horizontal suitability allocated to a categorical layer")
        write("age_disparity_slope",slope,"scenario y x","1","Predicted change in upper-fraction disparity per doubling of MRCA age; descriptive map")
        v=ds.createVariable("high_overlap_pair_count","i4",("y","x"),zlib=True,fill_value=-1)
        v[:]=np.ma.array(pair_count,mask=~places);v.coordinates="lat lon";v.grid_mapping="crs"
    with Dataset(target) as check:
        vv=check["relative_suitability"][:].filled(np.nan)
        for m in range(3):
            np.testing.assert_allclose(vv[m].sum(axis=1),h,atol=1.e-7,equal_nan=True)
            assert np.array_equal(np.isfinite(vv[m,:,0]),support) and np.nanmin(vv[m])>=0
        vq=check["upper_fraction"][:].filled(np.nan)
        bounds=check["upper_fraction_bounds"][:].filled(np.nan)
        for m in range(3):
            assert np.all(bounds[m,0][support]<=vq[m][support]) and np.all(vq[m][support]<=bounds[m,1][support])
    return {"species":len(sp),"sites":int(train.forest.nunique()),"training_rows":len(train),
        "training_species":int(train.species.nunique()),"active_cells":int(places.sum()),
        "species_cells":int(support.sum()),"values_per_model":int(support.sum()*2),"map_reference_max_error":error,
        "range_km":float(resolution/1000),"computed_slope_cells":int(np.isfinite(slope[1]).sum()),
        "output_sha256":hashlib.sha256(target.read_bytes()).hexdigest()}


def main(repo):
    source=repo/BASE;sys.path.insert(0,str(source))
    from analysis import counted
    tree=np.load(source/"node_ages.npz");names=tree["names"];ages=tree["ages_ma"]
    ks=correlations(ages)
    g=pd.read_csv(source/"field_inventory.csv").query("method=='capture' and records>=5 and tree_match and forest!='PedrasGrandes'")
    coords=pd.read_csv(source/"sdm_forest_inputs.csv")
    g=g.merge(coords,on="forest",validate="many_to_one")
    g=counted(g[g.groupby(["forest","condition"]).species.transform("size")>=2])
    g["tip"]=g.species.map(dict(zip(names,range(len(names)))))
    assert g.forest.nunique()==13 and not g.tip.isna().any()
    h=pd.read_csv(source/"horizontal.csv");geo={(r.a,r.b):(r.climate_D,r.range_Jaccard) for r in h.itertuples()}
    fields=pd.read_csv(source/"map_field_presence.csv")
    mask={(r.forest,r.species):r.in_exported_volume for r in fields.itertuples()}
    e=validate(g,ks,geo,mask,source)
    meta=geographic(source,g,ks,names,ages,geo)
    meta["held_reference_max_error"]=e
    (OUT/"map_verification.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
    print(meta)


if __name__=="__main__":
    p=ArgumentParser();p.add_argument("repo",type=Path)
    with threadpool_limits(limits=1):main(p.parse_args().repo)
