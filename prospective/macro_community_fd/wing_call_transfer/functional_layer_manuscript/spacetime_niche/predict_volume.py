"""Map conditional height-band probabilities over observed GEDI forest structure and solar night phases."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from pyproj import CRS,Transformer

from movement import HERE,PANELS,ZCOLS,attach,fit_predict,forest_profiles,points


def build(cache):
    geo=Transformer.from_crs(4326,6933,always_xy=True)
    filename=HERE/"conditional_height_time.nc"
    coverage=[]
    with Dataset(filename,"w") as nc:
        nc.title="Conditional bat flight height within 0-60 m by surveyed vegetation column and time since sunset"
        nc.scope="Illustrative predictions of height given horizontal position, time and flight. No horizontal occurrence probability."
        nc.model="All flight-domain fit after holdout scoring. Height-specific intercepts, local plant density, night phase."
        for panel in PANELS:
            raw,_=points(panel,cache)
            tr,_=attach(raw,panel,cache,100,365,True)
            tr=tr[tr.agl.between(0,60,inclusive="left")].copy()
            tr["bin"]=(tr.agl//10).astype(int)
            summary=dict(panel=panel,training_fixes=len(tr),training_animals=tr.id.nunique(),training_nights=tr.night.nunique(),cells=0)
            coverage.append(summary)
            if tr.id.nunique()<2 or tr.night.nunique()<2:continue
            s=pd.read_parquet(cache/(panel+"_all_gedi.parquet"))
            s=forest_profiles(s)
            x,y=geo.transform(s.longitude,s.latitude)
            s["x"]=np.floor(x/1000).astype(int)
            s["y"]=np.floor(y/1000).astype(int)
            for j in range(6):s[f"v{j}"]=s[ZCOLS[2*j:2*j+2]].mean(axis=1)
            sites=s.groupby(["y","x"])[[f"v{i}" for i in range(6)]].mean()
            sites["n_shots"]=s.groupby(["y","x"]).size()
            sites=sites[sites.n_shots>=3].reset_index()
            if sites.empty:continue
            xx=np.arange(sites.x.min(),sites.x.max()+1)
            yy=np.arange(sites.y.min(),sites.y.max()+1)
            yl=sites.y.to_numpy()-yy[0]
            xl=sites.x.to_numpy()-xx[0]
            grp=nc.createGroup(panel)
            grp.species,grp.region,grp.tracking_doi = (
                ("Hypsignathus monstrosus","Republic of the Congo","10.5441/001/1.278")
                if panel=="hypsignathus" else ("Phyllostomus hastatus","Panama","10.5441/001/1.322"))
            grp.vegetation="GEDI L2B V003 plant area volume density (5 m bands), collected within the campaign query window of +/-365 days"
            grp.horizontal_crs="EPSG:6933"
            for k,nv in [("x",len(xx)),("y",len(yy)),("height",6),("phase",3)]:grp.createDimension(k,nv)
            for name,arr,unit in [("x",1000*xx+500,"m"),("y",1000*yy+500,"m"),
                                  ("height",np.arange(5,60,10),"m"),("phase",[0,4,8],"hours since local sunset")]:
                v=grp.createVariable(name,"f8",(name,));v[:]=arr;v.units=unit
            grp["height"].long_name="Height band centre above ground, width 10 m"
            grp["phase"].long_name="Night phase start, last phase ends at sunrise"
            crs=grp.createVariable("crs","i4");crs.crs_wkt=CRS.from_epsg(6933).to_wkt()
            n=np.zeros((len(yy),len(xx)),dtype=np.int32);n[yl,xl]=sites.n_shots
            grp.createVariable("gedi_shots","i4",("y","x"),zlib=True)[:]=n
            v=grp.createVariable("height_probability","f4",("phase","height","y","x"),fill_value=-9999,zlib=True)
            v.grid_mapping="crs"
            v.units="1"
            v.long_name="Estimated probability of height band conditional on flight within 0 to 60 m at this location and phase"
            grid=np.ma.masked_all((3,6,len(yy),len(xx)),dtype=np.float32)
            for phase in (0,1,2):
                p=fit_predict(tr,sites.assign(phase=phase),"time_foliage",return_prob=True)
                assert np.allclose(p.sum(axis=1),1)
                for z in range(6):grid[phase,z,yl,xl]=p[:,z]
            v[:]=grid
            summary["cells"]=len(sites)
    with Dataset(filename) as nc:
        for group in nc.groups.values():
            v=group["height_probability"][:]
            assert np.allclose(v.sum(axis=1).compressed(),1,atol=1e-6)
            assert np.array_equal(~v.mask[0,0],group["gedi_shots"][:]>=3)
    pd.DataFrame(coverage).to_csv(HERE/"volume_coverage.csv",index=False)


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    build(ap.parse_args().cache)
