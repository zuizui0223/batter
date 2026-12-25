"""Compare the two species in the exact coarsened grid cell containing each survey."""
import io
import subprocess
import zipfile

import netCDF4 as nc
import numpy as np
import pandas as pd
from pyproj import Transformer

from inputs import ARCHIVE,DB_REV,ROOT,HERE,write
from map_comparison import arrays,SDM

def run():
    raw=subprocess.check_output(["git","-C",str(ROOT),"cat-file","blob",DB_REV+":"+ARCHIVE])
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        sites=pd.read_csv(z.open("sites.csv")).set_index("forest")
    names,q,_,_=arrays()
    with nc.Dataset(SDM/"bat_divergence_layer_sdm.nc") as ds:
        tr=Transformer.from_crs("EPSG:4326",ds["crs"].crs_wkt,always_xy=True)
        x,y=ds["x"][:],ds["y"][:]
    field=pd.read_csv(HERE/"forest_differences.csv").query("method=='capture'").copy()
    rows=[]
    for r in field.itertuples():
        site=sites.loc[r.forest]
        v=np.nan
        reason="no coordinates"
        if np.isfinite(site.lon) and np.isfinite(site.lat):
            px,py=tr.transform(site.lon,site.lat)
            j,i=np.argmin(abs(x-px)),np.argmin(abs(y-py))
            reason="outside map"
            if abs(x[j]-px)<=abs(x[1]-x[0])/2 and abs(y[i]-py)<=abs(y[1]-y[0])/2 and r.a in names and r.b in names:
                v=100*(q[names.index(r.b),i,j]-q[names.index(r.a),i,j])
                reason="both in cell" if np.isfinite(v) else "no positive joint support"
        rows.append((r.forest,r.a,r.b,r.delta,v,reason,site.coord_grain))
    write(pd.DataFrame(rows,columns=["forest","a","b","field_delta","map_delta","support","coord_grain"]),"map_at_forests")

if __name__=="__main__":
    run()
