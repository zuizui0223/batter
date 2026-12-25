"""Sample the PR104 ETH 2020 numeric canopy cache around the archived survey locations."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import json
import sys
import time

import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(PAPER / "gps_reference_planes"))
from arcgis_wall_to_wall import EXPECTED_SERVICE, ITEM_URL, decode, json_get


def centers():
    coords = pd.read_csv(PAPER.parent / "resource_climate_layers/field.csv")
    coords = coords[coords.forest.isin(["Amana","BDFFP","Makiling","Palanan","RioDoce"])][["forest","lat","lon"]].drop_duplicates()
    assert coords.groupby("forest")[["lat","lon"]].agg(np.ptp).to_numpy().max() < 1e-5
    coords = coords.groupby("forest",as_index=False)[["lat","lon"]].median()
    extra = pd.read_csv(PAPER / "guianas_layer_forecast/site_support.csv")
    extra = extra[extra.forest.isin(["Catuaba","Paracou"])][["forest","lat","lon"]]
    mexico = pd.DataFrame([dict(forest="Dzibilchaltun",lat=21+5/60+32.4/3600,lon=-(89+35/60+51.4/3600))])
    all_sites = pd.concat([coords,extra,mexico])
    assert all_sites.forest.is_unique and len(all_sites)==8
    return all_sites


def main(external=False):
    service = json_get(ITEM_URL)["url"].rstrip("/")
    assert service.lower()==EXPECTED_SERVICE.lower()
    meta = json_get(service)
    ti = meta["tileInfo"]
    assert ti["spatialReference"]["wkid"]==4326
    level = next(row for row in ti["lods"] if row["level"]==13)
    res=level["resolution"]
    points=[]
    locations=centers()
    if external:
        locations=pd.DataFrame([
            ("PedrasGrandes",-(28+29/60+1/3600),-(49+15/60+19/3600)),
            ("Paranapiacaba",-(23+(46+47)/120+(18+5)/7200),-(46+(20+18)/120+(24+15)/7200))
        ],columns=["forest","lat","lon"])
    for s in locations.itertuples():
        # Local equal-distance approximation; 625 evenly spaced samples per landscape.
        for j in range(-2,3):
            for i in range(-2,3):
                lat=s.lat+j/111.195
                lon=s.lon+i/(111.195*np.cos(np.radians(s.lat)))
                for dj in [-.4,-.2,0,.2,.4]:
                    for di in [-.4,-.2,0,.2,.4]:
                        x=lon+di/(111.195*np.cos(np.radians(s.lat)))
                        y=lat+dj/111.195
                        xx=int(np.floor((x-ti["origin"]["x"])/res))
                        yy=int(np.floor((ti["origin"]["y"]-y)/res))
                        points.append((s.forest,i,j,lon,lat,yy//ti["rows"],xx//ti["cols"],yy%ti["rows"],xx%ti["cols"]))
    pts=pd.DataFrame(points,columns=["forest","east","north","lon","lat","tile_row","tile_col","y","x"])
    def fetch(pair):
        yy,xx=pair
        url=f"{service}/tile/13/{yy}/{xx}"
        for attempt in range(3):
            try:
                res_=requests.get(url,timeout=18);res_.raise_for_status()
                b=res_.content
                return pair,(decode(b,ti["rows"],ti["cols"]),sha256(b).hexdigest())
            except (requests.RequestException,ValueError):
                if attempt==2: raise
                time.sleep(1+attempt)
    keys=list(pts.groupby(["tile_row","tile_col"]).groups)
    with ThreadPoolExecutor(10) as pool:
        cache=dict(pool.map(fetch,keys))
    pts["height"]=[cache[r.tile_row,r.tile_col][0][r.y,r.x] for r in pts.itertuples()]
    cells=pts.groupby(["forest","east","north","lon","lat"],as_index=False).agg(
        valid=("height","count"),canopy_m=("height","mean"))
    cells.loc[cells.valid<20,"canopy_m"]=np.nan
    prefix="southern_" if external else ""
    cells.to_csv(HERE/(prefix+"canopy_cells.csv"),index=False,float_format="%.10g")
    receipt=dict(item=ITEM_URL,service=service,level=13,resolution=res,
                 sha256={f"{y}/{x}":val[1] for (y,x),val in sorted(cache.items())})
    (HERE/(prefix+"canopy_sources.json")).write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(cells.groupby("forest").canopy_m.agg(["count","mean"]))


if __name__=="__main__":
    main(external="--external" in sys.argv)
