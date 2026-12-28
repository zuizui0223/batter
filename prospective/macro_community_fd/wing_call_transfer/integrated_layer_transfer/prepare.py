"""Build the two external capture rosters from published count tables and check column totals."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import re

import numpy as np
import pandas as pd
from lxml import etree
from rasterio.io import MemoryFile

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/"resource_climate_layers"
ALIASES={"artibeus_(koopmania)_concolor":"artibeus_concolor", "lampronycteris_brachiotis":"lampronycteris_brachyotis",
         "lophostoma_silvicola":"lophostoma_silvicolum","vampyricus_bidens":"vampyriscus_bidens",
         "vampyricus_brocki":"vampyriscus_brocki"}


def main(work):
    a=pd.read_csv(HERE/"amana_annex.csv")
    assert len(a)==60 and a.source_taxon.is_unique
    assert a.iloc[:,1:].sum().tolist()==[180,88,138,49,231,217,72,106,110,51]
    a["low"]=a[["tf_wet_low","tf_dry_low","varzea_dry_low","igapo_dry_low"]].sum(axis=1)
    a["high"]=a[["tf_wet_high","tf_dry_high","varzea_dry_high","igapo_dry_high"]].sum(axis=1)
    assert [a.low.sum(),a.high.sum()]==[645,260]
    a=a[["source_taxon","low","high"]].assign(forest="Amana",effort_ratio=.3,
                lat=-2-37/60,lon=-64-37/60,upper="canopy",method="capture")
    acre=work/"layer_integration_sources/acre"
    assert sha256(acre.read_bytes()).hexdigest()=="02f0735008db0c814c9c135c3b7a1d4c0bd2683da38a05cbe7307b4b26918d34"
    rows=[]
    for tr in etree.parse(str(acre)).xpath("//table-wrap[1]//tr"):
        cells=[" ".join(" ".join(cell.itertext()).split()) for cell in tr]
        if len(cells)!=4 or not re.match(r"^[A-Z][a-z]+ [a-z]",cells[0]) or cells[0] in ("Number of captures","Exclusive species"):
            continue
        name=" ".join(cells[0].split()[:2])
        if "cf." in name:
            name=" ".join(cells[0].split()[:3])
        def count(v):
            return 0 if v=="–" else int(v.split()[0])
        rows.append((name,count(cells[2]),count(cells[1])))
    b=pd.DataFrame(rows,columns=["source_taxon","low","high"])
    assert len(b)==25 and [b.low.sum(),b.high.sum()]==[143,54]
    b=b.assign(forest="Catuaba",effort_ratio=2/8,lat=-(10+4/60+53/3600),lon=-(67+37/60+19/3600),
               upper="subcanopy",method="capture")
    joined=pd.concat([a,b],ignore_index=True)
    # Use the names of the historical training roster for known genus changes.
    # Keep the author's original name in the adjoining column.
    roster_names={"lophostoma_silvicolum":"tonatia_silvicola", "vampyriscus_bidens":"vampyressa_bidens",
                  "gardnerycteris_crenulatum":"mimon_crenulatum", "dermanura_cinerea":"artibeus_cinereus"}
    joined["species"]=joined.source_taxon.str.lower().str.replace(" ","_").replace(ALIASES).replace(roster_names)
    joined["exact"]=~joined.species.str.contains(r"_sp\.|_spp\.|_cf\.")
    assert not joined.duplicated(["forest","species"]).any()
    with ZipFile(work/"resource_climate/wc2.1_10m_bio.zip") as z:
        for col,n in [("temp",1),("rain",12)]:
            name=next(s for s in z.namelist() if s.endswith(f"_{n}.tif"))
            with MemoryFile(z.read(name)) as mem,mem.open() as r:
                joined[col]=[v.item() for v in r.sample(zip(joined.lon,joined.lat))]
    joined.to_csv(HERE/"external.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("work",type=Path)
    main(ap.parse_args().work)
