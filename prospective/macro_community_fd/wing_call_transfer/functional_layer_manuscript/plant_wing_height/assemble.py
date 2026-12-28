"""Rebuild the keyed inputs from public releases and two verified primary tables."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
import pymupdf
from rasterio.io import MemoryFile

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
BASE = PAPER.parent
sys.path.insert(0, str(BASE / "sister_species_layers"))
from dated_layers import extract


def norm(names):
    return names.str.strip().str.lower().str.replace(" ", "_", regex=False)


def assemble(work, pdf_dir):
    pdf = pdf_dir / "batter_dzibi_source.pdf"
    assert sha256(pdf.read_bytes()).hexdigest()=="094ac02aa848d2237b5ce0d478b2766ac4f52ae5ba50ede902753a39f52a98b7"
    # Table 1. The 3rd column (harp captures) is kept for source reconciliation only.
    mexico = pd.DataFrame([
        ("Micronycteris microtis",1,0,0),("Diphylla ecaudata",4,2,0),
        ("Desmodus rotundus",7,0,0),("Glossophaga soricina",18,2,12),
        ("Carollia sowelli",10,0,0),("Sturnira lilium",15,1,0),
        ("Artibeus intermedius",5,1,0),("Artibeus jamaicensis",55,25,0),
        ("Artibeus lituratus",1,0,0),("Dermanura phaeotis",2,0,0),("Centurio senex",1,0,1),
        ("Pteronotus davyi",0,0,20),("Pteronotus parnelli",0,0,8),("Mormoops megalophylla",0,0,7),
        ("Rhogeessa tumida",0,0,3),("Myotis elegans",0,1,4),("Natalus stramineus",0,0,1)
    ],columns=["printed_name","low","high","harp"])
    with pymupdf.open(pdf) as doc:
        table=doc[3].get_text(sort=True)
    assert all(s in table for s in mexico.printed_name)
    assert mexico[["low","high","harp"]].sum().tolist()==[119,32,56]
    mexico.to_csv(HERE/"mexico_table1.csv",index=False)
    mexico["species"]=norm(mexico.printed_name)
    mx=mexico.assign(forest="Dzibilchaltun", effort_ratio=1.)
    co=pd.read_csv(BASE/"structure_height_transfer/guacharacal.csv").rename(columns={"lower":"low","upper":"high"})
    co=co.assign(forest="Guacharacal",effort_ratio=890/1246)
    field=pd.read_csv(PAPER/"global_strategy_layers/field_match.csv").query("method=='capture'")
    cols=["forest","species","low","high","effort_ratio"]
    counts=pd.concat([x[cols] for x in (field,co,mx)],ignore_index=True)
    assert not counts.duplicated(["forest","species"]).any()
    pdf=pdf_dir/"batter_bobrowiec_thesis.pdf"
    assert sha256(pdf.read_bytes()).hexdigest()=="7f4c35c71567870cd75ce883fa8c8b1e45339761ae692fad0e1d8cdbbcc440f2"
    rx=re.compile(r"^\s*([A-Z][a-z]+ [a-z]+)\s*(\*)?\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+")
    with pymupdf.open(pdf) as doc:
        matches=[m.groups() for i in [140,141] for l in doc[i].get_text(sort=True).splitlines() if (m:=rx.match(l))]
    amazon=pd.DataFrame(matches,columns=["printed_name","star","mass","AR","loading"])
    assert len(amazon)==48 and amazon.star.count()==7
    amazon["species"]=norm(amazon.printed_name)
    wing_file=work/"optimal_wing/primary_LSA_physical.csv"
    assert sha256(wing_file.read_bytes()).hexdigest()=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    glob=pd.read_csv(wing_file).rename(columns={"scientificName.iucn":"printed_name"})
    glob["species"]=norm(glob.printed_name)
    duya=pd.read_csv(BASE/"multicontinent_observed_strata/regional_wings.csv")
    colombia=pd.read_csv(BASE/"structure_height_transfer/guacharacal_wings.csv")
    iw=pd.read_csv(PAPER/"guianas_layer_forecast/iwokrama_denominators.csv")
    extra=pd.read_csv(HERE/"southern_tables.csv")
    assert (extra.groupby("forest")[["low","middle","high"]].sum().to_numpy()==[[64,30,23],[173,153,159]]).all()
    traits=pd.DataFrame({"species":sorted(set(counts.species)|set(iw.species)|set(extra.species))})
    for source,tab in [("global",glob),("duya",duya),("colombia",colombia),("amazon",amazon[amazon.star.isna()])]:
        ar=tab.set_index("species").AR.astype(float)
        assert ar.index.is_unique
        traits[source]=traits.species.map(ar)
    with ZipFile(work/"phylacine_release.zip") as z:
        t=pd.read_csv(z.open("Data/Traits/Trait_data.csv"),encoding="latin1")
        t["species"]=norm(t["Binomial.1.2"])
        traits=traits.merge(t[["species","Diet.Plant","Family.1.2"]].rename(columns={"Diet.Plant":"plant","Family.1.2":"family"}),how="left",validate="one_to_one")
        sources=["global","duya","colombia","amazon"]
        for label,priority in [("AR",sources),("AR_regional",sources[1:]+sources[:1])]:
            traits[label]=traits[priority].bfill(axis=1).iloc[:,0]
            traits[label+"_source"]=traits[priority].notna().idxmax(axis=1).where(traits[label].notna())
        iw.merge(traits,on="species",validate="one_to_one").to_csv(HERE/"iwokrama_inventory.csv",index=False,float_format="%.12g")
        extra=extra.merge(traits,on="species",validate="many_to_one")
        extra.to_csv(HERE/"southern_inventory.csv",index=False,float_format="%.12g")
        obs=counts.merge(traits,on="species",validate="many_to_one")
        obs.to_csv(HERE/"capture_inventory.csv",index=False,float_format="%.12g")
        taxa=sorted(obs.query("plant>50 and AR>0 and low+high>=5").species.unique())
        ranges={}
        for name in taxa:
            with MemoryFile(z.read("Data/Ranges/Current/"+name.capitalize()+".tif")) as f, f.open() as ds:
                mask=ds.read(1,masked=True).filled(0)==1
                assert mask.shape==(142,360) and mask.any()
                assert np.allclose(np.array(ds.transform)[:6],np.load(BASE/"resource_climate_layers/climate_grid.npz")["transform"][:6])
                ranges[name]=mask
        np.savez_compressed(HERE/"range_masks.npz",**ranges)
    extract(work,taxa,HERE/"plant_node_ages.npz")
    assert sorted(np.load(HERE/"plant_node_ages.npz")["names"])==taxa
    more_taxa=extra.query("plant>50 and AR>0 and low+high>=5").species
    extract(work,sorted(set(taxa)|set(more_taxa)),HERE/"external_node_ages.npz")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("work",type=Path,help="PHYLACINE zip and optimal_wing directory")
    p.add_argument("pdf_dir",type=Path)
    a=p.parse_args()
    assemble(a.work,a.pdf_dir)
