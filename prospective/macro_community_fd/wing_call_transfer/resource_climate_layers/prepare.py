"""Assemble verified paired forest layers, external ecology, range climate and coarse map inputs."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import re

from docx import Document
import numpy as np
import pandas as pd
from rasterio.io import MemoryFile
from rasterio.warp import Resampling, reproject

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OLD = ROOT / "multicontinent_observed_strata"
PROFILES = ROOT / "multicontinent_strata_profiles"
REGIONAL = ROOT / "structure_height_transfer"
FOCAL = ["rhinolophus_ferrumequinum", "plecotus_auritus", "pipistrellus_pipistrellus"]
DIET = ["det_inv", "det_vend", "det_vect", "det_vfish", "det_vunk", "det_scav", "det_fruit", "det_nect", "det_seed", "det_plantother"]


def field():
    obs = pd.read_csv(OLD / "records.csv")
    effort = pd.read_csv(OLD / "forest_effort.csv").set_index("study")
    rows = []
    def add(forest, method, src, lo, hi, lon, lat, ratio, grain):
        counts = src.set_index("species")[[lo, hi]].copy()
        counts.columns = ["low","high"]
        rows.append(counts.reset_index().assign(forest=forest,method=method,lon=lon,lat=lat,
                                                 effort_ratio=ratio,coord_grain=grain))
    for study,s in effort.iterrows():
        f = obs[obs.study.eq(study)]
        add(f.landscape.iat[0],"capture",f,"lower","upper",s.longitude,s.latitude,
            s.upper_effort / s.lower_effort,"study")
    a = pd.read_csv(PROFILES/"profiles.csv")
    add("Amana","acoustic",a[a.forest.eq("Amana")],"ground","canopy",-64.616667,-2.616667,4649/4175,"study")
    add("Bavarian","acoustic",a[a.forest.eq("Bavarian")],"ground","canopy",13+29/60,48+54/60,1,"study")
    add("BDFFP","acoustic",obs[obs.study.eq("Yoh") & obs.context.eq("primary")],"lower","upper",
        -(59+43/60+40/3600),-(2+24/60+26/3600),1,"study")
    add("Thayatal","acoustic",obs[obs.study.eq("Plank")],"lower","upper",15+50/60,48+50/60,1,"park")
    sw = pd.read_csv(REGIONAL/"swiss.csv").query("exact").copy()
    sw["species"] = sw.taxon.str.lower().str.replace(" ","_")
    add("Aargau","acoustic",sw,"closed_low","closed_high",8.07955,47.384381,1,"regional_proxy")
    la = ROOT/"foraging_transfer/lagged_activity"
    be = pd.read_csv(la/"recording_checked/paired_windows.csv.gz").query("landscape=='Belarus_E1' and station=='closed canopy'").groupby("species",as_index=False)[["low","high"]].sum()
    add("Belarus_E1","acoustic",be,"low","high",24.0277,52.6758,1,"park")
    f = pd.concat(rows,ignore_index=True)
    assert not f.duplicated(["method","forest","species"]).any()
    assert f[["low","high"]].ge(0).all().all()
    return f


def traits(work, names):
    c = pd.read_csv(work/"combine_reported_v4.csv").query("order=='Chiroptera'").copy()
    c.index = c.iucn2020_binomial.str.lower().str.replace(" ","_")
    c = c[c.index.isin(names)]
    assert c.index.is_unique
    t = c.reindex(names)[["adult_mass_g",*DIET]].copy()
    w = pd.read_csv(work/"optimal_wing/primary_LSA_physical.csv")
    w.index = w["scientificName.iucn"].str.lower().str.replace(" ","_")
    t = t.join(w[["AR","WL_N_m2"]])
    calls = pd.read_csv(work/"strata_macro_screen/candidate_table.csv")
    calls.index = calls.Species.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
    assert calls.index.is_unique
    t = t.join(calls[["PF","Call  Dur","Band"]].rename(columns={"Call  Dur":"duration"}))
    guild = {}
    for row in Document(work/"guild_s2_original").tables[0].rows[1:]:
        g,s,_,v = [c.text.strip() for c in row.cells[:4]]
        if v in ["OA","EA","ET","NG","NF"] and all(re.fullmatch(r"[A-Za-z-]+",s) for s in [g,s]):
            name=(g+"_"+s).lower()
            assert name not in guild or guild[name]==v
            guild[name]=v
    t["guild"]=t.index.map(guild)
    path=work/"eurobatrait_macro/08_diet.csv"
    assert sha256(path.read_bytes()).hexdigest()=="0d7ee6568b6a89611cbda664753a0c0d8b8fecf7201b2e9e1f4beb69ddcc34ab"
    diet=pd.read_csv(path).query("verbatimTraitName=='FirstMainPreyItem'").copy()
    diet["species"]=diet.verbatimScientificName.str.lower()
    # Fractions of database entries naming a first prey, not prey mass or diet shares.
    diet["prey"]=diet.verbatimTraitValue.str.lower().replace({"nematocera":"diptera"})
    freqs=pd.crosstab(diet.species,diet.prey,normalize="index").add_prefix("rank_")
    t=t.join(freqs)
    return t.rename_axis("species")


def climate(work, f, t):
    wc=work/"resource_climate/wc2.1_10m_bio.zip"
    assert sha256(wc.read_bytes()).hexdigest()=="00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf"
    maps={}
    with ZipFile(work/"phylacine_release.zip") as z, ZipFile(wc) as wz:
        source={Path(n).stem.lower():n for n in z.namelist() if n.startswith("Data/Ranges/Current/") and n.endswith(".tif")}
        with MemoryFile(z.read(source[FOCAL[0]])) as m, m.open() as ref:
            transform, shape, crs=ref.transform, ref.shape, ref.crs
        for var,k in [("temp",1),("rain",12)]:
            name=next(n for n in wz.namelist() if n.endswith(f"_{k}.tif"))
            with MemoryFile(wz.read(name)) as mem, mem.open() as src:
                coarse=np.full(shape,np.nan,dtype=np.float32)
                reproject(src.read(1),coarse,src_transform=src.transform,src_crs=src.crs,src_nodata=src.nodata,
                          dst_transform=transform,dst_crs=crs,dst_nodata=np.nan,resampling=Resampling.average)
                vals=np.array([v.item() for v in src.sample(zip(f.lon,f.lat))])
                assert (vals!=src.nodata).all()
                f[var]=vals
                maps[var]=coarse
        grid=np.stack([maps["temp"],np.log1p(maps["rain"])])
        for sp in t.index:
            if sp not in source: continue
            with MemoryFile(z.read(source[sp])) as mem, mem.open() as r:
                assert r.transform==transform and r.shape==shape and r.crs==crs
                mask=(r.read(1)==1)
            values=grid[:,mask & np.isfinite(grid).all(axis=0)]
            t.loc[sp,"climate_cells"]=values.shape[1]
            if values.shape[1]>=5:
                for column,v in zip(["temp","lograin"],values):
                    t.loc[sp,column+"_mean"]=v.mean(dtype=np.float64)
                    t.loc[sp,column+"_sd"]=v.std(dtype=np.float64)
            if sp in FOCAL: maps[sp]=mask
    np.savez_compressed(HERE/"climate_grid.npz",**maps,transform=np.array(tuple(transform)[:6]))
    return f,t


if __name__=="__main__":
    a=ArgumentParser();a.add_argument("work",type=Path);w=a.parse_args().work
    f=field();t=traits(w,sorted(set(f.species)|set(FOCAL)))
    f,t=climate(w,f,t)
    f.to_csv(HERE/"field.csv",index=False,float_format="%.10g")
    t.to_csv(HERE/"traits.csv",float_format="%.10g")
