"""Package v3, three effort-linked survey sources and interval-only Guyana support."""
import argparse
import gzip
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import sqlite3
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
V3=HERE.parent/"macro_v3/batter_vertical_db_v3.sqlite.zip"
CODES=dict(Pnat="pipistrellus_nathusii",Ppyg="pipistrellus_pygmaeus",Vmur="vespertilio_murinus",
           Mnat="myotis_nattereri",Mdas="myotis_dasycneme",Bbar="barbastella_barbastellus",
           Mdau="myotis_daubentonii",Ppip="pipistrellus_pipistrellus",Enil="eptesicus_nilssonii",
           Nlei="nyctalus_leisleri",Nnoc="nyctalus_noctula",Eser="eptesicus_serotinus",Malc="myotis_alcathoe")
GUI=ROOT/"prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/guianas_layer_forecast"


def norm(values):
    return values.str.lower().str.replace(" ","_",regex=False)


def build(output,bundle):
    output.parent.mkdir(parents=True,exist_ok=True)
    tmp=output.with_suffix(".building")
    with ZipFile(V3) as z:
        raw=z.read("batter_vertical_db_v3.sqlite")
    assert sha256(raw).hexdigest()=="28e01e4a41abbb4244cefa304a57204d3f98a4d7df4b2a76fe436ebb03151afc"
    tmp.write_bytes(raw)
    with sqlite3.connect(tmp) as db:
        base=pd.read_sql("""select forest,method,condition,species,low,high,effort_ratio from layer_counts
                where counts_missing=0 and effort_ratio>0 and forest!='Belarus_E1'""",db)
        base["campaign"]="v3"
        base["source_species"]=base.species
        base["effort_unit"]="upper/lower relative effort"
        base["effort_low"]=1.
        base["effort_high"]=base.effort_ratio
        b=pd.read_csv(HERE/"morro_sao_pedro.csv")
        assert b.iloc[:,1:].sum().tolist()==[87,20,29,0]
        b.to_sql("morro_table1",db,index=False)
        morro=b.assign(forest="MorroSaoPedro",method="capture",condition="pooled",campaign="Pires2013",
            species=norm(b.source_species),low=b.low_captures-b.low_recaptures,high=b.high_captures-b.high_recaptures,
            effort_low=58320,effort_high=58320,effort_ratio=1.,effort_unit="reported net m2 h")
        p=pd.read_csv(HERE/"madre_selva_2012.csv")
        assert (p.low+p.high==p.total).all() and p.groupby("habitat")[["low","high"]].sum().values.tolist()==[[129,132],[189,142]]
        p.to_sql("madre_selva_annex5",db,index=False)
        peru=p.assign(forest="Madre_Selva",method="capture",condition=p.habitat,campaign="Michuy2012",
              species=norm(p.source_species),effort_low=14400,effort_high=21600,effort_ratio=1.5,
              effort_unit="nominal net m2 h per habitat; 4:6 simultaneous nets")
        blob=gzip.decompress((HERE/"erasmy_species_act.csv.gz").read_bytes())
        assert sha256(blob).hexdigest()=="4c15238f71d03c29ea431cd1c213e5d1482c24af6c9452d46c37d6b9223668d7"
        ac=pd.read_csv(BytesIO(blob))
        assert not ac.duplicated(["plot_def","date","height","structure"]).any() and not ac.isna().any().any()
        ac["complete_six"]=ac.groupby(["plot_def","date"]).height.transform("size").eq(6)
        assert set(ac.height)=={"low","mid","high"} and set(ac.structure)=={"closed canopy","gap"}
        ac.to_sql("erasmy_detector_nights",db,index=False)
        pd.DataFrame(CODES.items(),columns=["code","species"]).to_sql("erasmy_taxa",db,index=False)
        paired=ac[ac.complete_six & (ac.structure=="closed canopy")]
        layers=paired.groupby("height")[list(CODES)].sum().T
        n=int((paired.height=="low").sum())
        bel=layers.assign(forest="Belarus_E1",method="acoustic",condition="closed",campaign="Erasmy_full",
            source_species=layers.index,species=layers.index.map(CODES),effort_ratio=1.,
            effort_low=n,effort_high=n,effort_unit="matched detector-nights per layer; nominal")
        rows=pd.concat([base,morro[base.columns],peru[base.columns],bel[base.columns]],ignore_index=True)
        assert not rows.duplicated(["forest","method","campaign","condition","species"]).any()
        assert np.allclose(rows.effort_high/rows.effort_low,rows.effort_ratio)
        rows.to_sql("forest_panel_v4",db,index=False)
        db.execute("CREATE UNIQUE INDEX panel_v4_key ON forest_panel_v4(forest,method,campaign,condition,species)")
        methods=pd.DataFrame([
            ["Pires2013","MorroSaoPedro","capture","2010-07 to 2011-06","Table 1; 36 nights; 5 nets/layer; first captures",1.,5.,10.,15.,"https://doi.org/10.5007/2175-7925.2013v26n4p121","b211d93d8cfa3a1671d519cdf27c918c802d53562e2e5d0016f3f888a9d7cb98"],
            ["Michuy2012","Madre_Selva","capture","2012-08 to 2012-12","Appendix 5; 24 nights/habitat; upper flooded forest only during low water",.5,6.,16.,25.,"https://api-repositorio.unapiquitos.edu.pe/server/api/core/bitstreams/ee08979b-ba28-4353-bae3-3cd9584a8562/content","4b2bf1f940ccc5502473fb46309f2c555931387239d11de01a6f1c2a66ad27f0"],
            ["Erasmy_full","Belarus_E1","acoustic","2015","one landscape; 8 stands; same-night six-detector design; ranges are deployment heights, middle 9–12.8 m",1.6,4.2,13.1,26.6,"https://doi.org/10.5061/dryad.cjsxksn6m",sha256(blob).hexdigest()]],
            columns=["campaign","forest_key","method","period","design","low_min_m","low_max_m","high_min_m","high_max_m","source","file_sha256"])
        methods.to_sql("v4_survey_sources",db,index=False)
        iw=pd.read_csv(GUI/"iwokrama_appendix.csv").merge(pd.read_csv(GUI/"iwokrama_denominators.csv"),how="left",on="species",validate="1:1")
        iw["reported_upper_effort_fraction"]=.46
        iw["reported_lower_effort_fraction"]=.54
        iw.to_sql("iwokrama_interval_only",db,index=False)
        db.execute("pragma user_version=4")
        assert db.execute("pragma integrity_check").fetchone()==("ok",)
        assert not db.execute("pragma foreign_key_check").fetchall()
    db.close()
    tmp.replace(output)
    if bundle:
        info=ZipInfo(output.name,(2026,12,7,0,0,0))
        info.compress_type=ZIP_DEFLATED
        with ZipFile(bundle.with_suffix(".packing"),"w") as z:
            z.writestr(info,output.read_bytes())
        bundle.with_suffix(".packing").replace(bundle)
    print("panels",rows.groupby("campaign").size().to_dict(),"complete Belarus stand-nights",n)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--zip",type=Path)
    args=parser.parse_args()
    build(args.output,args.zip)
