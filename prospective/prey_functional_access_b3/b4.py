"""B4: codebook-backed adult activity annotation fractions, plus one independent PMC table access."""
from pathlib import Path
import sys, io, zipfile, hashlib, json
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access_repair"))
from repair import PLECOTUS, PIN, names
from concurrent.futures import ThreadPoolExecutor
import xml.etree.ElementTree as ET
import run as b3

EIDC_ZIP="https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip"
EIDC_PINS={"micro":"30b1d67ce2821c63ac8c74bc5efcfcc9a543e1cfa2efcffef8313113ef7e01a2","macro":"a9a5f5ac7862ae9a9bc4ac1e8dbd8bc61440a701211b0545475468c70aa1cced"}
BAT=["auritus","austriacus","macrobullaris"]
FLAGS=["AP_diurnal","AP_nocturnal","AP_dawn_dusk"]
TRAITS=FLAGS+["AP_night_or_twilight","forewing"]
def annotation(s, positive):
    v=s.fillna("").astype(str).str.strip().str.lower()
    assert set(v.unique()) <= {"",positive}, "unexpected annotation code"
    return v.eq(positive).astype(float)
def levels(s):
    return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def read(url,pin):
    b,_,_=get(url)
    assert hashlib.sha256(b).hexdigest()==pin, "source hash changed"
    return b
def main():
    raw,_,_=get(EIDC_ZIP)
    zip_hash=hashlib.sha256(raw).hexdigest()
    rows=[]; audit={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for kind in ["micro","macro"]:
            path="data/"+kind+"moth_traits_landspaes_2023.csv"
            assert z.getinfo(path).file_size < 1000000
            member=z.read(path)
            assert hashlib.sha256(member).hexdigest()==EIDC_PINS[kind], "trait CSV source hash changed"
            d=pd.read_csv(io.BytesIO(member),encoding="cp1252",dtype=str)
            f="FW_len_average" if kind=="micro" else "FW_length_average"
            source=FLAGS+[f,"LandSpAES_record"]
            audit[kind]={c:levels(d[c]) if c!=f else {"numeric":int(pd.to_numeric(d[c],errors="coerce").notna().sum())} for c in source}
            t=pd.DataFrame({"taxon":names(d.Scientific_name),"kind":kind})
            for c in FLAGS: t[c]=annotation(d[c],"1")
            t["AP_night_or_twilight"]=t[["AP_nocturnal","AP_dawn_dusk"]].max(axis=1)
            fw=pd.to_numeric(d[f],errors="coerce")
            t["forewing"]=fw.where(np.isfinite(fw)&fw.gt(0))
            t["recorded"]=annotation(d.LandSpAES_record,"1" if kind=="micro" else "x")
            rows.append(t)
    traits=pd.concat(rows,ignore_index=True).dropna(subset=["taxon"])
    assert traits.taxon.is_unique and len(traits)==1013
    d=pd.read_csv(io.BytesIO(read(PLECOTUS,PIN)),sep=";",encoding="utf-8-sig",dtype=str)
    d=d[d.Bat_species.isin(BAT)&d.Diet.eq("Yes")&d.Order.str.strip().str.lower().eq("lepidoptera")].copy()
    d["taxon"]=names(d.ID_MOTU)
    key=["Bat_species","Dataset","Colony","Sample_name"]
    d=d.dropna(subset=key+["taxon"]).drop_duplicates(key+["taxon"])
    assert len(d)==3179
    t=d.merge(traits,on="taxon",how="left",validate="many_to_one")
    cross=t.groupby(["Dataset","Colony","Sample_name"]).Bat_species.nunique()
    result={"source_hashes":{"EIDC_zip":zip_hash,"EIDC_csv":EIDC_PINS,"Plecotus":PIN},"source_coding":audit,
            "cross_predator_sample_keys":int(cross.gt(1).sum()),"by_cohort":{}}
    for cohort in ["all_matched","recorded_only"]:
        q=t.copy()
        if cohort=="recorded_only":
            q.loc[q.recorded.ne(1),TRAITS]=np.nan
        out=[]
        for bat in BAT:
            v=q[q.Bat_species.eq(bat)]
            for c in TRAITS:
                sample=v.groupby(key,dropna=False)[c].mean()
                colony=sample.groupby(level=["Bat_species","Dataset","Colony"]).mean().dropna()
                out.append({"predator":bat,"trait":c,"all_incidences":len(v),
                 "trait_incidences":int(v[c].notna().sum()),"trait_coverage":float(v[c].notna().mean()),
                 "supported_samples":int(sample.notna().sum()),"supported_colonies":len(colony),
                 "equal_colony_mean":float(colony.mean()) if len(colony) else None,
                 "colony_min":float(colony.min()) if len(colony) else None,
                 "colony_max":float(colony.max()) if len(colony) else None})
        result["by_cohort"][cohort]=out
    result["interpretation"]="documented adult activity flags among matched prey, not actual activity, capture state, or availability-adjusted selectivity; one genus only"
    out=Path("prey-b4-description");out.mkdir(exist_ok=True)
    (out/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print("ANNOTATION_RESULT "+json.dumps(result,allow_nan=False),flush=True)
def ncbi_xml(pmc):
    assert pmc=="PMC6262732"
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=6262732&retmode=xml"
    b,_,_=get(url)
    return ET.fromstring(b),b3.checksum(b)
def finland():
    out=Path("prey-b4-description");out.mkdir(exist_ok=True)
    b3.OUT=out;b3.xml=ncbi_xml
    try:
        result=b3.vesterinen()
    except Exception as e:
        result={"status":"STOP_SOURCE","error":str(e)[:1500]}
    (out/"finland_receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False))
    if "checks" in result:
        result={**result,"checks":{**result["checks"],"sections":result["checks"]["sections"][:12]}}
    print("FINLAND_RESULT "+json.dumps(result,allow_nan=False,ensure_ascii=False)[:22000],flush=True)
if __name__=="__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        a=pool.submit(main);b=pool.submit(finland)
        a.result();b.result()

