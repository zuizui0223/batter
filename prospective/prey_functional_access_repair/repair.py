"""Repair EIDC decoding; exact prey-binomial support only, no trait outcome."""
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import sys, hashlib, io, json, re, zipfile
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get, checksum

OUT=Path("prey-support-repair")
PLECOTUS="https://zenodo.org/records/5076026/files/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv?download=1"
EIDC="https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a"
PIN="442ed5bac146d6b368e63aebae229844393fd6dc74bdd2330ccb47c04d145aac"
def names(s):
    s=s.fillna("").astype(str).str.strip().str.replace(r"\s+"," ",regex=True)
    return s.where(s.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+") & ~s.str.endswith((" sp"," spp"," cf"," aff")))
def decode(b):
    try: return b.decode("utf-8-sig"),"utf-8-sig"
    except UnicodeDecodeError: return b.decode("cp1252",errors="strict"),"cp1252"
def table(name,b):
    txt,enc=decode(b)
    d=pd.read_csv(io.StringIO(txt),sep=None,engine="python",dtype=str)
    cols=list(map(str,d.columns))
    candidates=[c for c in cols if re.sub(r"[^a-z]","",c.lower()) in
        {"species","speciesname","scientificname","speciesscientificname","taxon","taxonname","latinname","binomial","scientificspeciesname"}]
    options={c:set(names(d[c]).dropna()) for c in candidates}
    options={c:v for c,v in options.items() if v}
    chosen=None; matched=set()
    if len(options)==1 or (len(options)>1 and all(v==next(iter(options.values())) for v in options.values())):
        chosen=sorted(options)[0]; matched=options[chosen]
    return {"name":name,"encoding":enc,**checksum(b),"rows":len(d),"columns":cols,
            "species_candidate_counts":{k:len(v) for k,v in options.items()},"species_column":chosen,
            "unique_binomials":len(matched)},matched
def archive(name,b):
    if zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(x.file_size for x in z.infolist())>24*1024*1024: raise ValueError("archive expansion cap")
            rows=[]; all_names=set()
            for x in z.infolist():
                if x.filename.lower().endswith((".csv",".tsv",".tab")):
                    a,n=table(x.filename,z.read(x));rows.append(a);all_names.update(n)
            return {"name":name,**checksum(b),"tables":rows},all_names
    return table(name,b)
def eidc():
    b,final,ct=get(EIDC)
    if zipfile.is_zipfile(io.BytesIO(b)):
        r,n=archive("EIDC.zip",b);return {"url":final,"files":[r]},n
    html=b.decode("utf-8",errors="replace")
    links=[urljoin(final,h) for h in re.findall(r'href=["\']([^"\']+)["\']',html,re.I)]
    files=sorted({l for l in links if urlparse(l).netloc=="data-package.ceh.ac.uk" and
                  urlparse(l).path.lower().endswith((".csv",".zip")) and
                  "8f9bb7c8-42b6-46f3-9718-84755810be7a" in l})
    rows=[]; all_names=set()
    for l in files[:5]:
        b,final,ct=get(l); r,n=archive(Path(urlparse(l).path).name,b)
        r["url"]=final;rows.append(r);all_names.update(n)
    return {"url":EIDC,"files":rows},all_names
def main():
    OUT.mkdir(exist_ok=True)
    r={}
    try:
        e,moth=eidc();r["eidc"]={"status":"ACQUIRED_SCHEMA",**e,"unique_exact_binomials":len(moth)}
    except Exception as ex:
        r["eidc"]={"status":"STOP_SOURCE","error":str(ex)};moth=set()
    b,_,_=get(PLECOTUS)
    assert hashlib.sha256(b).hexdigest()==PIN
    d=pd.read_csv(io.BytesIO(b),sep=";",dtype=str,encoding="utf-8-sig")
    assert len(d)==5224 and {"Diet","Bat_species","Dataset","Colony","Sample_name","ID_MOTU","Order"}.issubset(d.columns)
    d["taxon"]=names(d.ID_MOTU)
    d["matched"]=d.taxon.isin(moth)
    groups=[]
    for (bat,diet),sub in d.groupby(["Bat_species","Diet"],dropna=False):
        resolved=sub[sub.taxon.notna()]
        leps=resolved[resolved.Order.str.lower().str.strip().eq("lepidoptera")]
        inc=leps.drop_duplicates(["Dataset","Colony","Sample_name","taxon"])
        groups.append({"bat":str(bat),"diet_label":str(diet),"rows":len(sub),
             "colonies":len(sub[["Dataset","Colony"]].drop_duplicates()),
             "sample_units":len(sub[["Dataset","Colony","Sample_name"]].drop_duplicates()),
             "resolved_taxa":int(resolved.taxon.nunique()),"lepidoptera_taxa":int(leps.taxon.nunique()),
             "lepidoptera_incidences":len(inc),"matched_taxa":int(inc.loc[inc.matched,"taxon"].nunique()),
             "matched_incidences":int(inc.matched.sum()),
             "coverage":float(inc.matched.mean()) if len(inc) else None})
    r["plecotus"]={"sha256":PIN,"rows":len(d),"diet_labels":d.Diet.value_counts(dropna=False).to_dict(),"groups":groups}
    r["decision"]="NO_MACRO_FIT: only one predator genus; exact-binomial overlap is support, not diet selectivity"
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,ensure_ascii=False,default=str))
    print(json.dumps(r,indent=2,ensure_ascii=False,default=str),flush=True)
if __name__=="__main__":
    main()
