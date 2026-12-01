"""V48: bounded acquisition of NSW thinning archive and support audit, not an ecological fit."""
import hashlib,io,itertools,json,re,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from openpyxl import load_workbook
OUT=Path("v48_standardized_source.json")
BASE="https://datasets.seed.nsw.gov.au"
FAUNA="49d0baaa-58a7-4425-9d6a-0253f50310aa"
FLORA="6b78cbd4-ab7e-425a-8b89-da6f3d1fe87c"
FILES={
"bat":(FAUNA,"1b8191f4-d518-4d3a-8688-66aaa4ba0d34","rrg_bat_data.csv"),
"bat_guide":(FAUNA,"ece71ac7-bf8c-4c2c-8414-90b53f3b8a1a","rrg_bat_reference_guide.xlsx"),
"canopy_height":(FLORA,"dccc54ba-6986-4e16-97f9-3c1ed9ace376","rrg_canopy_height_data.csv"),
"canopy_cover":(FLORA,"6e6c1f8e-302d-4949-a64e-7f5683739b5b","rrg_canopy_cover_data.csv"),
"understorey_height":(FLORA,"fe6a1bf6-e580-4a2a-8844-0026fa6abdf7","rrg_understorey_height_data.csv"),
"understorey_cover":(FLORA,"4573504e-df19-4616-8cf9-04ef6bad8ca8","rrg_vegetation_strata_cover_data.csv")}
GUIDES={
"canopy_height_guide":"Canopy Height Reference Guide",
"canopy_cover_guide":"Canopy Cover Reference Guide",
"understorey_height_guide":"Understorey Vegetation Height Reference Guide",
"understorey_cover_guide":"Understorey Vegetation Cover Reference Guide"}
CAP=25*1024**2
s=requests.Session();s.headers["User-Agent"]="batter-public-source-audit/1.0"
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V48_STAGE="+o["status"],flush=True)
def get(url):
    with s.get(url,stream=True,timeout=(15,60)) as r:
        r.raise_for_status()
        buf=bytearray()
        for x in r.iter_content(65536):
            buf.extend(x)
            if len(buf)>CAP:raise ValueError("byte budget")
        raw=bytes(buf)
        return raw,{"http":r.status_code,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"content_type":r.headers.get("Content-Type","")}
def schema(d):
    info=[]
    for k in d:
        x=d[k];z=x.dropna()
        y=pd.to_numeric(z,errors="coerce")
        vals={"column":str(k),"dtype":str(x.dtype),"missing":int(x.isna().sum()),"unique_nonmissing":int(z.nunique()),"numeric_nonmissing":int(y.notna().sum())}
        if len(y) and y.notna().all() and np.isfinite(y.to_numpy(float)).all():
            vals.update(numeric_min=float(y.min()),numeric_max=float(y.max()),numeric_zero=int((y==0).sum()))
        info.append(vals)
    return {"rows":len(d),"columns":len(d.columns),"fields":info,"fully_duplicated_rows":int(d.duplicated().sum())}
def guide_schema(raw):
    assert raw.startswith(b"PK")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None and sum(x.file_size for x in z.infolist())<100*1024**2
        assert "xl/workbook.xml" in z.namelist()
    w=load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out=[]
    for sh in w:
        assert sh.max_row<10000 and sh.max_column<200
        rows=[[str(v).strip() if v is not None else "" for v in row] for row in sh.iter_rows(values_only=True)]
        # Report field definitions only in apparent field dictionary tables with named definition header.
        defs=[]
        for i,row in enumerate(rows[:20]):
            normalized=[v.casefold().strip() for v in row]
            a=[j for j,v in enumerate(normalized) if v in ("field","field name","column","column name","variable","variable name","attribute")]
            b=[j for j,v in enumerate(normalized) if v in ("description","definition","field description","variable description","meaning")]
            if len(a)==len(b)==1:
                for q in rows[i+1:]:
                    field=q[a[0]];meaning=q[b[0]]
                    if field and meaning and re.fullmatch(r"[A-Za-z][A-Za-z0-9 _()./%-]{0,99}",field):
                        defs.append({"field":field,"definition":meaning[:350]})
                break
        out.append({"sheet":sh.title,"rows":sh.max_row,"columns":sh.max_column,"recognized_field_definitions":defs})
    w.close()
    return out
def key_kind(c):
    k=re.sub(r"[^a-z0-9]","",c.casefold())
    if re.fullmatch(r"(site|plot|block|subplot|quadrat)(id|code|number|no|name)?",k):return "spatial"
    if re.fullmatch(r"(survey|sample|sampling|monitoring|financial)?(year|season|date)(id|code)?",k):return "temporal"
    if k in ("treatment","thinningtreatment","treatmentcode","treatmenttype"):return "treatment"
    return None
def key_counts(a,b,keys):
    def sets(d):
        z=d[keys].dropna()
        q=set(map(tuple,z.astype(str).to_numpy()))
        return q,len(z)
    aa,an=sets(a);bb,bn=sets(b);overlap=len(aa&bb)
    return {"keys":keys,"bat_nonmissing_rows":an,"environment_nonmissing_rows":bn,"bat_unique_keys":len(aa),"environment_unique_keys":len(bb),"intersection":overlap,
            "bat_key_coverage":overlap/len(aa) if aa else None,"environment_key_coverage":overlap/len(bb) if bb else None}
def main():
    o={"status":"START","scope":"local trial source admission only; no model or macro gate","sources":{},"metadata":{},"joins":{}}
    save(o);urls={k:BASE+"/dataset/"+a+"/resource/"+b+"/download/"+c for k,(a,b,c) in FILES.items()}
    for ident in (FAUNA,FLORA):
        try:
            raw,rec=get(BASE+"/api/3/action/package_show?id="+ident)
            j=json.loads(raw)
            assert j["success"] is True and j["result"]["id"]==ident
            res=j["result"]
            rec.update(title=res.get("title"),license=res.get("license_title"),resources=[{"name":r.get("name"),"id":r.get("id"),"format":r.get("format")} for r in res["resources"]])
            o["metadata"][ident]=rec
            if ident==FLORA:
                for name,title in GUIDES.items():
                    hits=[r for r in res["resources"] if str(r.get("name","")).strip().casefold()==title.casefold() and str(r.get("format","")).lower()=="xlsx"]
                    if len(hits)==1 and str(hits[0].get("url","")).startswith(BASE+"/"):
                        urls[name]=hits[0]["url"]
        except Exception as e:o["metadata"][ident]={"status":"UNAVAILABLE","error_type":type(e).__name__}
    tables={}
    for k,u in urls.items():
        o["status"]="DOWNLOAD_"+k;save(o)
        rec={"url":u}
        try:
            raw,r=get(u);rec.update(r)
            if k.endswith("_guide"):
                rec["sheets"]=guide_schema(raw)
            else:
                assert not raw.startswith((b"<",b"PK",b"%PDF")) and b"," in raw.splitlines()[0]
                d=pd.read_csv(io.BytesIO(raw),encoding="utf-8-sig",low_memory=False)
                assert 0<len(d)<1000000 and len(d.columns)>1 and d.columns.is_unique
                rec["schema"]=schema(d);tables[k]=d
            rec["status"]="ACQUIRED"
        except Exception as e:
            rec.update(status="STOP",error_type=type(e).__name__)
            if isinstance(e,requests.HTTPError) and e.response is not None:rec["http"]=e.response.status_code
        o["sources"][k]=rec;save(o)
    if "bat" in tables:
        bat=tables["bat"]
        for k,d in tables.items():
            if k=="bat":continue
            shared=sorted(set(bat.columns)&set(d.columns))
            spatial=[x for x in shared if key_kind(x)=="spatial"]
            temporal=[x for x in shared if key_kind(x)=="temporal"]
            keys=[list(t) for n in (1,2) for t in itertools.combinations(spatial,n)]
            candidates=keys+[a+[b] for a in keys for b in temporal]
            o["joins"][k]={"exact_shared_columns":shared,"candidate_keys_not_semantically_admitted":[key_counts(bat,d,z) for z in candidates[:40]]}
    o["status"]="COMPLETE_SOURCE_AUDIT" if "bat" in tables else "BAT_SOURCE_STOP";save(o)
    print("V48_RESULT="+json.dumps(o,allow_nan=False),flush=True)
if __name__=="__main__":main()
