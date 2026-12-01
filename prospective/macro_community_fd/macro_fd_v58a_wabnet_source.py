"""V58A: bounded WAB-Net source admission; no ecological fitting."""
import collections as C
import csv,datetime as dt,hashlib,io,json,re,zipfile
from pathlib import Path,PurePosixPath
from urllib.parse import urlsplit
import requests
from macro_fd_v56_event_archive_bridge import schema,records,present,norm,number,day,method,roster,cell_for,normalized_taxon

OUT=Path("macro_fd_v58a_result.json")
KEY="7c56c0cb-66e3-4e8f-acb9-db6370c87451"
URLS={"archive":"https://ipt.vertnet.org/archive.do?r=eha_wabnet",
      "capture_supplement":"https://binary.pensoft.net/file/1105880",
      "site_supplement":"https://binary.pensoft.net/file/1093057"}
CAP=20*1024**2
ROOST=re.compile(r"\b(roost\w*|cave\w*|hibernacul\w*|emergence|bat box|rock crevice\w*)\b",re.I)
FLYWAY=re.compile(r"\b(flyways?|foraging)\b",re.I)
MISSING={"","na","n/a","nan","none","null","unknown","not recorded","not available"}

def save(o):
    OUT.write_text(json.dumps(o,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print("V58A",o["status"],flush=True)
def get(url,r):
    with requests.get(url,stream=True,timeout=(20,60)) as resp:
        r["http"]=resp.status_code
        resp.raise_for_status()
        assert urlsplit(resp.url).scheme=="https"
        n=int(resp.headers.get("Content-Length") or 0)
        assert n<=CAP
        b=bytearray()
        for x in resp.iter_content(65536):
            b.extend(x);assert len(b)<=CAP
    r.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    return bytes(b)
def namefield(s):
    return re.sub(r"[^a-z0-9]","",str(s).casefold())
def tab(b):
    try:s=b.decode("utf-8-sig");enc="utf-8-sig"
    except UnicodeDecodeError:s=b.decode("cp1252");enc="cp1252"
    assert not s.lstrip().startswith("<"),"not a source table"
    dialect=csv.Sniffer().sniff(s[:min(len(s),8192)],delimiters=",\t;")
    d=csv.DictReader(io.StringIO(s,newline=""),dialect=dialect)
    rows=list(d);cols=d.fieldnames
    assert cols and len(set(cols))==len(cols) and all(None not in r for r in rows)
    return rows,cols,enc
def tab_audit(b,kind):
    rows,cols,enc=tab(b);normcols={namefield(c):c for c in cols}
    assert len(normcols)==len(cols),"ambiguous normalized headers"
    fields={}
    for n,c in normcols.items():
        # Count categorical values and completeness, not free text, identifiers or coordinates.
        if re.search("habitat|forest|roost|cave|capturemethod|samplingprotocol|effort|sit[e]?type|wetland|flyway",n):
            vals=C.Counter(str(r.get(c,"")).strip().casefold() for r in rows)
            nonmissing=sum(v for k,v in vals.items() if k not in MISSING)
            fields[c]={"nonmissing":nonmissing,"unique_nonmissing":sum(k not in MISSING for k in vals),
                       "binary_yes":sum(v for k,v in vals.items() if k in {"yes","y","true","1","present"}),
                       "binary_no":sum(v for k,v in vals.items() if k in {"no","n","false","0","absent"})}
    sitekeys=[c for n,c in normcols.items() if n in {"siteid","site","sitecode","locationid","samplinglocationid","samplingstationid"}]
    result={"rows":len(rows),"columns":cols,"encoding":enc,"categorical_context_fields":fields,
            "candidate_site_key_fields":[{"column":c,"nonmissing":sum(present(r.get(c)) for r in rows),
            "unique_nonmissing":len({str(r.get(c,"")).strip() for r in rows if present(r.get(c))})} for c in sitekeys]}
    return result,rows,normcols
def audit_core(b,names,excluded):
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    assert len(z.infolist())<=100 and sum(i.file_size for i in z.infolist())<=100*1024**2
    metas=[n for n in z.namelist() if PurePosixPath(n).name=="meta.xml"]
    assert len(metas)==1
    ss=schema(z,metas[0]);core=[x for x in ss if x["kind"]=="core"]
    assert len(core)==1 and core[0]["rowType"].casefold()=="occurrence"
    seen=set();c=C.Counter();sp_all=set();sp_period=set();cells=C.defaultdict(set);cells_upper=C.defaultdict(set)
    countryset=set();sitefields=C.defaultdict(set);data=[]
    for key,r in records(z,core[0],"id"):
        c["records"]+=1;assert present(key) and key not in seen,"missing or duplicate occurrence core ID"
        seen.add(key)
        s=normalized_taxon(r)
        # Diagnostic exact-name upper bound without rank normalization or guessing authorship.
        g,e=r.get("genus",""),r.get("specificEpithet","")
        raw=norm(g+" "+e) if present(g) and present(e) else norm(r.get("scientificName",""))
        raw=raw if re.fullmatch(r"[a-z][a-z.-]*_[a-z][a-z.-]*",raw) else None
        if raw:sp_all.add(raw)
        c["rank_exact_binomial"]+=int(s is not None)
        c["trait_exact_rank_rows"]+=int(s in names)
        d=day(r.get("eventDate"));cl=cell_for(r.get("decimalLongitude"),r.get("decimalLatitude"))
        un=number(r.get("coordinateUncertaintyInMeters"))
        timeok=d is not None and dt.date(2019,4,17)<=d<=dt.date(2023,3,16)
        prec=un is not None and 0<un<=1000
        prot=str(r.get("samplingProtocol",""));txt=" ".join(str(r.get(k,"")) for k in ("samplingProtocol","habitat","occurrenceRemarks","eventRemarks","behavior"))
        capt=method(prot,r.get("basisOfRecord",""))=="capture"
        fly=bool(FLYWAY.search(txt));roost=bool(ROOST.search(txt))
        effort=present(r.get("samplingEffort")) or ((number(r.get("sampleSizeValue")) or 0)>0 and present(r.get("sampleSizeUnit")))
        for k,flag in [("exact_date",d is not None),("GEDI_period",timeok),("valid_GEDI_cell",cl is not None),("uncertainty_known",un is not None),
                       ("precision_le1000",prec),("protocol",present(prot)),("explicit_capture",capt),("explicit_flyway_foraging_context",fly),
                       ("explicit_roost_context",roost),("effort_described",effort)]:
            c[k]+=int(flag)
        if present(r.get("countryCode")):countryset.add(str(r["countryCode"]).strip())
        for k in ("locationID","siteID","eventID","parentEventID"):
            if present(r.get(k)):sitefields[k].add(str(r[k]).strip())
        if timeok and raw:sp_period.add(raw)
        if timeok and cl is not None and raw in names:cells_upper[raw].add(cl)
        if timeok and cl is not None and prec and s in names and capt and fly and not roost and effort:
            cells[s].add(cl)
            c["primary_eligible_records"]+=1
    assert c["records"]==4278,"published source row count changed"
    def support(mapping,drop):
        m={s:cs for s,cs in mapping.items() if s not in drop}
        n=len(set().union(*m.values())) if m else 0
        good={s for s,cs in m.items() if len(cs)>=5}
        ng=len({s.split("_")[0] for s in good})
        return {"cells":n,"species":len(m),"species_ge5_cells":len(good),"genera_ge5":ng,
                "species_cell_counts":{s:len(cs) for s,cs in sorted(m.items())},"necessary_pass":n>=30 and len(good)>=10 and ng>=5}
    return {"schema":ss,"counts":dict(c),"country_count":len(countryset),"core_site_identifier_unique_counts":{k:len(v) for k,v in sitefields.items()},
            "all_date_exact_name_upper_bound":len(sp_all),"all_date_V34_name_upper_bound":sorted(names&sp_all),
            "GEDI_period_exact_name_upper_bound":len(sp_period),"GEDI_period_V34_name_upper_bound":sorted(names&sp_period),
            "optimistic_GEDI_period_cells_without_precision_or_method":{"full":support(cells_upper,set()),"excluded":support(cells_upper,excluded)},
            "strict_primary":{"full":support(cells,set()),"excluded":support(cells,excluded)}}

def main():
    o={"status":"START","scope":"one programme source audit only, no structural outcome or ecological fit",
       "contract":"19f44d14d2f5a602db8b3c7a429717367a779fa1","sources":{}}
    save(o)
    try:
        names,excluded=roster()
        reg={}
        o["registry"]=reg
        meta=json.loads(get("https://api.gbif.org/v1/dataset/"+KEY,reg))
        assert meta["key"]==KEY and meta["type"]=="OCCURRENCE"
        assert str(meta.get("doi","")).lower() in {"10.15468/ezy5th","doi:10.15468/ezy5th"}
        assert any(e.get("type")=="DWC_ARCHIVE" and e.get("url")==URLS["archive"] for e in meta.get("endpoints",[]))
        reg.update({k:meta.get(k) for k in ("key","title","type","doi","license","version","modified","pubDate")})
        o["status"]="SOURCE_ACQUISITION";save(o)
        for k,u in URLS.items():
            r={"status":"START","url":u};o["sources"][k]=r
            try:
                b=get(u,r)
                if k=="archive":r["audit"]=audit_core(b,names,excluded)
                else:
                    r["audit"],_,_=tab_audit(b,k)
                    expected=4278 if k=="capture_supplement" else 50
                    r["published_row_count_match"]=r["audit"]["rows"]==expected
                r["status"]="COMPLETE"
            except Exception as e:
                r["status"]="SOURCE_OR_SCHEMA_STOP";r["error_type"]=type(e).__name__
                if isinstance(e,(AssertionError,ValueError,KeyError,zipfile.BadZipFile)):r["validation"]=str(e)[:150]
            save(o)
        a=o["sources"]["archive"]
        o["primary_support_pass"]=a.get("audit",{}).get("strict_primary",{}).get("full",{}).get("necessary_pass",False) and a.get("audit",{}).get("strict_primary",{}).get("excluded",{}).get("necessary_pass",False)
        o["site_join_status"]="SCHEMA_ONLY_NOT_ADMITTED; do not infer site or individual context from header similarities"
        o["status"]="SOURCE_CENSUS_COMPLETE" if all(r["status"]=="COMPLETE" for r in o["sources"].values()) else "SOURCE_CENSUS_PARTIAL"
        save(o)
    except Exception as e:
        o["status"]="REGISTRY_OR_SOURCE_STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:150]
        save(o);raise
if __name__=="__main__":main()
