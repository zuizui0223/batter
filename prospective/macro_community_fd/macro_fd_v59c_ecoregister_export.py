"""V59C: submit the documented public bat download form, census only."""
import csv, collections as C, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import urljoin,urlsplit
import requests
from bs4 import BeautifulSoup

OUT=Path("macro_fd_v59c_result.json")
FORM="https://ecoregister.org/?a=downloadForm"
CAP=50*1024**2
TOTAL=150*1024**2
EXPANDED=200*1024**2
O={"status":"START","contract":"b8464f6be1ed953d3a9f56d47183282378d7dd04","scope":"public source admission only; no ecological fits, raw coordinates or survey IDs","requests":[],"tables":[]}
USED=0
def save():
    OUT.write_text(json.dumps(O,indent=2,ensure_ascii=False,allow_nan=False)+"\n");print("V59C",O["status"],flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def allowed(u):
    p=urlsplit(u)
    return p.scheme=="https" and p.hostname in {"ecoregister.org","www.ecoregister.org"} and not p.username and not p.password
def fetch(s,u,kind,params=None):
    global USED
    assert allowed(u),"outside public source"
    rec={"kind":kind,"host":urlsplit(u).hostname,"status":"START"};O["requests"].append(rec);save()
    with s.get(u,params=params,stream=True,timeout=(20,120),allow_redirects=False) as r:
        rec["http"]=r.status_code;save()
        # One documented form query only; same-host redirects are not guessed or followed.
        assert r.status_code==200,"public source response not HTTP200"
        assert allowed(r.url)
        b=bytearray()
        for chunk in r.iter_content(65536):
            b.extend(chunk);USED+=len(chunk)
            assert len(b)<=CAP and USED<=TOTAL,"source byte cap"
        rec["content_type"]=r.headers.get("Content-Type","")
        disp=r.headers.get("Content-Disposition","")
        hit=re.search(r'filename\s*=\s*"?([^";]+)',disp,re.I)
        rec["filename"]=Path(hit.group(1).strip()).name if hit else None
        rec.update(bytes=len(b),sha256=sha(b),status="COMPLETE");save()
        return bytes(b),rec
def text_of(b):
    for enc in ("utf-8-sig","cp1252"):
        try:return b.decode(enc),enc
        except UnicodeDecodeError:pass
    raise ValueError("unknown text encoding")
def form_query(b):
    s=BeautifulSoup(b,"html.parser")
    # HTML option value defaults to normalized option text if the value attribute is absent.
    def option_value(x):return x.get("value") if x.has_attr("value") else " ".join(x.get_text().split())
    forms=[];diag=[]
    for f in s.find_all("form"):
        sel=f.find("select",attrs={"name":"life_forms"})
        has_bats=bool(sel and any(option_value(x)=="bats" for x in sel.find_all("option")))
        diag.append({"select_names":[x.get("name","") for x in f.find_all("select")],"life_forms_present":sel is not None,
                     "life_forms_bats":has_bats,"implicit_value_options":sum(not x.has_attr("value") for x in sel.find_all("option")) if sel else 0})
        if has_bats:forms.append(f)
    O["form_structure_diagnostic"]=diag;save()
    assert len(forms)==1,"unique bats form not found"
    f=forms[0];method=(f.get("method") or "get").lower();action=urljoin(FORM,f.get("action") or FORM)
    assert method=="get" and allowed(action)
    assert not f.find(["textarea"]) and not f.find("input",attrs={"type":"password"})
    assert not re.search(r"accept (?:the )?terms|agree to (?:the )?terms|sign in|log in",f.get_text(" ",strip=True),re.I),"terms/login ambiguous"
    payload=[];seen_select=set();holocene=0;submit=0
    for x in f.find_all(["input","select","button"]):
        if x.has_attr("disabled"):continue
        name=x.get("name","");typ=(x.get("type") or "text").lower()
        if typ=="submit" or (x.name=="button" and typ in {"submit","text"}):
            submit+=1;assert not name,"named submit requires separate admission";continue
        if not name:continue
        assert not re.search(r"password|token|secret|auth|email|login|user|captcha",name,re.I),"sensitive field"
        if x.name=="select":
            assert re.fullmatch(r"life_forms(?:_[2-8])?",name) and not x.has_attr("multiple")
            val="bats" if name=="life_forms" else ""
            assert any(option_value(o)==val for o in x.find_all("option"))
            seen_select.add(name);payload.append((name,val))
        elif typ=="hidden":
            assert name=="a","unrecognized hidden field"
            assert x.has_attr("value") and x["value"],"empty hidden action"
            payload.append((name,x["value"]))
        elif typ=="checkbox":
            if name=="Holocene":
                assert x.get("value")=="yes" and not x.has_attr("required");holocene+=1
            else:assert not x.has_attr("required"),"required unchecked field"
        elif typ=="text":
            assert name in {"pot","genus","country","southern_limit","northern_limit","western_limit","eastern_limit"}
            assert not x.get("value","") and not x.has_attr("required"),"unexpected nonblank text default"
            payload.append((name,""))
        else:raise AssertionError("unrecognized control type")
    assert seen_select=={"life_forms",*("life_forms_"+str(i) for i in range(2,9))} and holocene==1 and submit==1
    assert sum(n=="a" for n,v in payload)==1
    O["form"]={"method":method,"action_host":urlsplit(action).hostname,"selected":{"life_forms":"bats","geological_intervals":"all_unchecked"},"all_other_selectors_blank":True,"html_sha256":sha(b),"controls":[n for n,v in payload]}
    # Hidden values not exported.
    return action,payload
def norm(s):return re.sub(r"[^a-z0-9]","",s.casefold())
def missing(v):return not v.strip() or v.strip().casefold() in {"na","n/a","nan","null","unknown"}
def audit_rows(headers,rows,tag,enc=None):
    assert len(headers)>=2 and len(set(headers))==len(headers),"ambiguous header"
    fields={h:[] for h in headers}
    for r in rows:
        assert len(r)==len(headers),"inconsistent tabular row length"
        for h,v in zip(headers,r):fields[h].append(str(v))
    n=len(rows)
    assert n<=1000000
    by=C.defaultdict(list)
    for h in headers:by[norm(h)].append(h)
    def choose(keys):
        hit=[h for k in keys for h in by[k]]
        return hit[0] if len(hit)==1 else None
    idcols={k:choose(v) for k,v in {
        "sample":["sampleno","sampleid","samplenumber","sample"],
        "reference":["refno","referenceno","referenceid","referencenumber"],
        "species":["scientificname","speciesname","taxonname","binomial"],
        "genus":["genus"],"epithet":["species","specificepithet"],
        "habitat":["habitat","habitattype"],"alteration":["alteredhabitat","habitatalteration","alteration"],
        "survey_date":["surveydate","samplingdate","eventdate","collectiondate"],
        "survey_year":["surveyyear","samplingyear","eventyear","collectionyear"],
        "method":["samplingprotocol","samplingmethods","samplingmethod","surveymethod","capturemethod"],
        "effort":["samplingeffort","surveyeffort","trappingeffort","nethours"],
        "individual_count":["individualcount","individuals","abundance","count"],
        "latitude":["latitude","decimallatitude"],"longitude":["longitude","decimallongitude"],
        "precision":["coordinateuncertaintyinmeters","coordinateprecision","coordinateaccuracy"],
        "height":["flightheight","flightaltitude","heightaboveground","samplingheight","foreststratum","canopystratum"],
        "country":["country","countrycode"],"time_interval":["timeinterval"],"age_basis":["agebasis"],"lithology":["lithology"],"taphonomy":["taphonomiccontext"]}.items()}
    summary={"table":tag,"rows":n,"headers":headers,"encoding":enc,"recognized_fields":idcols,"nonblank":{h:sum(not missing(v) for v in a) for h,a in fields.items()}}
    for k in ("sample","reference","country"):
        h=idcols[k]
        if h:summary["unique_"+k]=len({v.strip() for v in fields[h] if not missing(v)})
    names=[]
    if idcols["genus"] and idcols["epithet"]:
        for a,b in zip(fields[idcols["genus"]],fields[idcols["epithet"]]):
            s=(a.strip()+" "+b.strip()).casefold()
            if re.fullmatch(r"[a-z-]+ [a-z-]+",s):names.append(s)
    elif idcols["species"] or idcols["epithet"]:
        names=[v.strip().casefold() for v in fields[idcols["species"] or idcols["epithet"]] if re.fullmatch(r"[A-Za-z-]+ [A-Za-z-]+",v.strip())]
    summary["exact_binomial_rows"]=len(names);summary["exact_binomial_count"]=len(set(names))
    for k in ("survey_date","survey_year"):
        h=idcols[k]
        if h:
            years=[]
            for v in fields[h]:
                m=re.fullmatch(r"(\d{4})(?:-\d{2}-\d{2}(?:T[^/]+)?)?",v.strip())
                if m and 1800<=int(m[1])<=2026:years.append(int(m[1]))
            summary[k+"_parsed_years"]={"rows":len(years),"earliest":min(years) if years else None,"latest":max(years) if years else None,"gedi_year_upper_bound_rows":sum(2019<=y<=2023 for y in years)}
    if idcols["time_interval"]:
        v=fields[idcols["time_interval"]]
        c=C.Counter()
        for x in v:
            k=x.strip().casefold()
            if missing(k):c["missing"]+=1
            elif k in {"recent","modern","present","present day","present-day","extant","contemporary"}:c["explicit_modern_label"]+=1
            elif re.search(r"holocene|pleistocene|pliocene|miocene|oligocene|eocene|palaeocene|paleocene|maastrichtian|campanian|cretaceous",k):c["named_geological_interval"]+=1
            else:c["other_unresolved"]+=1
        summary["time_interval_categories"]=dict(c)
    # Count recognized explicitly documented values, not raw location/method remarks.
    if idcols["method"]:
        v=fields[idcols["method"]];summary["method_vocabulary_counts"]={"acoustic":sum(bool(re.search(r"\bacoustic\b|\bultrasound\b|\bbat detector\b",x,re.I)) for x in v),"capture":sum(bool(re.search(r"\bmist[- ]?net|\bharp trap|\bcapture",x,re.I)) for x in v)}
    if idcols["individual_count"]:
        good=0;positive=0
        for v in fields[idcols["individual_count"]]:
            try:x=float(v);good+=int(x>=0 and x<float("inf"));positive+=int(0<x<float("inf"))
            except ValueError:pass
        summary["count_numeric_nonnegative"]=good;summary["count_positive"]=positive
    O["tables"].append(summary)
def delimited(b,tag):
    s,enc=text_of(b)
    assert not s.lstrip().startswith("<"),"HTML not a delimited table"
    # No header guessing from a data row: require a named source metadata or taxon field.
    dialect=csv.Sniffer().sniff(s[:min(len(s),65536)],delimiters=",\t;")
    reader=csv.reader(io.StringIO(s,newline=""),dialect)
    h=next(reader)
    assert any(norm(x) in {"sampleno","sampleid","samplenumber","refno","referenceno","referenceid","referencenumber","genus","species","scientificname","taxonname","habitat","samplename"} for x in h),"not identified data schema"
    rows=[r for r in reader if any(v.strip() for v in r)]
    audit_rows(h,rows,tag,enc)
def inspect(b,rec,tag):
    if b[:4]==b"PK\x03\x04":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert len(z.infolist())<=50 and sum(x.file_size for x in z.infolist())<=EXPANDED
            assert z.testzip() is None
            rec["members"]=[]
            for i in z.infolist():
                name=Path(i.filename).name
                if not name or i.is_dir():continue
                raw=z.read(i);r={"filename":name,"bytes":len(raw),"sha256":sha(raw)};rec["members"].append(r)
                if Path(name).suffix.casefold() in {".csv",".txt",".tsv"}:
                    try:delimited(raw,tag+"/"+name);r["parsed"]=True
                    except (AssertionError,csv.Error,ValueError) as e:r["parsed"]=False;r["reason"]=str(e)[:100]
        return []
    is_html="html" in rec["content_type"].casefold() or bool(re.match(rb"\s*(?:<!doctype|<html)",b,re.I))
    if not is_html:
        try:delimited(b,tag);rec["parsed"]=True
        except (AssertionError,csv.Error,ValueError) as e:rec["parsed"]=False;rec["reason"]=str(e)[:100]
        return []
    soup=BeautifulSoup(b,"html.parser")
    txt=soup.get_text(" ",strip=True)
    rec["html_flags"]={"download":bool(re.search(r"\bdownload",txt,re.I)),"login":bool(re.search(r"\b(?:log|sign) in\b",txt,re.I)),"cc_by":bool(re.search(r"Creative Commons Attribution|CC BY",txt,re.I)),"error":bool(re.search(r"\b(error|not available|no records|no samples)\b",txt,re.I))}
    # Parse explicitly headed HTML data tables only; navigation tables are not source records.
    for i,t in enumerate(soup.find_all("table")):
        h=t.find("tr")
        if h is None:continue
        headers=[x.get_text(" ",strip=True) for x in h.find_all("th")]
        if len(headers)<2 or not any(norm(x) in {"sampleno","sampleid","referenceno","referenceid","genus","species","scientificname"} for x in headers):continue
        rows=[[x.get_text(" ",strip=True) for x in tr.find_all("td")] for tr in t.find_all("tr")[1:]]
        rows=[r for r in rows if r]
        if rows and all(len(r)==len(headers) for r in rows):audit_rows(headers,rows,tag+"/table"+str(i))
    links=[]
    for a in soup.find_all("a",href=True):
        label=" ".join(a.get_text(" ",strip=True).split())
        u=urljoin(FORM,a["href"])
        if not allowed(u):continue
        # Only explicitly labeled file/download links for the four source tables.
        if re.search(r"\b(samples?|register|species|references?)\b",label,re.I) and (re.search(r"\bdownload\b|\.(csv|tsv|txt|zip)\b",label,re.I) or re.search(r"\.(csv|tsv|txt|zip)(?:[?#]|$)",u,re.I)):
            if u not in [v for v,l in links]:links.append((u,label[:100]))
    rec["explicit_download_link_count"]=len(links)
    return links
def main():
    save()
    try:
        with requests.Session() as s:
            s.headers["User-Agent"]="batter-V59C-public-data-export/1.0"
            b,_=fetch(s,FORM,"public_form")
            a,p=form_query(b);O["status"]="FORM_ADMITTED";save()
            # HTML GET form submission uses the actual action path, replacing its query.
            from urllib.parse import urlunsplit
            u=urlsplit(a);a=urlunsplit((u.scheme,u.netloc,u.path,"",""))
            b,r=fetch(s,a,"public_bat_export",params=p)
            O["status"]="EXPORT_RECEIVED";save()
            links=inspect(b,r,"export");assert len(links)<=8,"download link cap"
            for i,(u,label) in enumerate(links):
                raw,receipt=fetch(s,u,"explicit_download_"+str(i+1));receipt["source_link_label"]=label
                inspect(raw,receipt,"linked_"+str(i+1));save()
        O["status"]="TABLE_CENSUS_COMPLETE" if O["tables"] else "EXPORT_SCHEMA_STOP"
        save()
    except Exception as e:
        O["last_status"]=O["status"];O["status"]="SOURCE_OR_SCHEMA_STOP";O["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError,csv.Error)):O["reason"]=str(e)[:180]
        save();raise
if __name__=="__main__":main()
