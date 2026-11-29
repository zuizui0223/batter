"""V38 source and sampling support audit. No ecological fitting, no raw record export."""
from pathlib import Path
from collections import Counter
import calendar,hashlib,io,json,os,re,subprocess,zipfile
import numpy as np,pandas as pd,requests

OUT=Path("macro_fd_v38_result.json")
TMP=Path("biotime_v38_inputs")
HERE=Path(__file__).resolve().parent
RECORD=15222193
FILES={
 "biotime_v2_metadata_15April25.csv":("3daed71ed554888309f9f2443a847bea",5*1024**2),
 "biotime_v2_query_15April25.rds":("2fed9f6c8028d4c44d80769c594be056",220*1024**2),
 "references_biotime_v2_15April25.csv":("3c963064177e4369ccb730cee536651e",5*1024**2),
}
BAT= re.compile(r"\b(bats?|chiroptera|chiropterans?|phyllostomids?|vespertilionids?)\b",re.I)
KNOWN={
 "348":{"method":"ground-level mist nets, five nets, six hours/night","kind":"capture"},
 "515":{"method":"mist-net capture, standardized site effort reported","kind":"capture"},
 "516":{"method":"ground-level mist nets; 14 nets in forest/interior vs 7 in edge/matrix","kind":"capture_different_effort"},
 "675":{"method":"fixed netting stations, five nets per station, summer surveys","kind":"capture"},
 "668":{"method":"echolocation recording, Madeira","kind":"acoustic"},
 "731":{"method":"UK ECN bat transects","kind":"noncapture_review"},
}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V38_STAGE",o["status"],flush=True)
def digest(b):return hashlib.sha256(b).hexdigest()
def md5(b):return hashlib.md5(b).hexdigest()
def norm(x):return "_".join(str(x).strip().casefold().replace("_"," ").split())
def field(s):return re.sub("[^a-z0-9]","",str(s).casefold())
def public_get(url,path,cap,rec,expected_size=None,expected_md5=None,headers=None):
    assert url.startswith("https://")
    with requests.get(url,headers=headers or {"User-Agent":"batter-public-source-audit/1.0"},stream=True,timeout=(25,120)) as r:
        rec["http"]=r.status_code
        r.raise_for_status()
        if expected_size is not None and expected_size>cap:raise ValueError("published file exceeds cap")
        h=hashlib.sha256();m=hashlib.md5();n=0
        with path.open("wb") as f:
            for chunk in r.iter_content(1024*1024):
                n+=len(chunk)
                if n>cap:raise ValueError("byte cap exceeded")
                f.write(chunk);h.update(chunk);m.update(chunk)
        rec.update(bytes=n,sha256=h.hexdigest(),md5=m.hexdigest())
        if expected_size is not None:assert n==expected_size,(n,expected_size)
        if expected_md5 is not None:assert m.hexdigest()==expected_md5
def get_sources(o):
    o["zenodo"]={"record":RECORD,"doi":"10.5281/zenodo.15222193","files":{}}
    rec=o["zenodo"]
    meta={}
    public_get(f"https://zenodo.org/api/records/{RECORD}",TMP/"record.json",2*1024**2,meta)
    rec["record_receipt"]=meta
    j=json.loads((TMP/"record.json").read_text());assert j["id"]==RECORD and j["doi"]==rec["doi"]
    rec["version"]=j["metadata"].get("version");rec["record_license"]=j["metadata"].get("license")
    for name,(md,cap) in FILES.items():
        f=[x for x in j["files"] if x["key"]==name];assert len(f)==1
        f=f[0];assert f["checksum"]=="md5:"+md
        url=f["links"].get("content") or f["links"].get("self")
        assert url and url.startswith("https://zenodo.org/")
        info={"filename":name,"published_size":int(f["size"]),"published_md5":md}
        rec["files"][name]=info
        o["status"]="DOWNLOAD_"+("RDS" if name.endswith(".rds") else name.split("_")[2]);save(o)
        public_get(url,TMP/name,cap,info,int(f["size"]),md)
        save(o)
def roster(o):
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15310654534/zip"
    r={};public_get(url,TMP/"v36.zip",4*1024**2,r,265554,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"})
    assert r["sha256"]=="0aba70df2285f320d0172825af1fa61a2778408ca9e69b8fe2f6a9e285870577"
    with zipfile.ZipFile(TMP/"v36.zip") as z:
        assert z.testzip() is None;raw=z.read("macro_fd_v36_result.json")
    assert digest(raw)=="50f0ea0cb0a8d79492d3482f9225c7f54f4acc0a429daf02b577b2157a3d8d13"
    j=json.loads(raw);names=j["roster"]["names"];assert len(names)==139 and len(set(names))==139 and len({s.split("_")[0] for s in names})==65
    r["member_sha256"]=digest(raw);r["names"]=len(names);o["joint_roster"]=r
    f=Path("phylacine/Data/Ranges/Spatial_metadata.csv");b=f.read_bytes()
    assert digest(b)=="ac70e5925cdbdb085757d84fcff7fa6fbab9fe285b2fd5b182233ee19ecfc479"
    d=pd.read_csv(io.BytesIO(b));n=sorted(d.loc[(d["Order.1.2"]=="Chiroptera")&(d["Number.Cells.Current.Range"]>0),"Binomial.1.2"].map(norm))
    assert len(n)==1141 and len(set(n))==1141 and set(names)<=set(n)
    (TMP/"phylacine_names.txt").write_text("\n".join(n)+"\n")
    o["range_names"]={"metadata_sha256":digest(b),"n":len(n)}
    return set(names),set(n)
def values(d,cols):
    return {c:sorted(set(str(x).strip() for x in d[c].dropna() if str(x).strip())) for c in cols}
def calendar_ok(y,m,d):
    if not (np.isfinite(y) and np.isfinite(m) and np.isfinite(d) and y==int(y) and m==int(m) and d==int(d) and 1<=y<=2026 and 1<=m<=12):return False
    return 1<=d<=calendar.monthrange(int(y),int(m))[1]
def support(d,matched,exact):
    # For admission only: any positive measured abundance is a recorded label;
    # count semantics and dedicated-bat classification reported separately.
    z=d.copy()
    for c in ["ABUNDANCE","LATITUDE","LONGITUDE","YEAR","MONTH","DAY"]:z[c+"_num"]=pd.to_numeric(z[c],errors="coerce")
    y=z.YEAR_num;mo=z.MONTH_num;day=z.DAY_num
    coord=np.isfinite(z.LATITUDE_num)&np.isfinite(z.LONGITUDE_num)&z.LATITUDE_num.between(-90,90)&z.LONGITUDE_num.between(-180,180)
    yr=np.isfinite(y)&y.between(1,2026)&y.eq(np.floor(y))
    month=np.isfinite(mo)&mo.between(1,12)&mo.eq(np.floor(mo))
    complete=np.array([calendar_ok(a,b,c) for a,b,c in zip(y,mo,day)])
    desc=z.SAMPLE_DESC.astype(str).str.strip().ne("")
    exact=exact.loc[z.index];matched=matched.loc[z.index]
    positive=np.isfinite(z.ABUNDANCE_num)&z.ABUNDANCE_num.gt(0)
    z["name"]=z.valid_name.map(norm)
    z["label"]=z["name"]
    missing=z.label.eq("")
    if "ID_SPECIES" in z:
        z.loc[missing,"label"]="unresolved_id:"+z.loc[missing,"ID_SPECIES"].astype(str)
    z.loc[z.label.eq(""),"label"]="unresolved"
    z["positive"]=positive;z["exact"]=exact;z["matched"]=matched
    z["valid_month"]=month;z["complete_date"]=complete
    z["event"]=list(zip(z.SAMPLE_DESC,z.YEAR,z.MONTH,z.DAY,z.LATITUDE_num,z.LONGITUDE_num))
    adm=coord&yr&desc
    h=z.loc[adm].copy()
    def quant(a):return np.quantile(a,[0,.25,.5,.75,1]).tolist() if len(a) else None
    def labelsets(t):
        p=t.loc[t.positive];allp=set(p.label);ex=set(p.loc[p.exact,"name"]);ma=set(p.loc[p.matched,"name"])
        return allp,ex,ma
    def el(allp,ex,ma):return len(ma)>=5 and len(ma)/max(1,len(ex))>=.5
    ev=[];conflicts=0
    for key,t in h.groupby("event",sort=False):
        ap,ex,ma=labelsets(t)
        ev.append({"matched":len(ma),"exact":len(ex),"all":len(ap),"eligible":el(ap,ex,ma),"complete":bool(t.complete_date.all())})
        conflicts+=int(t.duplicated(["label"],keep=False).any())
    cy={}
    for key,t in h.groupby(["LATITUDE_num","LONGITUDE_num","YEAR_num"],sort=False):
        ap,ex,ma=labelsets(t);events=t.event.nunique()
        cy[(float(key[0]),float(key[1]),int(key[2]))]={"events":int(events),"matched":ma,"exact":ex,"all":ap,"eligible":el(ap,ex,ma) and events>=3,
                 "month_ok":bool(t.valid_month.all()),"months":frozenset(int(i) for i in t.loc[t.valid_month,"MONTH_num"]),"complete":bool(t.complete_date.all())}
    sites=Counter((a,b) for (a,b,_),v in cy.items() if v["eligible"])
    pairs=0;strict=0
    for (a,b,year_key),v in cy.items():
        other=cy.get((a,b,year_key+1))
        if not (v["eligible"] and other and other["eligible"] and v["month_ok"] and other["month_ok"] and v["months"]==other["months"]):continue
        pairs+=1
        if min(len(v["matched"]-other["matched"]),len(other["matched"]-v["matched"]))>=2:strict+=1
    allp,ex,ma=labelsets(z)
    return {
       "rows":len(z),"positive_rows":int(positive.sum()),"zero_rows":int(z.ABUNDANCE_num.eq(0).sum()),"negative_rows":int(z.ABUNDANCE_num.lt(0).sum()),"missing_nonfinite_abundance_rows":int((~np.isfinite(z.ABUNDANCE_num)).sum()),
       "positive_noninteger_rows":int((positive&~z.ABUNDANCE_num.eq(np.floor(z.ABUNDANCE_num))).sum()),
       "species_resolution_rows":int(exact.sum()),"matched_rows":int(matched.sum()),"positive_labels_all":len(allp),"positive_exact_species":len(ex),"positive_joint_species":len(ma),"positive_joint_names":sorted(ma),
       "coverage_exact_labels":len(ma)/len(ex) if ex else None,"coverage_all_labels":len(ma)/len(allp) if allp else None,
       "positive_unresolved_rows":int((positive&~exact).sum()),"missing_coordinate_rows":int((~coord).sum()),"invalid_year_rows":int((~yr).sum()),"invalid_month_rows":int((~month).sum()),"incomplete_date_rows":int((~complete).sum()),"missing_sample_desc_rows":int((~desc).sum()),
       "coordinates":int(h[["LATITUDE_num","LONGITUDE_num"]].drop_duplicates().shape[0]),"years":sorted(set(int(v) for v in h.YEAR_num)),
       "events":len(ev),"complete_date_events":sum(v["complete"] for v in ev),"events_repeated_label":conflicts,"eligible_events":sum(v["eligible"] for v in ev),
       "event_matched_richness_quantiles":quant([v["matched"] for v in ev]),"event_exact_richness_quantiles":quant([v["exact"] for v in ev]),
       "coordinate_years":len(cy),"eligible_coordinate_years":sum(v["eligible"] for v in cy.values()),"eligible_complete_date_coordinate_years":sum(v["eligible"] and v["complete"] for v in cy.values()),
       "coordinate_year_event_count_quantiles":quant([v["events"] for v in cy.values()]),"coordinate_year_matched_richness_quantiles":quant([len(v["matched"]) for v in cy.values()]),
       "coordinates_two_eligible_years":sum(v>=2 for v in sites.values()),"consecutive_year_pairs_equal_month_coverage":pairs,"consecutive_year_pairs_two_changed_each_side":strict,
       "note":"Sample descriptor + exact reported coordinates and date strings; no true repeat-site or equal effort inference. Positive abundance is recorded, not detection-corrected."}
def audit(o,roster,ranges):
    metadata=pd.read_csv(TMP/"biotime_v2_metadata_15April25.csv",dtype=str,keep_default_na=False,encoding="utf-8-sig")
    refs=pd.read_csv(TMP/"references_biotime_v2_15April25.csv",dtype=str,keep_default_na=False,encoding="utf-8-sig")
    assert "STUDY_ID" in metadata
    o["metadata"]={"rows":len(metadata),"fields":metadata.columns.tolist(),"unique_studies":int(metadata.STUDY_ID.nunique()),"duplicate_id_rows":int(metadata.STUDY_ID.duplicated(keep=False).sum()),"citation_fields":refs.columns.tolist(),"citation_rows":len(refs)}
    schema=dict(line.split("\t",1) for line in (TMP/"schema.tsv").read_text().splitlines());extract=dict(line.split("\t",1) for line in (TMP/"extract.tsv").read_text().splitlines())
    o["query_schema"]=schema;o["extract"]=extract
    ids=pd.read_csv(TMP/"candidate_studies.csv",dtype=str,keep_default_na=False)
    data=pd.read_csv(TMP/"candidate_rows.csv",dtype=str,keep_default_na=False)
    assert int(extract["candidate_rows"])==len(data)
    o["candidate_studies"]=[]
    names=data.valid_name.map(norm);species=data.resolution.str.strip().str.casefold().eq("species")&names.str.fullmatch(r"[a-z][a-z-]+_[a-z][a-z-]+")&~names.str.split("_").str[-1].isin(["sp","spp","cf","aff","unknown","indet"])
    matched=species&names.isin(roster);isbat=species&names.isin(ranges)
    assert int(isbat.sum())==int(extract["matched_bat_rows"])
    license_cols=[k for k in metadata if re.search("licen[cs]",k,re.I)]
    desc_cols=[k for k in ["TITLE","TAXA","ORGANISMS","REALM","AB_BIO","ABUNDANCE_TYPE","BIOMASS_TYPE","SAMPLE_DESC_NAME","GRAIN_SIZE_TEXT"] if k in metadata]
    method_cols=[k for k in metadata if "method" in k.casefold()]
    o["metadata"]["license_fields"]=license_cols;o["metadata"]["method_fields"]=method_cols
    for row in ids.to_dict("records"):
        i=str(row["STUDY_ID"]);m=metadata.loc[metadata.STUDY_ID==i];d=data.loc[data.STUDY_ID==i]
        if not len(d):
            o["candidate_studies"].append({"id":i,"status":"NO_ROWS","metadata_rows":len(m)});continue
        meta=values(m,desc_cols);lic=values(m,license_cols)
        explicit=str(row["explicit_metadata"]).casefold()=="true"
        known=KNOWN.get(i)
        bat_count=int(isbat.loc[d.index].sum());exact_count=int(species.loc[d.index].sum())
        methodstr=" ".join(str(x) for c in method_cols for x in m[c].dropna())
        methods={"mist_net_mentioned":bool(re.search(r"mist[- ]?net",methodstr,re.I)),
                 "acoustic_mentioned":bool(re.search(r"acoustic|echolocation|bat detector",methodstr,re.I)),
                 "capture_mentioned":bool(re.search(r"\bcaptur(?:e|ed|ing)\b|mist[- ]?net",methodstr,re.I))}
        r={"id":i,"metadata_rows":len(m),"metadata":meta,"license":lic,"known_page_method":known,"metadata_method_flags":methods,
           "explicit_bat_metadata":explicit,"exact_range_bat_rows":bat_count,"exact_species_rows":exact_count,"taxon_labels":d.taxon.value_counts().astype(int).to_dict(),"resolution_labels":d.resolution.value_counts().astype(int).to_dict()}
        dedicated=bool(known and known["kind"] in ["capture","capture_different_effort","acoustic","noncapture_review"]) or explicit
        # All candidate rows retained, but mixed or uncertain source not admitted as bat community.
        r["dedicated_candidate"]=dedicated
        r["support"]=support(d,matched, species if dedicated else isbat)
        r["future_count_support"]=bool(dedicated and r["support"]["eligible_coordinate_years"]>=20)
        o["candidate_studies"].append(r)
        print("V38_STUDY",i,json.dumps({"metadata_rows":len(m),"known":known,"dedicated_candidate":dedicated,"rows":len(d),"positive_joint_species":r["support"]["positive_joint_species"],"eligible_coordinate_years":r["support"]["eligible_coordinate_years"],"repeat_coordinates":r["support"]["coordinates_two_eligible_years"],"paired":r["support"]["consecutive_year_pairs_two_changed_each_side"]}),flush=True)
    caps=[r for r in o["candidate_studies"] if r.get("known_page_method",{} ) and r["known_page_method"]["kind"].startswith("capture")]
    admitted=[r for r in caps if r["future_count_support"]]
    o["capture_support_summary"]={"verified_page_capture_studies":len(caps),"studies_20_eligible_coordinate_years":len(admitted),"eligible_coordinate_years":sum(r["support"]["eligible_coordinate_years"] for r in caps),"repeat_coordinate_series":sum(r["support"]["coordinates_two_eligible_years"] for r in caps),"two_changed_pairs_unrarefied":sum(r["support"]["consecutive_year_pairs_two_changed_each_side"] for r in caps),"minimum_future_support_count_only":bool(len(admitted)>=3 and sum(r["support"]["coordinates_two_eligible_years"] for r in admitted)>=10 and sum(r["support"]["consecutive_year_pairs_two_changed_each_side"] for r in admitted)>=100),"effort_and_license_review_required":True}
def main():
    o={"status":"START","stage":"V38 BioTIME 2.0 bat observation admission","limits":["source audit only","no raw records exported","no pooling counts across protocols","study-level licensing and effort need review"]}
    TMP.mkdir(exist_ok=True)
    try:
        r,n=roster(o);o["status"]="ROSTER_VERIFIED";save(o)
        get_sources(o);o["status"]="READ_RDS";save(o)
        subprocess.run(["Rscript",str(HERE/"macro_fd_v38_biotime_extract.R"),str(TMP)],check=True,timeout=480)
        o["status"]="AUDIT_CANDIDATES";save(o);audit(o,r,n)
        o["status"]="COMPLETE_SUPPORT_AUDIT";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:250]
        save(o);raise
if __name__=="__main__":main()
