"""Publisher supplement candidate support, without trait divergence calculation."""
from collections import Counter
from pathlib import Path
import io,json,re,zipfile,hashlib
import numpy as np,pandas as pd
from docx import Document
import acoustic_expansion_audit as e
import acoustic_sister_census as s
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing
from macro_fd_v10_phylo import tree_source
OUT=Path("acoustic_publisher_support.json")
SPECS={
 "kotila":{"title":"Atmospheric humidity affects global variation of bat echolocation via indirect effects","doi":"10.3389/fevo.2022.934876","id":20965045},
 "zou":{"title":"Correlated evolution of wing morphology and echolocation calls in bats","doi":"10.3389/fevo.2022.1031548"}}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("PUBLISHER_SUPPORT_STAGE",o["status"],flush=True)
def schema(d):
    d=d.copy(); d.columns=[str(k).strip() for k in d.columns]
    if len(set(d.columns))!=len(d.columns):return None
    # Add split genus/epithet candidate only if both are explicitly labeled.
    gen=[k for k in d if k.casefold() in ("genus","genus name")]
    sp=[k for k in d if k.casefold() in ("species","specific epithet","species epithet")]
    if len(gen)==len(sp)==1:
        d["explicit_genus_species"]=d[gen[0]].astype(str)+" "+d[sp[0]].astype(str)
    return d
def key(k):
    return re.sub(r"[^a-z0-9]","",str(k).casefold())
def field(k):
    q=key(k)
    if any(x in q for x in ("reference","source","study","sample","number","sd","standarddeviation","log","ln","corrected","residual")):return None
    if q in ("pf","fpeak","fmaxe","fme","peak","fpk","peakfrequency","peakfrequencykhz","frequency","frequencykhz") or "peakfreq" in q or "frequencypeak" in q:return "PF"
    if q in ("ar","aspectratio","wingaspectratio") or q.startswith("aspectratio"):return "AR"
    if q in ("rwl","relativewingloading") or q.startswith("relativewingload"):return "RWL"
    if q in ("wl","wingloading","wingloadingnm2") or q.startswith("wingloading"):return "WL"
    if q in ("bm","mass","bodymass","bodymassg","bodyweight","weight","weightg") or q.startswith("bodymass"):return "BM"
    if q in ("dura","dur","duration","callduration","calldurationms") or "calldur" in q:return "DUR"
    return None
def coverage(d,rec,ctx,rosters):
    d=schema(d)
    if d is None:rec["status"]="duplicate_headers";return
    pairs,geo,mapped,ac,wn=ctx
    rec["rows"]=len(d);rec["columns"]=list(d.columns)
    opts=[]
    for c in d:
        nm=e.names(d[c]);good=nm.str.fullmatch("[a-z]+_[a-z]+")
        m=set(nm[good])&mapped
        if len(m)>=5:opts.append((len(m),c,nm))
    rec["name_options"]=[{"column":c,"mapped":n} for n,c,_ in sorted(opts,key=lambda x:(-x[0],x[1]))]
    if not opts:return
    # Ambiguous name columns are reported, never silently chosen.
    opts.sort(key=lambda x:(-x[0],x[1]))
    _,c,nm=opts[0]
    if len(opts)>1 and opts[0][0]==opts[1][0] and not nm.equals(opts[1][2]):
        rec["status"]="ambiguous_name";return
    r={}
    rec["fields"]={}
    for k in d:
        role=field(k)
        if role is None:continue
        valid=e.pos(d[k]);m=set(nm[valid])&mapped
        rec["fields"][k]={"role":role,"positive_mapped":len(m),"standalone":e.counts(pairs,m,geo)}
        if role not in r:r[role]=[]
        r[role].append(m)
    # A joint candidate requires all necessary fields in the same source and
    # same row; never combine alternative columns across measurement contexts.
    unique={role:[k for k in d if field(k)==role] for role in r}
    for label,needed in {"PF":["PF"],"PF_mass":["PF","BM"],"wing_physical":["AR","WL"],"wing_relative":["AR","RWL"],"joint_physical":["PF","BM","AR","WL"],"joint_relative":["PF","BM","AR","RWL"]}.items():
        if not all(len(unique.get(z,[]))==1 for z in needed):continue
        ok=np.logical_and.reduce([np.asarray(e.pos(d[unique[z][0]])) for z in needed])
        sub=set(nm[ok])&mapped
        rec.setdefault("same_row_candidates",{})[label]={"species":len(sub),"pairs":e.counts(pairs,sub,geo)}
        rosters.setdefault(label,set()).update(sub)
def scan_table(d,rec,ctx,rosters):
    coverage(d,rec,ctx,rosters)
def workbook(b,rec,ctx,rosters):
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert sum(x.file_size for x in z.infolist())<=100*1024**2
    xl=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
    rec["sheets"]={}
    for name in xl.sheet_names:
        x=xl.parse(name,header=None,dtype=str,keep_default_na=False)
        rr={};rec["sheets"][name]=rr
        # Header location identified using name coverage and declared trait labels, not trait effects.
        candidates=[]
        for i in range(min(6,len(x))):
            header=[str(v).strip() for v in x.iloc[i]]
            if len(set(header))!=len(header):continue
            if not any(field(k) for k in header):continue
            d=x.iloc[i+1:].copy();d.columns=header
            h={};r={}
            scan_table(d,h,ctx,r)
            candidates.append((max((v["mapped"] for v in h.get("name_options",[])),default=0),i,h,r))
        if not candidates:
            rr["header_preview"]=[[str(v)[:80] for v in x.iloc[i]] for i in range(min(2,len(x)))]
            continue
        candidates.sort(key=lambda v:(-v[0],v[1]))
        n,i,h,r=candidates[0];rr.update(h,header_row=i+1)
        if n>=5:
            for k,v in r.items():rosters.setdefault(k,set()).update(v)
def docx(b,rec,ctx,rosters):
    d=Document(io.BytesIO(b));rec["tables"]={}
    for i,t in enumerate(d.tables):
        rows=[[c.text.strip() for c in rr.cells] for rr in t.rows]
        if not rows:continue
        rr={};rec["tables"][str(i)]=rr
        for h in range(min(4,len(rows))):
            cols=rows[h]
            if len(set(cols))!=len(cols) or not any(field(k) for k in cols):continue
            data=[v for v in rows[h+1:] if len(v)==len(cols)]
            scan_table(pd.DataFrame(data,columns=cols),rr,ctx,rosters);rr["header_row"]=h+1;break
        if not rr:rr["header_preview"]=[v[:30] for v in rows[:1]]
def parse(b,name,rec,ctx,rosters,depth=0):
    assert depth<=2
    if b.startswith(b"PK"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert len(z.infolist())<=500 and sum(x.file_size for x in z.infolist())<=100*1024**2
            if "xl/workbook.xml" in z.namelist():return workbook(b,rec,ctx,rosters)
            if "word/document.xml" in z.namelist():return docx(b,rec,ctx,rosters)
            rec["members"]={}
            for v in z.infolist():
                if v.is_dir():continue
                if v.filename.lower().endswith((".xlsx",".docx",".csv",".tsv",".zip")):
                    f={};rec["members"][v.filename]=f
                    parse(z.read(v),v.filename,f,ctx,rosters,depth+1)
                else:rec["members"][v.filename]={"status":"not_tabular_parser"}
    elif name.lower().endswith((".csv",".tsv")):
        scan_table(e.table(b),rec,ctx,rosters)
    else:rec["status"]="unsupported_file"
def metadata(spec,rec):
    ids=[spec["id"]] if "id" in spec else []
    if not ids:
        r=e.SESSION.post("https://api.figshare.com/v2/articles/search",json={"search_for":spec["title"],"limit":30},timeout=(15,30))
        rec["search_http"]=r.status_code;r.raise_for_status()
        ids=sorted({int(v["id"]) for v in r.json() if str(v.get("doi","")).startswith(spec["doi"]+".s") and spec["title"].casefold() in str(v.get("title","")).casefold()})
    rec["ids"]=ids
    assert len(ids)<=10
    for i in ids:
        x={};rec.setdefault("items",{})[str(i)]=x
        j=json.loads(e.get(f"https://api.figshare.com/v2/articles/{i}",2*1024**2,x,"metadata"))
        assert str(j.get("doi","")).startswith(spec["doi"]+".s"),"DOI mismatch"
        assert spec["title"].casefold() in str(j["title"]).casefold(),"title mismatch"
        x["title"]=j["title"];x["doi"]=j["doi"]
        yield j,x
def source_audit(spec,rec,ctx):
    rosters={}
    try:
        for j,x in metadata(spec,rec):
            x["files"]={}
            for v in j["files"]:
                name=v["name"];f={};x["files"][name]=f
                if v["size"]>30*1024**2: f["status"]="size_limit";continue
                raw=e.get(v.get("downloadUrl") or v.get("download_url"),30*1024**2,f,"download")
                assert len(raw)==v["size"] and hashlib.md5(raw).hexdigest()==v["computed_md5"]
                parse(raw,name,f,ctx,rosters)
        pairs,geo,mapped,ac,wn=ctx
        rec["candidate_counts"]={}
        for k,v in rosters.items():
            rec["candidate_counts"][k]={"species":len(v),"alone":e.counts(pairs,v,geo),"new_acoustic_species":len(v-ac),"new_wing_species":len(v-wn)}
            if k in ("PF","PF_mass"):
                rec["candidate_counts"][k].update(union_acoustic=e.counts(pairs,ac|v,geo),union_joint=e.counts(pairs,(ac|v)&wn,geo))
            if k=="wing_physical":rec["candidate_counts"][k].update(union_joint=e.counts(pairs,ac&(wn|v),geo))
        if "PF" in rosters and "wing_physical" in rosters:
            rec["candidate_union_both_domains"]=e.counts(pairs,(ac|rosters["PF"])&(wn|rosters["wing_physical"]),geo)
        rec["status"]="COMPLETE_CANDIDATE_CENSUS"
    except Exception as ex:
        rec["status"]="STOP";rec["error"]=type(ex).__name__+": "+str(ex)[:160]
    return rosters
def main():
    o={"status":"START","stage":"publisher supplement candidate support","limits":["not trait admission","no cross-source trait averaging","no effect fitting","reported data may overlap literature sources","RWL not substituted for WL"]}
    try:
        a=source(o);ns,X,*_=read_ranges(o);w=wing(o)
        mapped=set(ns);ac=mapped&set(a.index);wn=mapped&set(w.index)
        trees=tree_source(o);assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        c=Counter()
        for t in trees:
            tips,ch=s.full_cherries(t);assert len(tips)==5831 and mapped<=tips
            c.update(p for p in ch if set(p)<=mapped)
        pairs={p for p,n in c.items() if n>=s.MIN_STABILITY};ix={n:i for i,n in enumerate(ns)}
        geo={p:s.geography(X[ix[p[0]]],X[ix[p[1]]])[0] for p in pairs}
        assert (len(pairs),e.counts(pairs,ac,geo)["pairs"],e.counts(pairs,ac&wn,geo)["pairs"])==(158,14,3)
        o["baseline"]={"acoustic":e.counts(pairs,ac,geo),"joint":e.counts(pairs,ac&wn,geo)}
        o["status"]="BASELINE_REPLAYED";save(o)
        o["sources"]={};all_r={}
        ctx=(pairs,geo,mapped,ac,wn)
        for k,spec in SPECS.items():
            r={};o["sources"][k]=r
            rr=source_audit(spec,r,ctx)
            for label,roster in rr.items():all_r.setdefault(label,set()).update(roster)
            o["status"]="SOURCE_"+k;save(o)
        augac=ac|all_r.get("PF",set());augwing=wn|all_r.get("wing_physical",set())
        o["combined_candidate_upper_bound"]={"PF":e.counts(pairs,augac,geo),"joint":e.counts(pairs,augac&augwing,geo),"physical_wing_candidate_species":len(augwing)}
        o["status"]="COMPLETE_CANDIDATE_CENSUS";save(o)
        print("PUBLISHER_SUPPORT_SUMMARY",json.dumps({"sources":o["sources"],"combined":o["combined_candidate_upper_bound"]},allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:160];save(o);raise
if __name__=="__main__":main()
