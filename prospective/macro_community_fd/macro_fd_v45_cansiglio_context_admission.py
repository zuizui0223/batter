"""V45 verified Cansiglio support audit and anonymous context-level call summaries."""
from pathlib import Path
from collections import Counter
import hashlib,io,json,re
import numpy as np,pandas as pd,requests
OUT=Path("macro_fd_v45_admission.json")
CELLS=Path("macro_fd_v45_contexts.csv")
STRICT=Path("macro_fd_v45_clock_user_contexts.csv")
URL="https://zenodo.org/api/records/21808015"
SHA="36b900a100d02d39560e572970dac59c8d375392de63a9ccf1134ba8742daf8a"
MD5="76b954fd896ad182aa5a9b97516b6535"
FIELDS="SITE TREATMENT DATE TIME-12 SPECIES PULSES Sc Dur Fmax Fmin Fmean TBC Fk Tk S1 Tc Qual FILES USERID".split()
GROUP={"EPT","MYO","NYC","PLE"}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V45_STAGE",o["status"],flush=True)
def get(url,cap,rec):
    with requests.get(url,stream=True,timeout=(20,90)) as r:
        rec["http"]=r.status_code;r.raise_for_status();out=bytearray()
        for x in r.iter_content(65536):
            out.extend(x)
            if len(out)>cap:raise ValueError("source size cap")
    raw=bytes(out);rec.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),md5=hashlib.md5(raw).hexdigest());return raw
def num(s):
    z=s.str.strip()
    assert not z.str.contains(r"\d[.,]\d+[.,]\d+",regex=True).any(),"ambiguous numeric format"
    return pd.to_numeric(z.str.replace(",",".",regex=False),errors="coerce")
def quant(x):
    a=np.asarray(x,float);a=a[np.isfinite(a)]
    return np.quantile(a,[0,.01,.25,.5,.75,.99,1]).tolist() if len(a) else None
def date_parse(z):
    # Only accept unambiguous year-first, or consistent day-first supported
    # by a day >12 and no month-first-only evidence, and years 2022–25.
    z=z.str.strip()
    formats=["%Y-%m-%d","%Y/%m/%d","%d/%m/%Y","%d-%m-%Y","%d.%m.%Y","%m/%d/%Y","%m-%d-%Y","%d/%m/%y","%d-%m-%y","%m/%d/%y","%Y%m%d"]
    good=[]
    for f in formats:
        t=pd.to_datetime(z,format=f,errors="coerce")
        if t.notna().all() and t.dt.year.between(2022,2025).all():
            if not any(t.equals(a[1]) for a in good):good.append((f,t))
    if len(good)!=1:return None,{"candidate_formats":[f for f,t in good],"example_date_shapes":dict(Counter(re.sub(r"\d","d",x) for x in z.unique()))}
    return good[0][1],{"format":good[0][0]}
def clock_parse(z):
    z=z.str.strip()
    # Do not assign AM/PM to a 12-hour clock without explicit evidence.
    a=z.str.extract(r"^([01]?\d|2[0-3]):([0-5]\d)(?::([0-5]\d)(?:\.\d+)?)?$")
    if a[0].notna().all() and a[0].astype(int).max()>12:
        return a[0].astype(int),{"format":"unambiguous 24h clock"}
    if z.str.fullmatch(r"\d{1,2}([.,]\d+)?").all():
        n=num(z)
        if n.between(0,24,inclusive="left").all() and n.max()>12:
            return np.floor(n).astype(int),{"format":"numeric hour (0–24); descriptive"}
    return None,{"format":"unresolved","shape_counts":dict(Counter(re.sub(r"\d","d",x) for x in z.unique()))}
def build(g,threshold,strict=False):
    a=g.loc[g["PULSES_num"]>=threshold].copy()
    keys=["site","date","year","month","treatment","label"]+(["clock2","analyst"] if strict else [])
    rows=[]
    for k,h in a.groupby(keys,sort=True,dropna=False):
        if len(h)<5:continue
        n={x:y for x,y in zip(keys,k)}
        n.update(n_records=len(h),duration=float(h.logdur.median()),frequency=float(h.logfreq.median()),
                 bandwidth=float(h.logband.median()) if h.logband.notna().sum()>=5 else np.nan,
                 median_pulses=float(h.PULSES_num.median()))
        rows.append(n)
    return rows
def main():
    o={"status":"START","source_doi":"10.5281/zenodo.21808015","source_receipt":{},"limits":["recorded parameters, not individual plasticity","source labels not verified individuals or search-phase calls","calendar date not verified survey night","no raw records, coordinates, file names or user identifiers exported"]}
    try:
        j=json.loads(get(URL,4*1024**2,o.setdefault("catalog",{})));assert j["id"]==21808015 and j["doi"]==o["source_doi"]
        o["license"]=j["metadata"].get("license")
        f=[x for x in j["files"] if x["key"]=="Databats_Cansiglio.csv"];assert len(f)==1;f=f[0]
        assert f["size"]==7314848 and f["checksum"]=="md5:"+MD5
        raw=get(f["links"].get("content") or f["links"]["self"],9*1024**2,o["source_receipt"])
        assert o["source_receipt"]["sha256"]==SHA and o["source_receipt"]["md5"]==MD5 and len(raw)==7314848
        d=pd.read_csv(io.BytesIO(raw),sep=";",encoding="utf-8-sig",dtype=str,keep_default_na=False)
        assert len(d)==64275 and d.columns.tolist()==FIELDS
        for k in FIELDS:d[k]=d[k].str.strip()
        assert d.SITE.nunique()==17 and d.DATE.nunique()==119 and d.TREATMENT.nunique()==5 and d.SPECIES.nunique()==29
        o["census"]={"rows":len(d),"sites":int(d.SITE.nunique()),"date_strings":int(d.DATE.nunique()),"treatment_counts":d.TREATMENT.value_counts().astype(int).to_dict(),"label_counts":d.SPECIES.value_counts().astype(int).to_dict(),"exact_duplicate_rows":int(d.duplicated().sum()),"blank_counts":{k:int(d[k].eq("").sum()) for k in FIELDS},"FILES_unique":int(d.FILES.nunique()),"FILES_nonempty":int(d.FILES.ne("").sum()),"USERID_unique":int(d.USERID.nunique())}
        for k in ["SITE","DATE","TREATMENT","SPECIES"]:assert d[k].ne("").all()
        d=d.drop_duplicates().copy()
        for k in ["PULSES","Dur","Fmean","Fmin","Fmax","Qual"]:d[k+"_num"]=num(d[k])
        o["numeric"]={k:{"finite":int(np.isfinite(d[k+"_num"]).sum()),"positive":int(d[k+"_num"].gt(0).sum()),"quantiles":quant(d[k+"_num"])} for k in ["PULSES","Dur","Fmean","Fmin","Fmax","Qual"]}
        date,info=date_parse(d.DATE);o["date_schema"]=info
        clock,tinfo=clock_parse(d["TIME-12"]);o["time_schema"]=tinfo
        d["site"]=pd.factorize(d.SITE,sort=True)[0];d["date"]=pd.factorize(d.DATE,sort=True)[0];d["treatment"]=d.TREATMENT;d["label"]=d.SPECIES
        d["analyst"]=pd.factorize(d.USERID,sort=True)[0]
        # Count overlap without assigning unverifiable treatment meanings.
        o["site_structure"]=[{"site":int(k),"treatments":sorted(set(h.TREATMENT)),"dates":int(h.DATE.nunique()),"n":len(h),"year_counts":{} if date is None else date.loc[h.index].dt.year.value_counts().astype(int).to_dict()} for k,h in d.groupby("site")]
        if date is None:o["status"]="DATE_SCHEMA_STOP";save(o);return
        d["year"]=date.dt.year;d["month"]=date.dt.month;d["date"]=pd.factorize(date,sort=True)[0]
        o["years"]=d.year.value_counts().astype(int).to_dict()
        p=d[["Dur_num","Fmean_num","Fmax_num","Fmin_num"]].to_numpy(float)
        complete=np.isfinite(p).all(1)&(p>0).all(1);order=(p[:,2]>=p[:,1])&(p[:,1]>=p[:,3])
        species=~d.label.isin(GROUP)&d.label.str.fullmatch(r"[A-Z]{6}")
        pulses=np.isfinite(d.PULSES_num)&d.PULSES_num.ge(3)
        ok=complete&order&species&pulses
        o["filters"]={"after_dedup":len(d),"finite_positive_four":int(complete.sum()),"frequency_order_consistent":int((complete&order).sum()),"species_like_label_rows":int(species.sum()),"pulse_ge3":int(pulses.sum()),"common":int(ok.sum()),"common_ge5_pulses":int((ok&d.PULSES_num.ge(5)).sum()),"noninteger_positive_pulses":int((np.isfinite(d.PULSES_num)&d.PULSES_num.gt(0)&~d.PULSES_num.eq(np.floor(d.PULSES_num))).sum())}
        g=d.loc[ok].copy();g["logdur"]=np.log(g.Dur_num);g["logfreq"]=np.log(g.Fmean_num)
        g["logband"]=np.nan;bw=g.Fmax_num-g.Fmin_num;g.loc[bw>0,"logband"]=np.log(bw[bw>0])
        g["clock2"]=-1 if clock is None else (clock.loc[g.index]//2).astype(int)
        # FILES may be an indicator; never assume it uniquely identifies a call.
        o["FILES_audit"]={"constant_or_binary":d.FILES.nunique()<=2,"distinct_nonempty":int(d.loc[d.FILES.ne(""),"FILES"].nunique()),"unique_nonempty_row_fraction":float(d.loc[d.FILES.ne(""),"FILES"].nunique()/max(1,d.FILES.ne("").sum()))}
        o["valid_treatment_support"]=[{"treatment":k,"records":len(h),"sites":int(h.site.nunique()),"dates":int(h.date.nunique()),"labels":int(h.label.nunique())} for k,h in g.groupby("treatment")]
        rows=[];strictrows=[]
        for threshold in [3,5]:
            r=build(g,threshold)
            rows.extend([x|{"pulse_min":threshold} for x in r])
            if clock is not None:
                r2=build(g.loc[g.USERID.ne("")],threshold,True)
                strictrows.extend([x|{"pulse_min":threshold} for x in r2])
        a=pd.DataFrame(rows)
        if len(a):a.to_csv(CELLS,index=False)
        if strictrows:pd.DataFrame(strictrows).to_csv(STRICT,index=False)
        o["aggregated_contexts"]={"primary_cells":int((a.pulse_min==3).sum()) if len(a) else 0,"strict_pulse_cells":int((a.pulse_min==5).sum()) if len(a) else 0,"same_clock_analyst_cells":len(strictrows)}
        o["pair_support"]={}
        if len(a):
            for n,h in a.groupby("pulse_min"):
                pairs={}
                for t1 in sorted(h.treatment.unique()):
                    for t2 in sorted(h.treatment.unique()):
                        if t1>=t2:continue
                        x=h[h.treatment==t1].merge(h[h.treatment==t2],on=["site","date","year","month","label"],suffixes=("_1","_2"),validate="one_to_one")
                        counts=x.groupby("label").site.nunique()
                        pairs[f"{t1}|{t2}"]={"contexts":len(x),"sites":int(x.site.nunique()),"labels":int(x.label.nunique()),"labels_ge3_sites":int(counts.ge(3).sum())}
                o["pair_support"][str(n)]=pairs
        o["status"]="COMPLETE_CONTEXT_AUDIT";save(o)
        print("V45_SUPPORT",json.dumps({k:o[k] for k in ("census","date_schema","time_schema","site_structure","filters","aggregated_contexts","pair_support")},default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
