"""V45a source scale audit, no treatment-effect estimation."""
import io,json,hashlib,re
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
import macro_fd_v45_cansiglio_context_admission as v
OUT=Path("macro_fd_v45a_scale_audit.json")
def save(o):OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");print("V45A_STAGE",o["status"],flush=True)
def fmt(x):
    if re.fullmatch(r"[+-]?\d+",x):return "integer"
    if re.fullmatch(r"[+-]?\d+\.\d+",x):return "dot_decimal"
    if re.fullmatch(r"[+-]?\d+,\d+",x):return "comma_decimal"
    if not x:return "blank"
    return "other"
def summarize(h):
    return {"n":len(h),"ordinary_scale":int(h.ordinary.sum()),"freq_over200":int(h.freq_over200.sum()),"freq_all_over1000":int(h.freq_all_over1000.sum()),"dur_over200":int(h.dur_over200.sum()),"dur_below_point1":int(h.dur_below_point1.sum()),"both_over":int((h.freq_over200&h.dur_over200).sum()),"all_freq_integral_raw":int(h.all_freq_integral_raw.sum()),"all_freq_integral_raw_over200":int((h.all_freq_integral_raw&h.freq_over200).sum()),"fmean_quantiles":v.quant(h.Fmean_num),"dur_quantiles":v.quant(h.Dur_num)}
def main():
    o={"status":"START","source":"10.5281/zenodo.21808015","limits":["diagnostic scale bounds, not verified unit conversion","do not repair numerical values","no ecological effect tested","no raw identifiers exported"]}
    try:
        j=json.loads(v.get(v.URL,4*1024**2,o.setdefault("catalog",{})));assert j["id"]==21808015
        f=[x for x in j["files"] if x["key"]=="Databats_Cansiglio.csv"];assert len(f)==1;f=f[0]
        raw=v.get(f["links"].get("content") or f["links"]["self"],9*1024**2,o.setdefault("source_receipt",{}))
        assert hashlib.sha256(raw).hexdigest()==v.SHA and hashlib.md5(raw).hexdigest()==v.MD5
        d=pd.read_csv(io.BytesIO(raw),sep=";",encoding="utf-8-sig",dtype=str,keep_default_na=False)
        assert len(d)==64275 and d.columns.tolist()==v.FIELDS
        for k in v.FIELDS:d[k]=d[k].str.strip()
        d=d.drop_duplicates().copy()
        assert len(d)==64256
        for k in ["PULSES","Dur","Fmean","Fmin","Fmax"]:d[k+"_num"]=v.num(d[k])
        date,di=v.date_parse(d.DATE);clock,ti=v.clock_parse(d["TIME-12"]);assert date is not None
        d["site"]=pd.factorize(d.SITE,sort=True)[0];d["date"]=pd.factorize(date,sort=True)[0];d["year"]=date.dt.year;d["month"]=date.dt.month
        d["treatment"]=d.TREATMENT;d["label"]=d.SPECIES;d["analyst"]=pd.factorize(d.USERID,sort=True)[0]
        d["analyst_present"]=d.USERID.ne("")
        for k in ["Dur","Fmean","Fmax","Fmin"]:d[k+"_format"]=d[k].map(fmt)
        fcols=["Fmin_num","Fmean_num","Fmax_num"];p=d[["Dur_num","Fmean_num","Fmax_num","Fmin_num"]].to_numpy(float)
        d["freq_over200"]=d[fcols].max(axis=1)>200;d["freq_all_over1000"]=d[fcols].min(axis=1)>=1000
        d["dur_over200"]=d.Dur_num>200;d["dur_below_point1"]=d.Dur_num<.1
        d["ordinary"]=(d[fcols]>=5).all(1)&(d[fcols]<=200).all(1)&d.Dur_num.gt(0)&d.Dur_num.le(200)
        d["all_freq_integral_raw"]=d[["Fmin_format","Fmean_format","Fmax_format"]].eq("integer").all(1)
        o["formats"]={k:d[k+"_format"].value_counts().astype(int).to_dict() for k in ["Dur","Fmean","Fmax","Fmin"]}
        o["all"]=summarize(d)
        o["by_year"]={str(k):summarize(h) for k,h in d.groupby("year")}
        o["by_year_treatment"]={f"{k[0]}:{k[1]}":summarize(h) for k,h in d.groupby(["year","treatment"])}
        o["by_analyst_presence"]={str(k):summarize(h) for k,h in d.groupby("analyst_present")}
        o["by_site"]={str(k):summarize(h) for k,h in d.groupby("site")}
        o["anomaly_numeric_examples"]={}
        # Distinct numeric tokens only, without site/date/label associations.
        for k in ["Dur","Fmean","Fmin","Fmax"]:
            z=d.loc[d[k+"_num"]>200,k].value_counts()
            o["anomaly_numeric_examples"][k]=[{"token":str(t),"n":int(n)} for t,n in z.head(8).items()]
        # Diagnose candidate scaling only; never correct the values.
        high=d.loc[d.freq_all_over1000]
        o["candidate_factor1000"]={"all_freq_ge1000":len(high),"all_freq_div1000_in_5_200":int(((high[fcols]/1000>=5)&(high[fcols]/1000<=200)).all(1).sum()),"all_freq_ge1000_and_dur_over200":int(high.dur_over200.sum()),"high_frequency_with_duration_ordinary":int((high.Dur_num.gt(0)&high.Dur_num.le(200)).sum())}
        complete=np.isfinite(p).all(1)&(p>0).all(1);order=(p[:,2]>=p[:,1])&(p[:,1]>=p[:,3])
        species=~d.label.isin(v.GROUP)&d.label.str.fullmatch(r"[A-Z]{6}")
        ok=complete&order&species&np.isfinite(d.PULSES_num)&d.PULSES_num.ge(3)
        assert int(ok.sum())==59438
        g=d.loc[ok&d.ordinary].copy()
        g["logdur"]=np.log(g.Dur_num);g["logfreq"]=np.log(g.Fmean_num)
        bw=g.Fmax_num-g.Fmin_num;g["logband"]=np.nan;g.loc[bw>0,"logband"]=np.log(bw[bw>0])
        g["clock2"]=-1 if clock is None else (clock.loc[g.index]//2).astype(int)
        o["ordinary_common_records"]=len(g);o["ordinary_excluded_after_original_filter"]=int(ok.sum())-len(g)
        o["ordinary_retained_by_treatment"]={k:len(h) for k,h in g.groupby("treatment")}
        rows=[];stric=[]
        for pmin in [3,5]:
            rows.extend([x|{"pulse_min":pmin} for x in v.build(g,pmin)])
            if clock is not None:stric.extend([x|{"pulse_min":pmin} for x in v.build(g.loc[g.USERID.ne("")],pmin,True)])
        a=pd.DataFrame(rows);a.to_csv("macro_fd_v45a_ordinary_contexts.csv",index=False)
        if stric:pd.DataFrame(stric).to_csv("macro_fd_v45a_ordinary_clock_user_contexts.csv",index=False)
        o["support"]={}
        for n,h in a.groupby("pulse_min"):
            result={}
            for t in ("P1","P2"):
                x=h[h.treatment=="GAP"].merge(h[h.treatment==t],on=["site","date","year","month","label"],validate="one_to_one")
                result["GAP|"+t]={"contexts":len(x),"sites":int(x.site.nunique()),"labels":int(x.label.nunique()),"labels_ge3_sites":int(x.groupby("label").site.nunique().ge(3).sum())}
            o["support"][str(n)]=result
        o["status"]="COMPLETE_SCALE_AUDIT";save(o)
        print("V45A_REPORT",json.dumps(o,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,(AssertionError,ValueError)):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
