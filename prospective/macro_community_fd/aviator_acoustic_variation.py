"""Measured within-species call variation and fixed-budget propagation sensitivity."""
import csv,io,json,hashlib,zipfile,urllib.request,math,re
from pathlib import Path
import numpy as np
import openpyxl
OUT=Path("aviator_acoustic_variation.json")
URL="https://datadryad.org/api/v2/versions/242522/download"
ZIP="648d28d300adbd98a290f2c6c9b2b88cab8dc93b3bf3125a3a6fa94579415657"
FILES={"Acoustic-GPS_logger(GPS_coordinate).CSV":"ba2ff65768b458a541737cb359325c81de5f094a9be898489102f64ff4dc2cb5",
"Acoustic-GPS_logger(GPS_coordinate).kml":"08f174ef966c2f4f3e6918a9f44e0efb8951828bb0c25d5a1b24e96ffe9a7393",
"Acoustic-GPS_logger(Pulse_emission_timing).xlsx":"70bb6b22c70f8e410f36c718102144c1f0d0fd661b75ecce58951eae1159a87f",
"Microphone-array_data.xlsx":"0343ca7db720e32f5269877da5eefa44007bf99b4b1a81ebb12f24bcf8be1c0a",
"README.md":"d8ff1f7bebb3c3835e3e6c59262ac2372ab560ef3fb733f9838e819c67ec1093"}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("AVIATOR_STAGE",o["status"],flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def load(o):
    with urllib.request.urlopen(urllib.request.Request(URL,headers={"User-Agent":"Academic public data verification"}),timeout=45) as r:
        b=r.read(2*1024**2+1);assert len(b)<=2*1024**2
    actual=sha(b)
    o["archive_retrieval"]={"bytes":len(b),"sha256":actual,"initial_sha256":ZIP,"outer_exact":actual==ZIP}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert len(z.namelist())==len(FILES) and set(z.namelist())==set(FILES)
        assert sum(x.file_size for x in z.infolist())<=2*1024**2
        assert z.testzip() is None
        d={k:z.read(k) for k in FILES}
    assert {k:sha(v) for k,v in d.items()}==FILES
    o["source"]={"version":242522,"zip_bytes":len(b),"zip_sha256":actual,"initial_zip_sha256":ZIP,"all_member_hashes_verified":True,"members":FILES}
    w=openpyxl.load_workbook(io.BytesIO(d["Microphone-array_data.xlsx"]),read_only=True,data_only=True)
    assert len(w.sheetnames)==38
    rows=[];nom=0
    def num(v):
        if isinstance(v,(float,int)) and not isinstance(v,bool) and np.isfinite(v):return float(v)
        return np.nan
    for sh in w:
        assert re.fullmatch(r"\d{8}_no\d+_\d+",sh.title)
        it=sh.iter_rows(values_only=True);h=[" ".join(str(x).split()) if x is not None else "" for x in next(it)]
        def find(s):
            ix=[i for i,k in enumerate(h) if k.lower().startswith(s.lower())]
            assert len(ix)==1,(sh.title,s,h)
            return ix[0]
        idx=[find(k) for k in ("Sz","Peak Frequency","Flight speed","IPI")]
        aa=[i for i,k in enumerate(h) if k.startswith("Distance to the Attack point")]
        assert aa
        for r in it:
            nom+=1
            vals=[num(r[k]) if k<len(r) else np.nan for k in idx]
            av=[num(r[k]) for k in aa if k<len(r) and np.isfinite(num(r[k])) and num(r[k])>=0]
            rows.append((sh.title[:8],sh.title,*vals,min(av) if av else np.nan))
    w.close();assert nom==2938 and len({r[0] for r in rows})==9
    dates=np.array([r[0] for r in rows]);sheet=np.array([r[1] for r in rows]);a=np.asarray([r[2:] for r in rows],float)
    o["source"].update(nominal_rows=nom,dates=len(set(dates)),sheets=len(set(sheet)),finite_by_field=dict(zip(["height","PF","speed","IPI","attack_distance"],np.isfinite(a).sum(0).astype(int).tolist())),nonpositive_PF=int(np.sum(np.isfinite(a[:,1])&(a[:,1]<=0))),PF_outside_domain=int(np.sum(np.isfinite(a[:,1])&((a[:,1]<10)|(a[:,1]>110)))))
    return dates,sheet,a
def weight(d,s):
    w=np.zeros(len(d));ds=sorted(set(d))
    for k in ds:
        sm=d==k;ss=sorted(set(s[sm]))
        for j in ss:
            q=sm&(s==j);w[q]=1/(len(ds)*len(ss)*q.sum())
    assert abs(w.sum()-1)<1e-10
    return w
def reach(f,B):
    f=np.asarray(f,float)*1000;assert np.all(f>0)
    T=293.15;h=60*10**(-6.8346*(273.16/T)**1.261+4.6151)
    fo=24+40400*h*(.02+h)/(.391+h);fn=9+280*h
    al=8.686*f*f*(1.84e-11+.01275*np.exp(-2239.1/T)*fo/(fo*fo+f*f)+.1068*np.exp(-3352.0/T)*fn/(fn*fn+f*f))
    l=np.full(f.shape,.1);u=np.full(f.shape,.1*10**(B/20))
    for _ in range(60):
        m=(l+u)/2;ok=20*np.log10(m/.1)+al*(m-.1)<B;l=np.where(ok,m,l);u=np.where(ok,u,m)
    r=(l+u)/2;assert np.max(np.abs(20*np.log10(r/.1)+al*(r-.1)-B))<1e-8
    return r
def qstats(v,w=None):
    v=np.asarray(v,float)
    if not len(v):return None
    return {"n":len(v),"mean":float(np.mean(v) if w is None else np.asarray(w)@v),"min_q05_median_q95_max":np.quantile(v,[0,.05,.5,.95,1]).tolist()}
def components(y,d,s):
    w=weight(d,s);mu=float(w@y);v=float(w@((y-mu)**2));m=np.empty_like(y);n=m.copy()
    for k in set(s):
        q=s==k;m[q]=np.average(y[q],weights=w[q])
    for k in set(d):
        q=d==k;n[q]=np.average(y[q],weights=w[q])
    a=float(w@((y-m)**2));b=float(w@((m-n)**2));c=float(w@((n-mu)**2))
    assert abs(a+b+c-v)<1e-10
    return {"total":v,"within_sheet":a,"between_sheets_within_day":b,"between_day":c,"within_fraction":a/v if v>0 else None}
def fit_predict(X,y,w,Xt):
    mu=w@X;sd=np.sqrt(w@((X-mu)**2));active=sd>1e-12;sd=np.where(active,sd,1.)
    A=(X-mu)/sd;B=(Xt-mu)/sd;A[:,~active]=0;B[:,~active]=0
    intercept=float(w@y);c=np.linalg.solve(A.T@(w[:,None]*A)+.1*np.eye(A.shape[1]),A.T@(w*(y-intercept)))
    g=A.T@(w*(A@c+intercept-y))+.1*c;assert np.max(np.abs(g))<1e-9
    return intercept+B@c
def evaluate(d,s,a,behavior,cut):
    z,f,sp,ipi,att=a.T
    mask=np.isfinite(z)&np.isfinite(f)&(f>=10)&(f<=110)
    if behavior:mask&=np.isfinite(sp)&(sp>=0)&np.isfinite(ipi)&(ipi>0)&np.isfinite(att)&(att>=0)
    keep=[k for k in set(s[mask]) if int(np.sum(mask&(s==k)))>=cut];mask&=np.isin(s,keep)
    d,s,a=d[mask],s[mask],a[mask];z,f,sp,ipi,att=a.T
    out={"rows":len(a),"sheets":len(set(s)),"dates":len(set(d)),"cutoff":cut,"behavior_complete":behavior}
    if len(set(d))<5:out["status"]="SUPPORT_STOP";return out
    y=np.log(f);w=weight(d,s)
    out["PF_kHz"]=qstats(f,w);out["recorded_height_m"]=qstats(z,w)
    out["logPF_variance"]=components(y,d,s)
    r=reach(f,60);out["log_range_variance"]=components(np.log(r),d,s)
    per=[]
    for k in sorted(set(s)):
        q=s==k;v=f[q];rr=r[q];h=z[q];hi=h>np.median(h);lo=h<np.median(h)
        per.append({"date":str(d[q][0]),"rows":int(q.sum()),"PF_q95_q05_ratio":float(np.quantile(v,.95)/np.quantile(v,.05)),
                    "radius_q95_q05_ratio":float(np.quantile(rr,.95)/np.quantile(rr,.05)),
                    "upper_minus_lower_logPF":float(np.log(v[hi]).mean()-np.log(v[lo]).mean()) if hi.sum()>=2 and lo.sum()>=2 else None})
    def dateavg(k):
        vals=[]
        for day in sorted(set(d)):
            x=[v[k] for v in per if v["date"]==day and v[k] is not None]
            if x:vals.append(float(np.mean(x)))
        return {"date_mean":float(np.mean(vals)) if vals else None,"dates":len(vals),"positive_dates":sum(v>0 for v in vals)}
    out["within_sheet_summary"]={k:dateavg(k) for k in ["PF_q95_q05_ratio","radius_q95_q05_ratio","upper_minus_lower_logPF"]}
    out["sheet_summaries"]=per
    X={"H":z[:,None]}
    if behavior:X.update(S=sp[:,None],HS=np.c_[z,sp],B=np.c_[z,sp,np.log(ipi),np.log1p(att)])
    models=["N",*X];P={k:np.full(len(y),np.nan) for k in models}
    for day in sorted(set(d)):
        te=d==day;tr=~te;ww=weight(d[tr],s[tr])
        P["N"][te]=ww@y[tr]
        for k,x in X.items():P[k][te]=fit_predict(x[tr],y[tr],ww,x[te])
    assert all(np.isfinite(v).all() for v in P.values())
    def metric(v):
        return {k:float(w@x) for k,x in {"MSE":(v-y)**2,"MAE":np.abs(v-y)}.items()}
    out["held_date"]={}
    for k,v in P.items():
        r0=metric(v);gain=[]
        for day in sorted(set(d)):
            q=d==day;ww=weight(d[q],s[q]);g=float(ww@((P["N"][q]-y[q])**2-(v[q]-y[q])**2));gain.append(g)
        r0["gain_vs_N"]=metric(P["N"])["MSE"]-r0["MSE"]
        assert abs(r0["gain_vs_N"]-np.mean(gain))<1e-10
        r0["positive_dates"]=sum(g>0 for g in gain);r0["date_gains"]=gain
        r0["leave_one_date_gain_range"]=[float(min((sum(gain)-g)/(len(gain)-1) for g in gain)),float(max((sum(gain)-g)/(len(gain)-1) for g in gain))]
        r0["predicted_outside_domain_fraction"]=float(w@((np.exp(v)<10)|(np.exp(v)>110)))
        out["held_date"][k]=r0
    matched=np.logical_and.reduce([(np.exp(v)>=10)&(np.exp(v)<=110) for v in P.values()])
    out["radius_common_support_rows"]=int(matched.sum())
    out["radius_common_support_weight"]=float(w@matched)
    out["radius_held_date"]={}
    if matched.any():
        ww=weight(d[matched],s[matched])
        for B in (40,60,80):
            truth=np.log(reach(f[matched],B));out["radius_held_date"][str(B)]={}
            for k,v in P.items():
                pr=np.log(reach(np.exp(v[matched]),B));out["radius_held_date"][str(B)][k]={"log_radius_MSE":float(ww@((pr-truth)**2)),"log_radius_MAE":float(ww@abs(pr-truth))}
    out["status"]="SCORED";return out
def main():
    o={"status":"START","limits":["one species/one site, detected localized calls only","sheet is not identified independent individual","height not canopy relative","fixed loss budget not actual detection radius","exploratory behavior diagnostic"]}
    try:
        d,s,a=load(o);o["status"]="SOURCE_VERIFIED";save(o)
        o["cohorts"]={}
        for label,b,c in [("height5",False,5),("height10",False,10),("behavior5",True,5),("behavior10",True,10)]:
            o["cohorts"][label]=evaluate(d,s,a,b,c)
        o["status"]="COMPLETE_OBSERVED_CALL_VARIATION";save(o)
        print("AVIATOR_RESULT",json.dumps({"source":o["source"],"cohorts":{k:{a:b for a,b in v.items() if a!="sheet_summaries"} for k,v in o["cohorts"].items()}},allow_nan=False),flush=True)
    except Exception as e:
        o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
