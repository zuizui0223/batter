"""Source-effort diagnostics and separate outcome-independent measurement validation."""
import hashlib,io,json,pathlib,re
import numpy as np
import pandas as pd
import requests
OUT=pathlib.Path("swiss_effort_measurement");OUT.mkdir(exist_ok=True)
BASE="https://www.envidat.ch/dataset/b64e697c-bef8-455f-a2ca-96e269fdfd1c/resource/"
SOURCES={
"field":("8b121238-5319-4a48-ad15-a0382e8e37f8/download/fielddata_2020-02-14_guilds.csv","99b130491725ceca7c5ec0cc02f2a2c38ad4ae35938e068f385e003ceb7452cb"),
"dictionary":("121b2a4d-d2a0-416e-bd23-3a744cb57b1b/download/variable-description_20220411.csv","a568649eabaf442adb44832a44357659613aa36b7054cf5b311bc8731ac7e170"),
"code":("50bc0f40-a3ab-49d6-82bb-35ffe03d387f/download/r_script_publication_20220405.r","920407a16d86adfc2e97a9ff1a385d0dc4bebc94ae10b636b2891a7b4dfc50fc")}
B=["Krone","var1_fm","var4_fm","müM","Neig"]
PRED=B+["var2_fm"]
Y="Flugh"
report={"status":"START","protocol_commit":"2450ef2790d1dea1448b5665a697a98c3f3125b0","activity_V1":"STOP_NONPOSITIVE_EFFORT","measurement":"NOT_RUN","sources":{}}
def save():
    (OUT/"report.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def require(v,msg):
    if not bool(v):raise ValueError(msg)
def numeric(col):
    s=col.astype("string").str.strip()
    ok=s.str.fullmatch(r"[+-]?(?:[0-9]+(?:[.,][0-9]*)?|[.,][0-9]+)(?:[eE][+-]?[0-9]+)?").fillna(False)
    require(ok.all(),"invalid numeric field "+str(col.name)+" count="+str(int((~ok).sum())))
    a=pd.to_numeric(s.str.replace(",",".",regex=False),errors="raise").astype(float)
    require(np.isfinite(a).all(),"nonfinite "+str(col.name))
    return a
def weights(d):
    n=d.groupby("Stao")["StaoNr"].transform("size").to_numpy(float)
    w=1/(d.Stao.nunique()*n)
    require(np.isclose(w.sum(),1,atol=1e-12),"weights")
    return w
def fit(tr,te,cols):
    w=weights(tr);a=tr[cols].to_numpy(float);b=te[cols].to_numpy(float)
    mu=w@a;sd=np.sqrt(w@((a-mu)**2));zero=sd<=1e-12;sd[zero]=1
    a=(a-mu)/sd;b=(b-mu)/sd;a[:,zero]=0;b[:,zero]=0
    x=np.column_stack([np.ones(len(a)),a]);z=np.column_stack([np.ones(len(b)),b])
    y=tr[Y].to_numpy(float);ym=float(w@y);ys=float(np.sqrt(w@((y-ym)**2)))
    require(ys>1e-12,"constant training response")
    v=(y-ym)/ys
    pen=np.diag([0]+[.1]*len(cols))
    beta=np.linalg.solve(x.T@(w[:,None]*x)+pen,x.T@(w*v))
    err=x.T@(w*(x@beta-v))+pen@beta
    require(np.max(np.abs(err))<1e-9,"linear solve failed")
    pred=ym+ys*(z@beta);obs=te[Y].to_numpy(float)
    require(np.isfinite(pred).all(),"nonfinite predictions")
    return float(weights(te)@((pred-obs)**2)),float(beta[-1])
def main():
    save()
    raw={}
    for key,(link,pin) in SOURCES.items():
        r=requests.get(BASE+link,timeout=(15,45),headers={"User-Agent":"Public ecological data source audit (batter repository)"})
        r.raise_for_status();b=r.content;sha=hashlib.sha256(b).hexdigest()
        require(sha==pin,"source hash mismatch "+key);raw[key]=b;report["sources"][key]={"sha256":sha,"bytes":len(b)}
    d=pd.read_csv(io.StringIO(raw["field"].decode("cp1252")),sep=None,engine="python")
    require(len(d)==748 and d.IDNr.nunique()==748 and d.StaoNr.nunique()==201 and d.Stao.nunique()==18,"source shape")
    require(d.groupby("StaoNr").Stao.nunique().eq(1).all(),"invalid nesting")
    defs=pd.read_csv(io.StringIO(raw["dictionary"].decode("utf-8-sig")),sep=None,engine="python")
    definitions=dict(zip(defs["Var-name"],defs["Explanation"]))
    h=numeric(d.hNacht);bad=h<=0
    endpoints=["Activity","Myotis myotis","LRE","MRE","SRE-MMY","Fledermäuse"]
    stats={}
    for c in endpoints:
        a=numeric(d[c]);stats[c]={"zero_effort_positive_count_rows":int((bad&(a>0)).sum()),"zero_effort_zero_count_rows":int((bad&(a==0)).sum()),"zero_effort_negative_count_rows":int((bad&(a<0)).sum())}
    lines=raw["code"].decode("cp1252").splitlines()
    hits=[i for i,line in enumerate(lines) if re.search(r"hNacht|offset\(|recording hours|recording time|recording duration",line,re.I)]
    report["effort_diagnosis"]={"definition":definitions.get("hNacht"),"nonpositive":int(bad.sum()),"zero":int((h==0).sum()),"negative":int((h<0).sum()),"affected_sites":int(d.loc[bad,"StaoNr"].nunique()),"affected_roosts":int(d.loc[bad,"Stao"].nunique()),"effort_range":[float(h.min()),float(h.max())],"nonpositive_values":sorted(h[bad].unique().tolist()),"response_consistency":stats,"original_code_relevant_lines":[{"line":i+1,"text":lines[i][:500]} for i in hits],"interpretation":"No row excluded; positive-effort model remains stopped pending recording metadata."}
    save();print("SWISS_EFFORT_DIAGNOSIS="+json.dumps(report["effort_diagnosis"],ensure_ascii=False,allow_nan=False),flush=True)
    try:
        for c in PRED+[Y]:
            d[c]=numeric(d[c]);require(d.groupby("StaoNr")[c].nunique().eq(1).all(),"nonconstant site structure "+c)
        require(d.var2_fm.ge(0).all(),"negative LiDAR ratio")
        sites=d[["Stao","StaoNr"]+PRED+[Y]].drop_duplicates()
        require(len(sites)==201 and sites.StaoNr.nunique()==201 and sites.Stao.nunique()==18,"site collapse")
        require(sites.groupby("Stao").size().ge(3).all(),"held-out roost support")
        results=[]
        for group in sorted(sites.Stao.unique()):
            tr=sites[sites.Stao!=group];te=sites[sites.Stao==group]
            require(not(set(tr.StaoNr)&set(te.StaoNr)),"site overlap")
            b,_=fit(tr,te,B);l,s=fit(tr,te,PRED);results.append((b,l,s))
        a=np.asarray(results,float);g=a[:,0]-a[:,1];n=len(g);require(n==18,"fold count")
        ci=np.quantile(g[np.random.default_rng(20261201).integers(0,n,size=(10000,n))].mean(axis=1),[.025,.975])
        loo=(g.sum()-g)/(n-1)
        gates={"mean_positive":bool(g.mean()>0),"positive_roosts":bool((g>0).sum()>=12),"bootstrap_lower_positive":bool(ci[0]>0),"delete_one_positive":bool(loo.min()>0)}
        report["measurement"]={"status":"COMPLETE_EXPLORATORY","site_count":201,"roost_count":18,"response_definition":definitions.get(Y),"response_range":[float(sites[Y].min()),float(sites[Y].max())],"baseline_mse":float(a[:,0].mean()),"lidar_mse":float(a[:,1].mean()),"gain":float(g.mean()),"relative_mse_reduction":float(g.mean()/a[:,0].mean()),"positive_roosts":int((g>0).sum()),"conditional_bootstrap_95":ci.tolist(),"leave_one_range":[float(loo.min()),float(loo.max())],"negative_lidar_slopes":int((a[:,2]<0).sum()),"lidar_slope_range":[float(a[:,2].min()),float(a[:,2].max())],"gates":gates,"screen":all(gates.values()),"sorted_unkeyed_gains":sorted(g.tolist())}
    except Exception as e:
        report["measurement"]={"status":"STOP","error":type(e).__name__+": "+str(e)}
    report["status"]="DIAGNOSTIC_COMPLETE";save()
    print("SWISS_MEASUREMENT="+json.dumps(report["measurement"],ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        report.update(status="STOP",error=type(e).__name__+": "+str(e));save();raise
