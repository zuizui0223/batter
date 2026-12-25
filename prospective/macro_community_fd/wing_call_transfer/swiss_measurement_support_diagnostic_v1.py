"""Post-result error/support diagnosis only. Replay the frozen measurement models.
No changes to model, predictor, site cohort, outcome, weights, or failed screen.
No site/roost identifiers or raw rows exported.
"""
import hashlib,io,json,pathlib
import numpy as np
import pandas as pd
import requests
from swiss_effort_measurement_v1 import BASE,SOURCES,B,PRED,Y,numeric,weights,require
OUT=pathlib.Path("swiss_measurement_support_diagnostic");OUT.mkdir(exist_ok=True)
RECEIPT=pathlib.Path(__file__).with_name("SWISS_EFFORT_MEASUREMENT_RECEIPT_20261201.json")
report={"status":"START","measurement_screen":"FAIL_UNCHANGED","scope":"post-result descriptive error/support audit, not a new predictive test","receipt_commit":"91b18618a68919080a1dd05531cddb0da13278db"}
def save():
    (OUT/"report.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def calc(tr,te,cols):
    w=weights(tr);a=tr[cols].to_numpy(float);b=te[cols].to_numpy(float)
    mu=w@a;sd=np.sqrt(w@((a-mu)**2));zero=sd<=1e-12;sd[zero]=1
    a=(a-mu)/sd;b=(b-mu)/sd;a[:,zero]=0;b[:,zero]=0
    x=np.column_stack([np.ones(len(a)),a]);z=np.column_stack([np.ones(len(b)),b])
    y=tr[Y].to_numpy(float);ym=float(w@y);ys=float(np.sqrt(w@((y-ym)**2)))
    require(ys>1e-12,"constant training response")
    v=(y-ym)/ys;pen=np.diag([0]+[.1]*len(cols))
    beta=np.linalg.solve(x.T@(w[:,None]*x)+pen,x.T@(w*v))
    require(np.max(np.abs(x.T@(w*(x@beta-v))+pen@beta))<1e-9,"linear solve")
    pred=ym+ys*(z@beta)
    require(np.isfinite(pred).all(),"nonfinite prediction")
    return pred,b,beta
def mm(x):
    x=np.asarray(x,float);return [float(x.min()),float(x.max())]
def main():
    raw={}
    for key,(link,pin) in SOURCES.items():
        r=requests.get(BASE+link,timeout=(15,45),headers={"User-Agent":"Public ecological data source audit (batter repository)"})
        r.raise_for_status();data=r.content;require(hashlib.sha256(data).hexdigest()==pin,"source hash "+key);raw[key]=data
    d=pd.read_csv(io.StringIO(raw["field"].decode("cp1252")),sep=None,engine="python")
    require(len(d)==748 and d.IDNr.nunique()==748 and d.StaoNr.nunique()==201 and d.Stao.nunique()==18,"cohort")
    require(d.groupby("StaoNr").Stao.nunique().eq(1).all(),"nesting")
    for c in PRED+[Y]:
        d[c]=numeric(d[c]);require(d.groupby("StaoNr")[c].nunique().eq(1).all(),"nonconstant "+c)
    require(d.var2_fm.ge(0).all(),"negative ratio")
    sites=d[["Stao","StaoNr"]+PRED+[Y]].drop_duplicates()
    require(len(sites)==201 and sites.StaoNr.nunique()==201 and sites.Stao.nunique()==18,"site cohort")
    require(sites.groupby("Stao").size().ge(3).all(),"site support")
    rows=[]
    for group in sorted(sites.Stao.unique()):
        tr=sites[sites.Stao!=group];te=sites[sites.Stao==group]
        require(not(set(tr.StaoNr)&set(te.StaoNr)),"site leakage")
        p0,_,_=calc(tr,te,B);p1,z,beta=calc(tr,te,PRED)
        obs=te[Y].to_numpy(float);e0=(p0-obs)**2;e1=(p1-obs)**2;delta=e0-e1
        # Support diagnostics defined entirely using training ranges.
        outside={}
        for c in PRED:
            lo,hi=mm(tr[c]);q=te[c].to_numpy(float)
            outside[c]={"training_range":[lo,hi],"heldout_range":mm(q),"outside_training_range":int(((q<lo)|(q>hi)).sum())}
        bad=delta<0;loss=-delta[bad]
        rows.append({"n_sites":len(te),"baseline_mse":float(weights(te)@e0),"lidar_mse":float(weights(te)@e1),"gain":float(weights(te)@delta),"lidar_slope":float(beta[-1]),"support":outside,"max_abs_standardized_lidar":float(np.abs(z[:,-1]).max()),"n_sites_any_predictor_outside_training_range":int(((te[PRED]<tr[PRED].min())|(te[PRED]>tr[PRED].max())).any(axis=1).sum()),"observed_field_range":mm(obs),"training_field_range":mm(tr[Y]),"baseline_prediction_range":mm(p0),"lidar_prediction_range":mm(p1),"site_gain_range":mm(delta),"sites_with_negative_gain":int(bad.sum()),"largest_share_of_worsening":float(loss.max()/loss.sum()) if len(loss) else None})
    require(len(rows)==18,"fold count")
    old=json.loads(RECEIPT.read_text())["measurement"]
    gains=np.asarray([r["gain"] for r in rows])
    require(np.allclose(np.sort(gains),old["sorted_unkeyed_gains"],rtol=0,atol=1e-8),"gain replay")
    require(abs(np.mean([r["baseline_mse"] for r in rows])-old["baseline_mse"])<1e-8,"baseline replay")
    require(abs(np.mean([r["lidar_mse"] for r in rows])-old["lidar_mse"])<1e-8,"lidar replay")
    rows.sort(key=lambda r:r["gain"])
    report.update(status="COMPLETE_DESCRIPTIVE",replay_passed=True,n_sites=201,n_roosts=18,worst_fold=rows[0],other_folds={"outside_lidar_range_roosts":sum(r["support"]["var2_fm"]["outside_training_range"]>0 for r in rows[1:]),"max_abs_standardized_lidar_range":mm([r["max_abs_standardized_lidar"] for r in rows[1:]]),"gain_range":mm([r["gain"] for r in rows[1:]])},all_unkeyed_roost_diagnostics=rows,interpretation="Support violation or large leverage is diagnostic only, not causal attribution. Failed original screen retained. No exclusions or model selection.")
    save()
    print("SWISS_SUPPORT_DIAGNOSTIC="+json.dumps({k:v for k,v in report.items() if k!="all_unkeyed_roost_diagnostics"},ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        report.update(status="STOP",error=type(e).__name__+": "+str(e));save();raise
