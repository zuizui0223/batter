"""MD4E2 observed early flight speed and independent later acoustic track time."""
import sys,io,zipfile,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

p,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
assert sha(p.read_bytes())=="995553ec3ac042ffd43d1bee248b067bbf9b51c63bc7bef316574a5642a15138"
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    raw=z.read("source.csv")
assert sha(raw)=="5425b39d4c36184567ec22b38a871ee27a7cf02834e021de4da82f6d0f065cdf"
assert hashlib.md5(raw).hexdigest()=="60ce63b79fd8a5b9bc4771997de97839"
d=pd.read_csv(io.BytesIO(raw),sep=";",decimal=",")
assert len(d)==15346 and d.Trajectory_identifier.nunique()==1319
assert d.id_site.nunique()==29 and d.date.nunique()==9
keys=["id_site","date","Species_corrected","typeSite","guild"]
G=d.groupby("Trajectory_identifier",sort=False)
assert G[keys].nunique().max().eq(1).all()
assert G.Speed.first().eq(999).all()
# Source times are coarse, not precise subsecond timestamps.
# Pandas >=3 may infer microsecond-resolution datetime. Explicit nanosecond unit
# before integer conversion; validate independently against Python timestamps.
parsed=pd.to_datetime(d.date.str.replace(":","-")+"T"+d.time,format="ISO8601",utc=True)
d["time_s"]=parsed.dt.as_unit("ns").astype("int64")/1e9
from datetime import datetime
check=d[["date","time","time_s"]].drop_duplicates()
expected=np.array([datetime.fromisoformat(x.replace(":","-")+"T"+y).timestamp() for x,y in zip(check.date,check.time)])
assert np.array_equal(check.time_s.to_numpy(),expected)
assert d.time_s.between(1.66e9,1.67e9).all()
assert np.all(d.time_s%1==0)
species=["Pipkuh","Pipnat","Pippip","Pippyg","Nyclei","Pleaus"]
R={"status":"START","protocol":"ee946e382a7ba6b2fcd11397b5ebacbda1b0bf1d","source_sha256":sha(raw),
   "source_rows":len(d),"source_trajectories":G.ngroups,"source_site_nights":d.id_site.nunique(),"source_dates":d.date.nunique(),
   "paper_source_count_difference":[73,2],"morphology_gate":False,"detection_calibration_gate":False,"scenarios":{}}
audit={"ridge_solution_error":0.,"prediction_replay_error":0.,"tick_reconstruction_error_s":0.,"split_fits":0}
def build(n0,vmax):
    records=[];counts={"all":0,"minimum_positions":0,"recoverable":0,"clock_consistent":0,"early_speed":0,"exact_six":0,"finite_covariates":0}
    for tid,g in G:
        counts["all"]+=1
        if len(g)<n0+2:continue
        counts["minimum_positions"]+=1
        a=g[["x (m)","y (m)","z (m)"]].to_numpy(float);v=g.Speed.to_numpy(float)[1:]
        delta=np.diff(a,axis=0);dist=np.linalg.norm(delta,axis=1)
        if not (np.isfinite(a).all() and np.isfinite(v).all() and (v>0).all() and (v!=999).all() and (dist>0).all()):continue
        dt=dist/v;ticks=np.rint(dt*640)
        if not (np.max(abs(dt*640-ticks))<=.001 and (ticks>0).all()):continue
        rr=ticks/640
        audit["tick_reconstruction_error_s"]=max(audit["tick_reconstruction_error_s"],float(abs(dt-rr).max()))
        counts["recoverable"]+=1
        t=g.time_s.to_numpy(float)
        if not ((np.diff(t)>=0).all() and abs(dt.sum()-(t[-1]-t[0]))<=2.01):continue
        counts["clock_consistent"]+=1
        if not (v[:n0]<=vmax).all():continue
        counts["early_speed"]+=1
        s=g.Species_corrected.iloc[0]
        if s not in species:continue
        counts["exact_six"]+=1
        pr=g.Imprecision.to_numpy(float)[:n0+1]
        r=np.linalg.norm(a[n0]);net=np.linalg.norm(a[n0]-a[0])
        if not (np.isfinite(pr).all() and (pr>0).all() and net>0):continue
        counts["finite_covariates"]+=1
        records.append({"trajectory":int(tid),"site":g.id_site.iloc[0],"date":g.date.iloc[0],"species":s,
          "treatment":int(g.typeSite.iloc[0]=="T"),"log_early_speed":float(np.log(v[:n0]).mean()),
          "log_early_time":float(np.log(rr[:n0].sum())),"radius":float(r),"z":float(a[n0,2]),
          "radial_change":float((r-np.linalg.norm(a[0]))/net),"log_precision":float(np.log(pr).mean()),
          "future_time":float(rr[n0:].sum()),"future_n":len(rr)-n0,"coarse_future_s":float(t[-1]-t[n0])})
    f=pd.DataFrame(records)
    assert len(f)>50 and f.date.nunique()>=5 and f.species.nunique()==6
    return f,counts
def weights(f,equal_species=False):
    n=f.groupby("date").date.transform("size").to_numpy(float)
    if equal_species:
        n=f.groupby(["date","species"]).date.transform("size").to_numpy(float)
        n*=f.groupby("date").species.transform("nunique").to_numpy(float)
    w=1/n
    return w/w.sum()
def within(f,y):
    a=f.copy();a["y"]=y
    a=a.loc[a.groupby(["site","species"]).y.transform("size")>=3].copy()
    a["x"]=a.log_early_speed-a.groupby(["site","species"]).log_early_speed.transform("mean")
    a["y"]=a.y-a.groupby(["site","species"]).y.transform("mean")
    w=1/a.groupby(["site","species"]).y.transform("size")
    def slope(g):
        i=g.index;xx=g.x;yy=g.y;ww=w.loc[i]
        return float((ww*xx*yy).sum()/(ww*xx*xx).sum()) if (ww*xx*xx).sum()>0 else None
    return {"n":len(a),"groups":a.groupby(["site","species"]).ngroups,
            "slope":slope(a),"per_date":{k:slope(g) for k,g in a.groupby("date")},
            "delete_date":{k:slope(a.loc[a.date!=k]) for k in sorted(a.date.unique())}}
base=["treatment","log_early_time","radius","z","radial_change","log_precision"]
def design(tr,te,cols):
    a=tr[cols].to_numpy(float);b=te[cols].to_numpy(float)
    # Fixed roster, training support verified. Drop one species as reference.
    a=np.column_stack([a,*[tr.species.eq(s).to_numpy(float) for s in species[1:]]])
    b=np.column_stack([b,*[te.species.eq(s).to_numpy(float) for s in species[1:]]])
    mu=a.mean(0);sd=a.std(0);zero=sd<1e-10;sd[zero]=1
    a=(a-mu)/sd;b=(b-mu)/sd;a[:,zero]=0;b[:,zero]=0
    return np.c_[np.ones(len(a)),a],np.c_[np.ones(len(b)),b],sd
foldrows=[];rowpred=[]
def cross(f,y,tag,equal_species=False,omit_early_time=False):
    f=f.copy();f["y"]=y;cols=[k for k in base if not(omit_early_time and k=="log_early_time")]
    rows=[]
    for held in sorted(f.date.unique()):
        tr=f.loc[f.date!=held];te=f.loc[f.date==held]
        assert set(te.species)<=set(tr.species)
        w=weights(tr,equal_species)
        for model,cs in [("constant",None),("base",cols),("speed",cols+["log_early_speed"])]:
            if cs is None:
                B=np.ones((len(tr),1));Q=np.ones((len(te),1));sd=np.ones(0)
            else:B,Q,sd=design(tr,te,cs)
            pen=np.r_[0.,np.full(B.shape[1]-1,.1)]
            b=np.linalg.solve(B.T@(w[:,None]*B)+np.diag(pen),B.T@(w*tr.y))
            A=np.vstack([np.sqrt(w)[:,None]*B,np.diag(np.sqrt(pen))])
            c=np.r_[np.sqrt(w)*tr.y.to_numpy(),np.zeros(len(pen))]
            b2=np.linalg.lstsq(A,c,rcond=None)[0]
            audit["ridge_solution_error"]=max(audit["ridge_solution_error"],float(abs(b-b2).max()))
            pred=Q@b
            err=(te.y.to_numpy()-pred)**2
            ww=weights(te,equal_species)
            row={"scenario":tag,"held":held,"model":model,"n":len(te),"mse":float(ww@err),
                 "event_mse":float(err.mean()),"speed_beta_std":float(b[1+len(cs)-1]) if model=="speed" else None}
            if model=="speed":
                row["speed_beta_loglog"]=row["speed_beta_std"]/float(sd[len(cs)-1])
            rows.append(row);foldrows.append(row);audit["split_fits"]+=1
            rowpred.extend({"scenario":tag,"held":held,"model":model,"species":s,"trajectory":int(i),
                            "y":float(yy),"prediction":float(pp),"squared_error":float(ee)}
                           for s,i,yy,pp,ee in zip(te.species,te.trajectory,te.y,pred,err))
    a=pd.DataFrame(rows);p=a.pivot(index="held",columns="model",values="mse")
    return {"date_equal_mse":a.groupby("model").mse.mean().to_dict(),
            "event_equal_mse":{m:float(np.average(g.event_mse,weights=g.n)) for m,g in a.groupby("model")},
            "speed_wins":int((p.speed<p.base).sum()),"dates":len(p),
            "speed_beta_loglog":a.loc[a.model=="speed","speed_beta_loglog"].tolist(),
            "date_losses":p.to_dict("index")}
for n0,vmax,name in [(3,20,"primary"),(2,20,"early2"),(3,11,"speed11")]:
    f,c=build(n0,vmax)
    S={"attrition":c,"n":len(f),"dates":f.date.nunique(),"sites":f.site.nunique(),
       "species_counts":f.species.value_counts().to_dict(),"date_counts":f.date.value_counts().to_dict(),
       "future_time_median":float(f.future_time.median()),"early_speed_median":float(np.exp(f.log_early_speed).median()),
       "future_time_range":[float(f.future_time.min()),float(f.future_time.max())]}
    y=np.log(f.future_time)
    S["within_site_species"]=within(f,y)
    S["cross_date"]=cross(f,y,name)
    if name=="primary":
        S["equal_species_date"]=cross(f,y,"equal_species_date",True)
        S["omit_early_time"]=cross(f,y,"omit_early_time",omit_early_time=True)
        S["future_count"]=cross(f,np.log(f.future_n),"future_count")
        S["coarse_time"]=cross(f,np.log1p(f.coarse_future_s),"coarse_time")
        S["within_future_count"]=within(f,np.log(f.future_n))
        S["within_coarse_time"]=within(f,np.log1p(f.coarse_future_s))
        S["coarse_future_zero"]=int((f.coarse_future_s==0).sum())
        # Secondary within same fixed context: no independent species morphology.
        S["within_species_site_by_species"]={s:within(g,np.log(g.future_time)) for s,g in f.groupby("species")}
    R["scenarios"][name]=S
    print("MD4E2",name,json.dumps(S,allow_nan=False),flush=True)
P=pd.DataFrame(rowpred);F=pd.DataFrame(foldrows)
for (tag,h,m),q in P.groupby(["scenario","held","model"]):
    a=F[(F.scenario==tag)&(F.held==h)&(F.model==m)].iloc[0]
    err=(q.y-q.prediction)**2
    audit["prediction_replay_error"]=max(audit["prediction_replay_error"],float(abs(err-q.squared_error).max()),abs(float(err.mean())-a.event_mse))
assert audit["ridge_solution_error"]<1e-9 and audit["prediction_replay_error"]<1e-12
P.to_csv(out/"held_predictions.csv",index=False);F.to_csv(out/"fold_scores.csv",index=False)
R["status"]="OBSERVED_TRACK_PERSISTENCE_COMPLETE_MORPHOLOGY_AND_DETECTION_STOP";R["audit"]=audit
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4E2_COMPLETE",json.dumps(audit))
