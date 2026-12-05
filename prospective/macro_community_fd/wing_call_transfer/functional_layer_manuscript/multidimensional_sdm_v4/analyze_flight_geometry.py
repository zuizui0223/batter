"""MD4F early path geometry and later recorded acoustic track persistence."""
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
R={"status":"START","protocol":"3c939fad9f30d07a904e23e2c6e8f132d756cf8a","source_sha256":sha(raw),
   "source_rows":len(d),"source_trajectories":G.ngroups,"source_site_nights":d.id_site.nunique(),"source_dates":d.date.nunique(),
   "paper_source_count_difference":[73,2],"morphology_gate":False,"detection_calibration_gate":False,"scenarios":{}}
audit={"ridge_solution_error":0.,"prediction_replay_error":0.,"tick_reconstruction_error_s":0.,"split_fits":0,"geometry_angle_error":0.,"geometry_rotation_error":0.,"old_replay_prediction_error":0.,"old_replay_loss_error":0.,"old_replay_rows":0}
def build(n0,vmax):
    records=[];counts={"all":0,"minimum_positions":0,"recoverable":0,"clock_consistent":0,"early_speed":0,"exact_six":0,"finite_covariates":0,"geometry_defined":0}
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
        if r<=0:continue
        u=delta[:n0]/dist[:n0,None]
        dot=np.clip(np.sum(u[:-1]*u[1:],axis=1),-1,1)
        turn=float(np.arccos(dot).mean())
        independent=float(np.arctan2(np.linalg.norm(np.cross(u[:-1],u[1:]),axis=1),dot).mean())
        straight=float(net/dist[:n0].sum())
        outward=float(np.dot(u[-1],a[n0]/r))
        vertical=float(u[-1,2])
        audit["geometry_angle_error"]=max(audit["geometry_angle_error"],abs(turn-independent))
        # Independent rigid-coordinate change; vertical axis follows the rotation.
        th=.73;ph=.41
        M=np.array([[np.cos(th),-np.sin(th),0],[np.sin(th),np.cos(th),0],[0,0,1]])@np.array([[1,0,0],[0,np.cos(ph),-np.sin(ph)],[0,np.sin(ph),np.cos(ph)]])
        ar=a[:n0+1]@M.T;dr=np.diff(ar,axis=0);ds=np.linalg.norm(dr,axis=1);ur=dr/ds[:,None]
        tr=float(np.arccos(np.clip(np.sum(ur[:-1]*ur[1:],axis=1),-1,1)).mean())
        sr=float(np.linalg.norm(ar[-1]-ar[0])/ds.sum())
        ort=float(ur[-1]@ar[-1]/np.linalg.norm(ar[-1]))
        vr=float(ur[-1]@(M@np.array([0,0,1.])))
        # At nearly parallel segments arccos may differ by ~1e-8 radians.
        audit["geometry_rotation_error"]=max(audit["geometry_rotation_error"],abs(tr-turn),abs(sr-straight),abs(ort-outward),abs(vr-vertical))
        assert 0<straight<=1+1e-10 and -1-1e-10<=outward<=1+1e-10
        counts["geometry_defined"]+=1
        records.append({"straightness":straight,"turn":turn,"outward":outward,"vertical":vertical,"trajectory":int(tid),"site":g.id_site.iloc[0],"date":g.date.iloc[0],"species":s,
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

shape=["straightness","turn"]
heading=["outward","vertical"]
base=["treatment","log_early_time","radius","z","radial_change","log_precision"]
speed=["log_early_speed"]
models={"C":None,"B":base,"S":base+speed,"T":base+shape,"D":base+heading,"G":base+shape+heading,"J":base+shape+heading+speed}
foldrows=[];rowpred=[]
def design(tr,te,cols):
    a=tr[cols].to_numpy(float);b=te[cols].to_numpy(float)
    a=np.column_stack([a,*[tr.species.eq(s).to_numpy(float) for s in species[1:]]])
    b=np.column_stack([b,*[te.species.eq(s).to_numpy(float) for s in species[1:]]])
    mu=a.mean(0);sd=a.std(0);zero=sd<1e-10;sd[zero]=1
    a=(a-mu)/sd;b=(b-mu)/sd;a[:,zero]=0;b[:,zero]=0
    return np.c_[np.ones(len(a)),a],np.c_[np.ones(len(b)),b],sd
def within(f,y,feature):
    a=f.copy();a["y"]=y
    a=a.loc[a.groupby(["site","species"]).y.transform("size")>=3].copy()
    a["x"]=a[feature]-a.groupby(["site","species"])[feature].transform("mean")
    a["y"]=a.y-a.groupby(["site","species"]).y.transform("mean")
    w=1/a.groupby(["site","species"]).y.transform("size")
    def slope(g):
        xx=g.x;yy=g.y;ww=w.loc[g.index];den=float((ww*xx*xx).sum())
        return float((ww*xx*yy).sum()/den) if den>1e-14 else None
    return {"n":len(a),"groups":a.groupby(["site","species"]).ngroups,"slope":slope(a),
            "per_date":{k:slope(g) for k,g in a.groupby("date")},
            "delete_date":{k:slope(a.loc[a.date!=k]) for k in sorted(a.date.unique())}}
def cross(f,y,tag,equal_species=False):
    f=f.copy();f["y"]=y
    rows=[]
    for held in sorted(f.date.unique()):
        tr=f.loc[f.date!=held];te=f.loc[f.date==held]
        assert set(te.species)<=set(tr.species)
        w=weights(tr,equal_species)
        for model,cs in models.items():
            if cs is None:
                B=np.ones((len(tr),1));Q=np.ones((len(te),1));sd=np.ones(0)
            else:B,Q,sd=design(tr,te,cs)
            pen=np.r_[0.,np.full(B.shape[1]-1,.1)]
            b=np.linalg.solve(B.T@(w[:,None]*B)+np.diag(pen),B.T@(w*tr.y))
            A=np.vstack([np.sqrt(w)[:,None]*B,np.diag(np.sqrt(pen))])
            c=np.r_[np.sqrt(w)*tr.y.to_numpy(),np.zeros(len(pen))]
            b2=np.linalg.lstsq(A,c,rcond=None)[0]
            audit["ridge_solution_error"]=max(audit["ridge_solution_error"],float(abs(b-b2).max()))
            pred=Q@b;err=(te.y.to_numpy()-pred)**2;ww=weights(te,equal_species)
            coeff={k:float(b[i+1]/sd[i]) for i,k in enumerate(cs or [])}
            row={"scenario":tag,"held":held,"model":model,"n":len(te),"mse":float(ww@err),
                 "event_mse":float(err.mean()),"coefficients":json.dumps(coeff,sort_keys=True)}
            rows.append(row);foldrows.append(row);audit["split_fits"]+=1
            rowpred.extend({"scenario":tag,"held":held,"model":model,"species":s,"trajectory":int(i),
                "y":float(yy),"prediction":float(pp),"squared_error":float(ee),"weight":float(wt)}
                for s,i,yy,pp,ee,wt in zip(te.species,te.trajectory,te.y,pred,err,ww))
    a=pd.DataFrame(rows);p=a.pivot(index="held",columns="model",values="mse");means=p.mean()
    contrasts={}
    for new,old in [("G","B"),("J","S"),("T","B"),("D","B"),("J","G"),("S","B")]:
        contrasts[new+"-"+old]={"gain_percent":float(100*(means[old]-means[new])/means[old]),
            "wins":int((p[new]<p[old]-1e-12).sum()),
            "per_date_delta":{k:float(v) for k,v in (p[old]-p[new]).items()}}
    return {"date_equal_mse":means.to_dict(),"event_equal_mse":{m:float(np.average(g.event_mse,weights=g.n)) for m,g in a.groupby("model")},
        "contrasts":contrasts,"dates":len(p),"date_losses":p.to_dict("index"),
        "coefficient_ranges":{m:{k:[float(v.min()),float(v.max())] for k,v in pd.DataFrame([json.loads(x) for x in g.coefficients]).items()} for m,g in a.groupby("model") if m!="C"}}
for n0,vmax,name in [(3,20,"primary"),(2,20,"early2"),(3,11,"speed11")]:
    f,c=build(n0,vmax)
    expected={"primary":543,"early2":706,"speed11":427}
    assert len(f)==expected[name] and c["finite_covariates"]==c["geometry_defined"],(name,c,len(f))
    S={"n":len(f),"attrition":c,"dates":f.date.nunique(),"sites":f.site.nunique(),
        "geometry_quantiles":{k:np.quantile(f[k],[0,.1,.5,.9,1]).tolist() for k in shape+heading},
        "species_counts":f.species.value_counts().to_dict()}
    y=np.log(f.future_time)
    S["within_site_species"]={k:within(f,y,k) for k in shape+heading}
    S["cross_date"]=cross(f,y,name)
    if name=="primary":
        S["equal_species_date"]=cross(f,y,"equal_species_date",True)
        S["future_count"]=cross(f,np.log(f.future_n),"future_count")
        S["coarse_time"]=cross(f,np.log1p(f.coarse_future_s),"coarse_time")
    R["scenarios"][name]=S
    print("MD4F",name,json.dumps(S,allow_nan=False),flush=True)
P=pd.DataFrame(rowpred);F=pd.DataFrame(foldrows)
for (tag,h,m),q in P.groupby(["scenario","held","model"]):
    a=F[(F.scenario==tag)&(F.held==h)&(F.model==m)].iloc[0]
    err=(q.y-q.prediction)**2
    audit["prediction_replay_error"]=max(audit["prediction_replay_error"],float(abs(err-q.squared_error).max()),abs(float(err.mean())-a.event_mse),abs(float(err@q.weight)-a.mse))
# Strict same-cohort replay of the previous corrected output, including all six overlapping scenarios.
oldzip=Path(sys.argv[3])
assert sha(oldzip.read_bytes())=="8b1c0e95c1bd07ff9697d401c4125fa8612f258b3e502eef9c6c608644ac60e1"
with zipfile.ZipFile(oldzip) as z:
    assert z.testzip() is None
    op=pd.read_csv(io.BytesIO(z.read("held_predictions.csv")));of=pd.read_csv(io.BytesIO(z.read("fold_scores.csv")))
mapping={"C":"constant","B":"base","S":"speed"}
p=P.loc[P.model.isin(mapping)].copy();p.model=p.model.map(mapping)
keys=["scenario","held","model","species","trajectory"]
o=op.loc[op.scenario.isin(p.scenario.unique())].copy()
merge=p.merge(o,on=keys,suffixes=("_new","_old"),validate="one_to_one")
assert len(merge)==len(p)==len(o)
audit["old_replay_rows"]=len(merge)
audit["old_replay_prediction_error"]=float(abs(merge.prediction_new-merge.prediction_old).max())
assert abs(merge.y_new-merge.y_old).max()<1e-11
f=F.loc[F.model.isin(mapping)].copy();f.model=f.model.map(mapping)
o=of.loc[of.scenario.isin(f.scenario.unique())]
j=f.merge(o,on=["scenario","held","model"],suffixes=("_new","_old"),validate="one_to_one")
assert len(j)==len(f)==len(o)
audit["old_replay_loss_error"]=float(abs(j.mse_new-j.mse_old).max())
assert audit["old_replay_prediction_error"]<1e-9 and audit["old_replay_loss_error"]<1e-9
assert audit["ridge_solution_error"]<1e-9 and audit["prediction_replay_error"]<1e-12
assert audit["geometry_angle_error"]<1e-7 and audit["geometry_rotation_error"]<1e-7
p=R["scenarios"]["primary"];primary=p["cross_date"]["contrasts"]
sens=[R["scenarios"]["early2"]["cross_date"],R["scenarios"]["speed11"]["cross_date"],p["equal_species_date"]]
gate=all(primary[k]["gain_percent"]>0 and primary[k]["wins"]>=5 for k in ("G-B","J-S"))
gate=gate and all(v["contrasts"][k]["gain_percent"]>0 for v in sens for k in ("G-B","J-S"))
P.to_csv(out/"held_predictions.csv",index=False);F.to_csv(out/"fold_scores.csv",index=False)
R["status"]="GEOMETRY_DIAGNOSTIC_COMPLETE";R["strong_geometry_transfer_gate"]=bool(gate);R["audit"]=audit
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4F_COMPLETE",json.dumps({"gate":gate,"audit":audit},allow_nan=False))
