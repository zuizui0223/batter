"""V3B paired height allocation; source-local held-night, route, and site prediction."""
import hashlib,io,json,re
from pathlib import Path
import numpy as np,pandas as pd,requests
from scipy.optimize import minimize
from scipy.special import expit,logit
OUT=Path("layered_v3b");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"0be58b2f70462a4a38b2e53d9f16b8805fff637f","doi":"10.48441/41201.3385.2","scope":"conditional recorded-file allocation, not actual altitude or occupancy"}
BASE="https://reposit.haw-hamburg.de/bitstream/20.500.12738/19247.2/"
FILES={"table":("3/bat_activity_transects_EN.txt","b81b2dc89702947d9fed502f55855bef646bc3afd1ca09b7f0ead587a766aa3a"),"code":("4/analysis.R","83686d7062d747caed3085f8f78137540f523cf2138a18a283021b7181dab231")}
KEY=["process_id","survey_night","transect_replicate","study_site","multicopter","habitat"]
SPLITS=["night","route","site"]
MODELS=["N","G","D","H","DH"]
def ck(x,m):
    if not x:raise ValueError(m)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V3B_STAGE",R["status"],flush=True)
def fetch():
    ans={};R["sources"]={}
    for name,(path,pin) in FILES.items():
        rr=requests.get(BASE+path,timeout=(15,60));rr.raise_for_status();b=rr.content
        ck(hashlib.sha256(b).hexdigest()==pin,"source hash "+name);ans[name]=b
        R["sources"][name]={"bytes":len(b),"sha256":pin}
    return ans
def prepare(data):
    code=data["code"].decode("utf-8-sig")
    # Verify source's documented group/activity aggregation semantics before scoring.
    relevant=[i+1 for i,line in enumerate(code.splitlines()) if re.search(r"echolocation_group|bat_activity|recording_height|summari[sz]e|aggregate|group_by",line)]
    ck(all(s in code for s in ["echolocation_group","bat_activity","recording_height"]),"author code variable semantics")
    R["author_code_audit"]={"lines":len(code.splitlines()),"aggregation_related_lines":relevant}
    d=pd.read_csv(io.BytesIO(data["table"]),sep="\t",encoding="utf-8-sig",dtype=str,keep_default_na=False)
    ck(len(d)==2436 and set(d)==set(KEY+["recording_height","species","echolocation_group","bat_activity"]),"source table")
    ck((d.apply(lambda x:x.str.strip().ne("")).all()).all(),"nonempty fields")
    d["bat_activity"]=pd.to_numeric(d.bat_activity,errors="raise");n=d.bat_activity.to_numpy()
    ck(np.isfinite(n).all() and (n>=0).all() and np.all(n==np.floor(n)),"counts")
    ck(set(d.recording_height)=={"ground","104m"} and d.species.nunique()==14 and d.echolocation_group.nunique()==3,"height/label roster")
    ck(not d.duplicated(KEY+["recording_height","species"]).any(),"paired survey key uniqueness")
    ck(len(d[KEY].drop_duplicates())==87 and d.survey_night.nunique()==18 and d.study_site.nunique()==2 and d.multicopter.nunique()==2,"survey roster")
    ck((d.groupby(KEY+["recording_height"]).species.nunique()==14).all(),"complete paired labels")
    ck((d.groupby(KEY).recording_height.nunique()==2).all() and (d.groupby("species").echolocation_group.nunique()==1).all(),"paired heights and invariant groups")
    surveys=d[KEY].drop_duplicates()
    ck(surveys.habitat.value_counts().to_dict()=={"forest":24,"meadow":27,"waterbody":36},"published habitat counts")
    ck(sorted(surveys.multicopter.value_counts().tolist())==[43,44] and len(surveys[["study_site","habitat"]].drop_duplicates())==6,"published design counts")
    totals={k:int(v) for k,v in d.groupby("recording_height").bat_activity.sum().items()}
    R["reconciliation"]={"rows":len(d),"surveys":len(surveys),"nights":d.survey_night.nunique(),"sites":d.study_site.nunique(),"routes":6,"totals":totals,"group_labels":sorted(d.echolocation_group.unique()),"label_group_crosswalk":d[["species","echolocation_group"]].drop_duplicates().sort_values("species").to_dict("records")}
    save()
    ck(totals=={"ground":12921,"104m":1628},"published activity total mismatch")
    g=d.groupby(KEY+["echolocation_group","recording_height"],as_index=False).bat_activity.sum()
    t=g.pivot(index=KEY+["echolocation_group"],columns="recording_height",values="bat_activity").reset_index()
    ck(len(t)==261 and not t[["ground","104m"]].isna().any().any(),"group-pair roster")
    t["total"]=t.ground+t["104m"];t["night"]=t.survey_night
    # Hash identifiers for internal use; never export study names/dates.
    t["site"]=t.study_site.map(lambda s:hashlib.sha256(s.encode()).hexdigest())
    t["route"]=t.apply(lambda r:hashlib.sha256((r.study_site+"|"+r.habitat).encode()).hexdigest(),axis=1)
    t["night"]=t.night.map(lambda s:hashlib.sha256(s.encode()).hexdigest())
    t["y"]=np.divide(t["104m"],t.total,out=np.zeros(len(t),float),where=t.total>0)
    R["group_support"]={}
    for group,s in t.groupby("echolocation_group"):
        R["group_support"][group]={"paired_surveys":len(s),"positive_total":int((s.total>0).sum()),"zero_total":int((s.total==0).sum()),"ground":int(s.ground.sum()),"high":int(s["104m"].sum()),"by_habitat":{k:{"surveys":len(v),"positive_total":int((v.total>0).sum()),"ground":int(v.ground.sum()),"high":int(v["104m"].sum())} for k,v in s.groupby("habitat")}}
    return t
def wt(d):
    ns=d.site.nunique()
    nnight=d.groupby("site").night.transform("nunique").to_numpy()
    nrow=d.groupby(["site","night"]).site.transform("size").to_numpy()
    w=1/(ns*nnight*nrow);ck(abs(w.sum()-1)<1e-12,"hierarchical weights");return w
def Xmat(d,drone,habitat):
    D=np.column_stack([d.multicopter.eq(k).to_numpy(float) for k in drone[1:]])
    H=np.column_stack([d.habitat.eq(k).to_numpy(float) for k in habitat[1:]])
    one=np.ones((len(d),1))
    return {"G":one,"D":np.column_stack([one,D]),"H":np.column_stack([one,H]),"DH":np.column_stack([one,D,H])}
def fit(X,y,w,xt):
    pen=np.r_[.001,np.full(X.shape[1]-1,.1)]
    def obj(b):
        u=X@b;return float(w@(np.logaddexp(0,u)-y*u)+.5*(pen*b*b).sum())
    def jac(b):return X.T@(w*(expit(X@b)-y))+pen*b
    init=np.r_[logit(np.clip(w@y,1e-5,1-1e-5)),np.zeros(X.shape[1]-1)]
    r=minimize(obj,init,jac=jac,method="BFGS",options={"gtol":1e-10,"maxiter":500})
    grad=float(np.max(abs(jac(r.x))));ck(np.isfinite(r.x).all() and grad<1e-7,"ridge gradient")
    return np.clip(expit(xt@r.x),1e-12,1-1e-12),grad
def score(y,p):return y*np.log(p)+(1-y)*np.log1p(-p)
def folds(d,split):
    vals=sorted(d[split].unique());ans=[];omit=[]
    w=wt(d);use=np.zeros(len(d),bool)
    for k in vals:
        te=d[split].eq(k).to_numpy();tr=~te
        train=d.loc[tr]
        gate=len(train)>=10 and train.night.nunique()>=5 and train.multicopter.nunique()==2 and train.habitat.nunique()==3
        if gate:ans.append((k,tr,te));use|=te
        else:omit.append({"fold":vals.index(k),"train_surveys":len(train),"train_nights":train.night.nunique(),"train_drone_levels":train.multicopter.nunique(),"train_habitats":train.habitat.nunique()})
    cov=float(w[use].sum())
    return ans,{"folds":len(vals),"admitted_folds":len(ans),"coverage":cov,"omitted":omit,"pass":bool(cov>=.8-1e-12)}
def boot(table,gain,seed):
    w=table.weight.to_numpy();x=table[gain].to_numpy()
    rng=np.random.default_rng(seed);n=len(table)
    draw=rng.multinomial(n,np.full(n,1/n),size=1999)
    return np.quantile((draw@x)/(draw@w),[.025,.975]).tolist()
def evaluate(d,group,split,cases,drone,habitat):
    y=d.y.to_numpy();X=Xmat(d,drone,habitat);pred=np.full((len(d),5),np.nan);grads=[]
    for k,tr,te in cases:
        ck(not set(d.loc[tr,split])&set(d.loc[te,split]),"holdout disjoint")
        pred[te,0]=.5;w=wt(d.loc[tr])
        for i,name in enumerate(MODELS[1:],1):
            pred[te,i],grad=fit(X[name][tr],y[tr],w,X[name][te]);grads.append(grad)
    mask=np.isfinite(pred).all(1);dd=d.loc[mask].copy();w=wt(dd);p=pred[mask];loss=score(y[mask,None],p)
    ck(np.isfinite(loss).all(),"finite scores")
    vals=sorted(dd[split].unique());records=[]
    for k in vals:
        m=dd[split].eq(k).to_numpy()
        row=dict(group=group,split=split,fold=vals.index(k),weight=float(w[m].sum()),surveys=int(m.sum()))
        row.update({name:float(w[m]@loss[m,i]) for i,name in enumerate(MODELS)})
        row["DH_D"]=row["DH"]-row["D"];records.append(row)
    tab=pd.DataFrame(records);sc={name:float(w@loss[:,i]) for i,name in enumerate(MODELS)}
    ck(max(abs(tab[k].sum()-sc[k]) for k in MODELS)<1e-12 and abs(tab.weight.sum()-1)<1e-12,"score identity")
    gains={"DH_D":sc["DH"]-sc["D"],"DH_G":sc["DH"]-sc["G"],"D_G":sc["D"]-sc["G"],"H_G":sc["H"]-sc["G"],"G_N":sc["G"]-sc["N"]}
    interval=boot(tab,"DH_D",20261202) if split!="site" else None
    foldgain=(tab.DH_D/tab.weight).tolist()
    byhab={}
    for hab in habitat:
        m=dd.habitat.eq(hab).to_numpy()
        if m.any():
            ww=w[m]/w[m].sum();byhab[hab]={"surveys":int(m.sum()),"observed":float(ww@y[mask][m]),**{k:float(ww@p[m,i]) for i,k in enumerate(MODELS)}}
    return {"scores":sc,"gains":gains,"DH_D_interval":interval,"fold_DH_D":foldgain,"positive_folds":sum(x>0 for x in foldgain),"by_habitat":byhab,"max_gradient":max(grads),"scored_surveys":len(dd)},records
def toy():
    d=pd.DataFrame({"site":["a","a","a","b"],"night":["1","1","2","3"],"multicopter":["x","y","x","y"],"habitat":["f","m","w","f"]})
    w=wt(d);ck(np.allclose(w,[.125,.125,.25,.5]),"weight toy")
    X=np.ones((4,1));p,_=fit(X,np.full(4,.5),w,X);ck(np.max(abs(p-.5))<1e-8,"neutral toy")
def main():
    toy();R["status"]="SOURCE";save();data=fetch()
    R["status"]="PAIR_REPLAY";save();t=prepare(data)
    R["status"]="SUPPORT";save();results={};records=[]
    drone=sorted(t.multicopter.unique());habitat=sorted(t.habitat.unique());R["model_levels"]={"drone":drone,"habitat":habitat}
    for group,s in t.groupby("echolocation_group"):
        d=s[s.total>0].reset_index(drop=True);res={"support":{},"splits":{}}
        for split in SPLITS:
            cases,info=folds(d,split);res["support"][split]=info
            if info["pass"]:
                res["splits"][split],out=evaluate(d,group,split,cases,drone,habitat);records.extend(out)
        m=res["splits"];res["habitat_screen"]=bool(len(m)==3 and all(x["gains"]["DH_D"]>0 and x["gains"]["DH_G"]>0 for x in m.values()) and all(m[k]["DH_D_interval"][0]>0 for k in ["night","route"]) and len(m["site"]["fold_DH_D"])==2 and min(m["site"]["fold_DH_D"])>0)
        results[group]=res;R["results"]=results;save()
    R["macro_group_equal_means"]={split:{k:float(np.mean([a["splits"][split]["gains"][k] for a in results.values()])) for k in ["DH_D","DH_G","D_G","H_G","G_N"]} for split in SPLITS if all(split in a["splits"] for a in results.values())}
    R["habitat_promoted_groups"]=[k for k,a in results.items() if a["habitat_screen"]]
    if records:pd.DataFrame(records).to_csv(OUT/"held_fold_scores.csv",index=False)
    R["status"]="COMPLETE" if records else "SUPPORT_STOP";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,ValueError) else None);save();raise
