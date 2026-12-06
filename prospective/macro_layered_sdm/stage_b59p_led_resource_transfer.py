"""B59P independent LED source: observed prey quantity/composition and acoustic response.
Frozen model and support; not an aquatic subsidy replication or a fitted height model.
"""
import io,json,hashlib,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp,xlogy
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(ok,m):
    if not bool(ok):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def emit(k,v):print(k,json.dumps(v,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def save(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def load(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");a={}
        for n in ns:
            h=[x for x in z.namelist() if x.endswith(n)];req(len(h)==1,n);a[n]=z.read(h[0])
    return a
A=load("b59n.zip","a9595bf173fb8f14ccf05e8de77e9bad9dfd4997e083536efa0ced0bdf129589",["LED_42689083_Bats and insects under ALAN.xlsx","LED_metadata.json"])
S=load("b59o.zip","5e228c016d2cfa42706a1d57d4ff4e5074e66ad638df97250032c0dd8174e002",["schema.json"])
b=A["LED_42689083_Bats and insects under ALAN.xlsx"];req(sha(b)=="b5b37b3ebbf6d446c4eb3644413c4d917db360cc28a1df85472178da36a9ebfd","workbook")
meta=json.loads(A["LED_metadata.json"]);f=[x for x in meta["files"] if x["id"]==42689083];req(len(f)==1 and hashlib.md5(b).hexdigest()==(f[0].get("computed_md5") or f[0].get("supplied_md5")),"source MD5")
def sheet(n):
    d=pd.read_excel(io.BytesIO(b),sheet_name=n,dtype=str).fillna("");d.columns=d.columns.str.strip()
    return d[d.Site.str.strip().ne("")].copy()
I=sheet("Insects_Order").rename(columns={"Time":"Time period"});B=sheet("Bat activity_Species")
keys=["Survey_Date","Site","Treatment","Time period"]
orders="Coleoptera Lepidoptera Hymenoptera Diptera Hemiptera Blattodea Neuroptera Psocoptera".split()
labels="Cgould Cmorio Mormlp MormspII Mschocean Scotorepens Nyctophilus Taust VregLF Vdarl Vvult".split()
req(len(I)==len(B)==96 and not I.duplicated(keys).any() and not B.duplicated(keys).any(),"exact keys")
req(set(map(tuple,I[keys].values))==set(map(tuple,B[keys].values)),"paired data identity")
D=I.merge(B,on=keys,validate="one_to_one").sort_values(keys).reset_index(drop=True)
D["date"]=pd.to_datetime(D.Survey_Date,format="%d.%m.%y").dt.strftime("%Y-%m-%d")
D["site"]=D.Site;D["treatment"]=D.Treatment;D["phase"]=D["Time period"]
req(D.site.nunique()==4 and D.date.nunique()==6 and set(D.treatment)=={"A","C","CW","FW"} and set(D.phase)=={"Before","During"},"source design")
req((D.groupby(["site","date"]).size()==4).all() and (D.groupby(["site","treatment","phase"]).size()==3).all(),"balanced 4x4x6")
req(np.array_equal(D.phase.eq("During"),D.date.ge("2021-03-30")),"date phase identity")
num=orders+labels+["Abundance","Activity_unk included","Activity (No. passes)","Unknown","Feeding buzzes","Feeding activity"]
for k in num:D[k]=pd.to_numeric(D[k],errors="raise")
req(np.isfinite(D[num]).all().all() and (D[num]>=0).all().all(),"finite nonnegative")
req(np.equal(D[num[:-1]],np.floor(D[num[:-1]])).all().all(),"integer counts")
req(np.array_equal(D[orders].sum(1),D.Abundance),"insect total closure")
req(np.array_equal(D[labels].sum(1),D["Activity (No. passes)"]),"known call closure")
req(np.array_equal(D.Unknown+D["Activity (No. passes)"],D["Activity_unk included"]),"all call closure")
req(np.allclose(D["Feeding activity"],D["Feeding buzzes"]/D["Activity (No. passes)"],atol=1e-12),"source buzz denominator")
D["total"]=D["Activity_unk included"];D["known"]=D["Activity (No. passes)"];D["buzz"]=D["Feeding buzzes"]
req(D.Abundance.sum()==375 and D.total.sum()==12442 and D.known.sum()==7330 and D.buzz.sum()==218,"published totals")
# Family table is not keyed to individual survey night. Audit phase totals only.
F=sheet("Insects_Family").rename(columns={"Time":"Time period"});F["Treatment"]=F.Treatment.replace({"Amber":"A","Con":"C"})
fcols=["Site","Treatment","Time period"];F.Abundance=pd.to_numeric(F.Abundance,errors="raise")
g=F.groupby(fcols).Abundance.sum();h=D.groupby(fcols).Abundance.sum();req(set(g.index)==set(h.index),"family phase keys")
familydiff=(g-h).rename("family_minus_order").reset_index()
familydiff.to_csv(OUT/"family_phase_audit.csv",index=False)
# The individual buzz sheet has one extra total record. Do not silently repair.
Z=sheet("Feeding buzzes by species");Z["site"]=Z.Site.replace({"100Acres":"100 Acres","LTUWS":"LTWS","Gresswell":"Greswell"})
Z["treatment"]=Z.Treat.replace({"Am":"A"});Z["phase"]=Z["Time period"];Z["date"]=pd.to_datetime(Z.Date,format="%Y%m%d").dt.strftime("%Y-%m-%d")
Z.Buzz=pd.to_numeric(Z.Buzz,errors="raise");req(len(Z)==219 and Z.Buzz.sum()==219,"individual buzz census")
kk=["site","date","treatment","phase"];z=Z.groupby(kk).Buzz.sum();d=D.set_index(kk).buzz;req(set(z.index)<=set(d.index),"buzz key aliases")
diff=z.reindex(d.index,fill_value=0)-d;req(diff.sum()==1,"buzz discrepancy")
diff.rename("individual_minus_aggregate").reset_index().to_csv(OUT/"buzz_count_audit.csv",index=False)
src={"events":len(D),"sites":D.site.nunique(),"dates":D.date.nunique(),"positive_insect_catches":int((D.Abundance>0).sum()),"insects":int(D.Abundance.sum()),"total_passes":int(D.total.sum()),"known_passes":int(D.known.sum()),"unknown_passes":int(D.Unknown.sum()),"known_labels":labels,"aggregate_buzzes":int(D.buzz.sum()),"individual_buzzes":int(Z.Buzz.sum()),"buzz_mismatch_rows":int((diff!=0).sum()),"family_phase_discrepancy_rows":int((familydiff.family_minus_order!=0).sum())}
emit("B59P_SOURCE",src);D.to_csv(OUT/"paired_original_nights.csv",index=False)
# Source-independent response endpoints, no taxon selection by association.
Y={"total":D.total.to_numpy(float),"known":D.known.to_numpy(float),"buzz":D.buzz.to_numpy(float),"buzz_per_known":D.buzz.to_numpy(float),"buzz_per_all":D.buzz.to_numpy(float),"label_composition":D[labels].to_numpy(float)/D.known.to_numpy(float)[:,None]}
offsets={"buzz_per_known":np.log(D.known.to_numpy(float)),"buzz_per_all":np.log(D.total.to_numpy(float))}
def wgt(ix):
    q=D.iloc[ix];out=np.zeros(len(ix))
    for s,a in q.reset_index(drop=True).groupby("site"):
        for g,t in a.groupby("date"):out[t.index]=1/(q.site.nunique()*a.date.nunique()*len(t))
    req(abs(out.sum()-1)<1e-12,"weights");return out
def support(ix):
    d=D.iloc[ix];return {"rows":len(ix),"sites":d.site.nunique(),"dates":d.date.nunique()}
def folds(ix,mode):
    a=D.iloc[ix];out=[]
    if mode=="crossed":g=sorted(set(zip(a.site,a.date)))
    elif mode=="site":g=[(x,None) for x in sorted(set(a.site))]
    else:g=[(None,x) for x in sorted(set(a.date))]
    for s,d in g:
        te=np.ones(len(a),bool);tr=np.ones(len(a),bool)
        if s is not None:te&=a.site.to_numpy()==s;tr&=a.site.to_numpy()!=s
        if d is not None:te&=a.date.to_numpy()==d;tr&=a.date.to_numpy()!=d
        ti,ri=ix[te],ix[tr];r=support(ri);t=support(ti)
        req(not set(ti)&set(ri),"leakage")
        ok=r["rows"]>=36 and r["sites"]>=3 and r["dates"]>=4 and len(ti)>=2
        out.append({"site":s,"date":d,"train":ri,"test":ti,"eligible":bool(ok)})
    return out
arms={}
for subset in ["all","positive_catch"]:
    ix=np.arange(len(D)) if subset=="all" else np.flatnonzero(D.Abundance.to_numpy()>0)
    for mode in ["crossed","site","date"]:
        fs=folds(ix,mode);good=[f for f in fs if f["eligible"]]
        te=np.concatenate([f["test"] for f in good]) if good else np.array([],int)
        su=support(te);cov=len(te)/len(ix)
        ok=cov>=.8 and ((len(good)>=16 and su["sites"]==4 and su["dates"]>=5) if mode=="crossed" else (len(good)==4 if mode=="site" else len(good)>=5))
        arms[subset+"_"+mode]={"subset":subset,"mode":mode,"input":len(ix),"support":su,"coverage":cov,"admitted":bool(ok),"folds":fs}
plan={k:{**{x:y for x,y in v.items() if x!="folds"},"folds":[{**f,"train":f["train"].tolist(),"test":f["test"].tolist()} for f in v["folds"]]} for k,v in arms.items()}
save(OUT/"support_plan.json",plan);emit("B59P_SUPPORT",{k:{x:y for x,y in v.items() if x!="folds"} for k,v in arms.items()})
# Fixed treatment/phase model, including interactions. No treatment causality assumption.
t=np.column_stack([D.treatment.eq(k).to_numpy(float) for k in ["A","CW","FW"]]);on=D.phase.eq("During").to_numpy(float)
E=np.column_stack([np.ones(len(D)),t,on,t*on[:,None]])
logN=np.log1p(D.Abundance.to_numpy(float));positive=D.Abundance.to_numpy()>0
P=np.divide(D[orders].to_numpy(float),D.Abundance.to_numpy(float)[:,None],out=np.zeros((len(D),len(orders))),where=positive[:,None]);P=np.sqrt(P)
def design(tr,te,model):
    x=E.copy();w=wgt(tr)
    if model!="E":
        mu=w@logN[tr];sd=np.sqrt(w@((logN[tr]-mu)**2));x=np.c_[x,(logN-mu)/max(sd,1e-12),(~positive).astype(float)]
    if model=="C":
        pp=positive[tr];req(pp.any(),"positive training catch")
        mean=np.average(P[tr][pp],axis=0,weights=w[pp]);q=np.where(positive[:,None],P-mean,0.);x=np.c_[x,q]
    return x[tr],x[te]
def fit(tr,te,response,model):
    X,Z=design(tr,te,model);w=wgt(tr);y=Y[response][tr];yt=Y[response][te];m=X.shape[1]
    if response=="label_composition":
        c=len(labels);pen=np.full((m,c),.05);pen[0]=.01
        def fun(x):
            b=x.reshape(m,c);u=X@b;lp=u-logsumexp(u,axis=1,keepdims=True);p=np.exp(lp)
            return float(-np.sum(w[:,None]*y*lp)+.5*np.sum(pen*b*b)),(X.T@(w[:,None]*(p-y))+pen*b).ravel()
        sol=minimize(fun,np.zeros(m*c),jac=True,method="L-BFGS-B",options={"maxiter":1000,"gtol":1e-9,"ftol":1e-14})
        v=Z@sol.x.reshape(m,c);lp=v-logsumexp(v,axis=1,keepdims=True);pr=np.exp(lp);err=-(yt*lp).sum(1)
        req(np.allclose(pr.sum(1),1,atol=1e-12),"multinomial closure")
        component=-yt*lp
    else:
        off=offsets.get(response,np.zeros(len(D)));pen=np.r_[0.,np.full(m-1,.05)]
        scl=max(1.,float(w@y));p0=np.zeros(m);p0[0]=np.log(max(w@y,1e-8)/(w@np.exp(off[tr])))
        def fun(x):
            q=X@x+off[tr];mu=np.exp(np.clip(q,-50,50))
            return float(w@(mu-y*q)/scl+.5*(pen*x)@x),X.T@(w*(mu-y)/scl)+pen*x
        sol=minimize(fun,p0,jac=True,method="L-BFGS-B",options={"maxiter":1000,"gtol":1e-9,"ftol":1e-13,"maxls":50})
        eta=Z@sol.x+off[te];req(np.max(abs(eta))<50,"extreme extrapolation");pr=np.exp(eta)
        err=2*(xlogy(yt,yt/pr)-yt+pr);component=None
    grad=float(np.max(abs(fun(sol.x)[1])));req(grad<1e-5 and np.isfinite(err).all() and (err>=-1e-9).all(),"optimizer/loss")
    return pr,err,component,grad
# Equal site->date->plots at held aggregate. Dates are common across sites.
def summarize(P,mode):
    def avg(x,cols):
        if mode=="crossed":return x.groupby(["site","date"])[cols].mean().groupby(level=0).mean().mean()
        if mode=="site":return x.groupby(["site","date"])[cols].mean().groupby(level=0).mean().mean()
        return x.groupby(["date","site"])[cols].mean().groupby(level=0).mean().mean()
    losses=avg(P,["E","T","C"]);res={"loss":losses.to_dict()}
    for name,a,b in [("quantity","E","T"),("composition","T","C")]:
        q=P.assign(gain=P[a]-P[b]);gain=float(losses[a]-losses[b])
        fo=q.groupby("fold").gain.mean();ss=q.groupby(["site","date"]).gain.mean().groupby(level=0).mean()
        dd=q.groupby(["date","site"]).gain.mean().groupby(level=0).mean()
        omit={}
        for k in ["site","date"]:
            v=[]
            for z in q[k].unique():
                f=q[q[k]!=z];a0=avg(f,[a,b]);v.append(float(a0[a]-a0[b]))
            omit[k]=[min(v),max(v)]
        passed=gain>0 and (fo>0).sum()>=2*len(fo)/3 and (ss>0).sum()>=3 and (dd>0).sum()>=4 and all(x[0]>0 for x in omit.values())
        res[name]={"gain":gain,"percent_gain":100*gain/float(losses[a]) if losses[a]>1e-14 else None,
            "positive_folds":int((fo>0).sum()),"folds":len(fo),"positive_sites":int((ss>0).sum()),"positive_dates":int((dd>0).sum()),
            "by_site":ss.to_dict(),"by_date":dd.to_dict(),"omit_ranges":omit,"screen_pass":bool(passed)}
    return res
res={"stage":"B59P independent LED campaign","source":src,"support":{k:{x:y for x,y in v.items() if x!="folds"} for k,v in arms.items()},"results":{}}
predrows=[];grads=[];labelrows=[]
for tag,a in arms.items():
    if not a["admitted"]:
        res["results"][tag]={"status":"SUPPORT_STOP"};continue
    res["results"][tag]={}
    for response in Y:
        pp=[]
        for j,f in enumerate(a["folds"]):
            if not f["eligible"]:continue
            tr,te=f["train"],f["test"]
            req(Y[response][tr].sum()>0,"positive response train")
            pred={k:fit(tr,te,response,k) for k in ["E","T","C"]}
            grads.extend(p[3] for p in pred.values())
            for z,i in enumerate(te):
                row={"arm":tag,"response":response,"fold":j,"row":int(i),"site":D.site.iloc[i],"date":D.date.iloc[i],"treatment":D.treatment.iloc[i],
                     **{k:float(p[1][z]) for k,p in pred.items()}}
                pp.append(row);predrows.append({**row,"observed":Y[response][i].tolist(),**{k+"_prediction":p[0][z].tolist() for k,p in pred.items()}})
                if response=="label_composition":
                    for u,k in enumerate(labels):labelrows.append({"arm":tag,"fold":j,"row":int(i),"label":k,"site":row["site"],"date":row["date"],**{m:float(p[2][z,u]) for m,p in pred.items()}})
        q=pd.DataFrame(pp);req(len(q)==a["support"]["rows"] and q.row.is_unique,"held support replay")
        ans=summarize(q,a["mode"]);ans["rows"]=len(q);res["results"][tag][response]=ans
        emit("B59P_SCORE",{"arm":tag,"response":response,**ans})
    save(OUT/"result.json",res)
# Arithmetic experimental contrasts, no significance or causal mediation.
cols=["Abundance","total","known","buzz","Feeding activity"]
q=D.groupby(["site","treatment","phase"])[cols].mean()
rows=[]
for s in sorted(set(D.site)):
    for t0 in ["A","CW","FW"]:
        v=q.loc[s,t0,"During"]-q.loc[s,t0,"Before"]
        ctrl=q.loc[s,"C","During"]-q.loc[s,"C","Before"]
        rows.append({"site":s,"treatment":t0,**{"change_"+k:float(v[k]) for k in cols},**{"control_adjusted_"+k:float(v[k]-ctrl[k]) for k in cols}})
did=pd.DataFrame(rows);did.to_csv(OUT/"control_adjusted_descriptive_contrasts.csv",index=False)
res["phase_means"]=q.reset_index().groupby(["treatment","phase"])[cols].mean().reset_index().to_dict("records")
res["control_adjusted_means"]=did.groupby("treatment").mean(numeric_only=True).reset_index().to_dict("records")
emit("B59P_PHASE",res["phase_means"]);emit("B59P_DID",res["control_adjusted_means"])
PRED=pd.DataFrame(predrows);PRED.to_csv(OUT/"held_predictions.csv.gz",index=False,compression={"method":"gzip","mtime":0})
lab=pd.DataFrame(labelrows);lab.to_csv(OUT/"label_CE_components.csv.gz",index=False,compression={"method":"gzip","mtime":0})
for (arm,resp),x in PRED.groupby(["arm","response"]):
    s=summarize(x,arms[arm]["mode"]);orig=res["results"][arm][resp]
    req(all(abs(s["loss"][k]-orig["loss"][k])<1e-12 for k in ["E","T","C"]),"saved score replay")
res["audit"]={"predictions":len(PRED),"max_gradient":max(grads),"score_replays":PRED.groupby(["arm","response"]).ngroups}
res["limits"]="Four sites, six nights, eight order catch counts, 11 acoustic labels. No actual abundance, consumed prey, causality, height, or universal replication."
save(OUT/"result.json",res);emit("B59P_AUDIT",res["audit"]);print("B59P_DONE",flush=True)
