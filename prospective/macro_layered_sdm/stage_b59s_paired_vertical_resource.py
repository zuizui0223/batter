"""B59S paired plot vertical prey contrast and acoustic allocation transfer.
No feeding height or causal claim. Whole plot/stand-signature holdouts.
"""
import hashlib,io,json,zipfile,sys
from pathlib import Path
import pandas as pd,numpy as np
from scipy.special import expit
from scipy.optimize import minimize
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def emit(k,x):print(k,dump(x),flush=True)
def readz(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC");out={}
        for n in ns:
            h=[a for a in z.namelist() if a.endswith(n)];req(len(h)==1,n);out[n]=z.read(h[0])
        return out
A=readz("source.zip","30dd2367c09a44df8f5cc4b70d583b479f3e6bcc6384e8937598f036a7d0f197",["mmc1.xlsx","mmc2.xlsx"])
S=readz("schema.zip","09eba28eaaa62d14d062eb86131dc35356de0a70381957fe4e5054f368d0bbff",["schema.json"])
req(sha(A["mmc1.xlsx"])=="7220410f012954b82ae12d33a06d0a6ff70abb66aaa7e17a5aaaf874242f9259","insects source")
req(sha(A["mmc2.xlsx"])=="adcfc18635b5f7d804dad496f3f5108f642a86ba4aaec6d90a932c724148531d","bats source")
def tab(n):
    d=pd.read_excel(io.BytesIO(A[n]),sheet_name="Data");return d[d.Plot.astype(str).str.fullmatch(r"Plot \d+")].copy()
I=tab("mmc1.xlsx");B=tab("mmc2.xlsx")
req(len(I)==40 and len(B)==80 and I.Plot.nunique()==20 and set(I.Plot)==set(B.Plot),"source census")
req(set(I.Stratum)==set(B.Stratum)=={"ground","canopy"} and not I.duplicated(["Plot","Stratum"]).any() and not B.duplicated(["Plot","Stratum","Night"]).any(),"keys")
req((I.groupby("Plot").size()==2).all() and (B.groupby(["Plot","Stratum"]).size()==2).all() and set(B.Night)=={1,2},"paired nominal effort")
req((I.n_traps==1).all() and np.allclose(I["Clear_canopy_%"]+I["Canopy_cover_%"],100,atol=.02),"trap and canopy closure")
tax=list(I.columns[6:I.columns.get_loc("Total_individuals")])
labs=list(B.columns[3:B.columns.get_loc("Total_bat_passes")])
req(len(tax)==23 and len(labs)==17,"literal taxa")
for d,cc,total,want in [(I,tax,"Total_individuals",1123),(B,labs,"Total_bat_passes",1301)]:
    d[cc+[total]]=d[cc+[total]].apply(pd.to_numeric,errors="raise")
    x=d[cc+[total]].to_numpy(float);req(np.isfinite(x).all() and (x>=0).all() and np.equal(x,np.floor(x)).all(),"counts")
    req(np.array_equal(d[cc].sum(1),d[total]) and d[total].sum()==want,"count closure "+total)
moth=["Agrotis ipsilon","Alcis bastelbergi","Amata phegea","Arctornis l-nigrum","Biston betularia","Lymantria monacha","Crambus pascuella","Tuta absoluta","Eilema caniola","Orgyia antiqua","Catocala ilia","Eudonia lacustrata","Tineola bisselliella"]
fly=["Scathophaga stercoraria","Brevicornu foliatum","Pseudolynchia canariensis","Cylindromyia rufipes"]
amb="Pscoparia basistrigalis"
req(set(moth+fly+[amb])<=set(tax),"exact order columns")
I["moth"]=I[moth].sum(1);I["fly"]=I[fly].sum(1);I["moth_sens"]=I.moth+I[amb]
pd.DataFrame([{"literal_name":k,"order_analysis":"Lepidoptera" if k in moth else "Diptera" if k in fly else "unresolved_moth_sensitivity" if k==amb else "other"} for k in tax]).to_csv(OUT/"prey_mapping.csv",index=False)
st=["Mean_basal_area_m2_ha","Mean_DBH_cm","Mean_tree_height_m"]
req((B.groupby("Plot")[st].nunique()==1).all().all(),"stand attributes")
req((B.groupby(["Plot","Night"]).Temp_min.nunique()==1).all(),"same plot night station temperature")
G=I[I.Stratum=="ground"].set_index("Plot").sort_index();U=I[I.Stratum=="canopy"].set_index("Plot").loc[G.index]
bc=B.groupby(["Plot","Stratum"])[labs+["Total_bat_passes"]].sum()
bg=bc.xs("ground",level="Stratum").loc[G.index];bu=bc.xs("canopy",level="Stratum").loc[G.index]
P=B.groupby("Plot")[st+["Temp_min"]].mean().loc[G.index]
P["group"]=["|".join(format(x,".12g") for x in a) for a in P[st].to_numpy()]
P["open_mean"]=(G["Clear_canopy_%"]+U["Clear_canopy_%"])/2;P["open_diff"]=U["Clear_canopy_%"]-G["Clear_canopy_%"]
P["catch_total"]=np.log1p(G.Total_individuals+U.Total_individuals)
P["catch_ratio"]=np.log((U.Total_individuals+.5)/(G.Total_individuals+.5))
P["zero_ground"]=(G.Total_individuals==0).astype(float);P["zero_canopy"]=(U.Total_individuals==0).astype(float)
P["composition"]=np.log((U.moth+.5)/(U.fly+.5))-np.log((G.moth+.5)/(G.fly+.5))
P["composition_sens"]=np.log((U.moth_sens+.5)/(U.fly+.5))-np.log((G.moth_sens+.5)/(G.fly+.5))
P["plot"]=P.index;P=P.reset_index(drop=True)
counts=pd.DataFrame({"label":labs,"ground":bg[labs].sum().to_numpy(),"canopy":bu[labs].sum().to_numpy(),"positive_plots":((bg[labs]+bu[labs])>0).sum().to_numpy()})
counts["total"]=counts.ground+counts.canopy;counts["primary"]= (counts.positive_plots>=8)&(counts.total>=20);counts["relaxed"]=(counts.positive_plots>=4)&(counts.total>=10)
src={"plots":len(P),"stand_signature_groups":int(P.group.nunique()),"group_sizes":P.group.value_counts().to_dict(),
     "insects":int(I.Total_individuals.sum()),"bat_passes":int(B.Total_bat_passes.sum()),"literal_labels":len(labs),
     "recorder_height_column_present":"Recorder_height_m" in B.columns,"ambiguous_prey_count":int(I[amb].sum()),
     "zero_ground":int(P.zero_ground.sum()),"zero_canopy":int(P.zero_canopy.sum()),
     "layer_counts":{k:{"ground":int(G[k].sum()),"canopy":int(U[k].sum())} for k in ["Total_individuals","moth","moth_sens","fly"]},
     "bat_label_support":counts.to_dict("records")}
emit("B59S_SOURCE",src)
P.to_csv(OUT/"plot_environment_prey_contrasts.csv",index=False);counts.to_csv(OUT/"acoustic_label_support.csv",index=False)
# Response rows: plot×taxon or one total, only observed positive pair totals.
rows=[]
for i,plot in enumerate(P["plot"]):
    for lab in labs+["TOTAL"]:
        k="Total_bat_passes" if lab=="TOTAL" else lab
        a=int(bg.loc[plot,k]);b=int(bu.loc[plot,k])
        if a+b:rows.append({"plot_index":i,"plot":plot,"group":P.group.iloc[i],"label":lab,"ground":a,"canopy":b,"total":a+b,"y":b/(a+b)})
D=pd.DataFrame(rows);D.to_csv(OUT/"conditional_acoustic_rows.csv",index=False)
# All original fixed roster, train support and test identities recorded before fit.
arms={}
for roster in ["total","primary","relaxed"]:
    L=["TOTAL"] if roster=="total" else counts.loc[counts[roster],"label"].tolist()
    q=D[D.label.isin(L)].reset_index(drop=True)
    for mode in ["group","plot"]:
        fold=[]
        for g,t in q.groupby(mode):
            tr=q[q[mode]!=g];te=t.copy()
            eligible_labels=tr.groupby("label")["plot"].nunique()
            te=te[te.label.isin(eligible_labels[eligible_labels>=5].index)]
            ok=tr["plot"].nunique()>=12 and tr.group.nunique()>=5 and len(te)>0
            fold.append({"held":g,"train":tr.index.tolist(),"test":te.index.tolist(),"admitted":bool(ok)})
        test=[i for f in fold if f["admitted"] for i in f["test"]];s=q.loc[test]
        coverage=len(s)/len(q) if len(q) else 0
        support={"roster":roster,"mode":mode,"labels":L,"input_rows":len(q),"test_rows":len(s),"test_plots":s["plot"].nunique(),"test_groups":s.group.nunique(),"test_labels":s.label.nunique(),"coverage":coverage,
                 "admitted":bool(coverage>=.8 and s["plot"].nunique()>=15 and s.group.nunique()>=6 and (roster=="total" or s.label.nunique()>=3))}
        arms[roster+"_"+mode]=(q,fold,support)
save(OUT/"support_plan.json",{k:{**v[2],"folds":v[1]} for k,v in arms.items()})
emit("B59S_SUPPORT",{k:v[2] for k,v in arms.items()})
def weights(q):
    n=q["plot"].nunique();return np.array([1/(n*k) for k in q.groupby("plot").label.transform("size")])
def make_design(q,tr,model,ambiguous=False):
    base=q[["plot_index"]].copy()
    env=P.iloc[q.plot_index.to_numpy(int)].reset_index(drop=True)
    names=sorted(set(q.label));label=np.column_stack([q.label.eq(v) for v in names]).astype(float)
    w=weights(q.iloc[tr]);x=np.ones((len(q),1));terms=["intercept"]
    if len(names)>1:x=np.column_stack([x,label]);terms+=["label:"+v for v in names]
    features=[]
    if model!="E0":features=["open_mean","open_diff"]+st+["Temp_min"]
    if model in ["T","C","I"]:features+=["catch_total","catch_ratio","zero_ground","zero_canopy"]
    if model in ["C","I"]:features+=["composition_sens" if ambiguous else "composition"]
    if features:
        X=env[features].to_numpy(float);mean=w@X[tr];sd=np.sqrt(w@((X[tr]-mean)**2));valid=sd>1e-12
        xx=(X[:,valid]-mean[valid])/sd[valid];fn=[k for k,v in zip(features,valid) if v]
        if model=="I":
            for k in ["catch_ratio","composition_sens" if ambiguous else "composition"]:
                if k in fn and "open_mean" in fn:
                    xx=np.c_[xx,xx[:,fn.index(k)]*xx[:,fn.index("open_mean")]];fn.append(k+"*open_mean")
        x=np.c_[x,xx];terms+=fn
        if len(names)>1:
            for j,v in enumerate(names):
                x=np.c_[x,xx*label[:,j,None]];terms+=[v+":"+k for k in fn]
    # Do not estimate all-zero train columns; intercept kept.
    good=np.any(abs(x[tr])>1e-12,axis=0);return x[:,good],[k for k,v in zip(terms,good) if v]
def fit(q,tr,te,model,ambiguous=False):
    X,terms=make_design(q,tr,model,ambiguous);a=X[tr];y=q.y.to_numpy(float)[tr];w=weights(q.iloc[tr]);req(abs(w.sum()-1)<1e-12,"weights")
    pen=np.r_[0.,np.full(a.shape[1]-1,.1)]
    def loss(b):
        z=a@b;return float(w@(np.logaddexp(0,z)-y*z)+.5*(pen*b)@b),a.T@(w*(expit(z)-y))+pen*b
    p=np.zeros(a.shape[1]);m=np.clip(w@y,1e-6,1-1e-6);p[0]=np.log(m/(1-m))
    sol=minimize(loss,p,jac=True,method="L-BFGS-B",options={"maxiter":1000,"gtol":1e-9,"ftol":1e-13})
    grad=float(np.max(abs(loss(sol.x)[1])));req(grad<1e-5,"fit gradient")
    z=X[te]@sol.x;yy=q.y.to_numpy(float)[te];return expit(z),np.logaddexp(0,z)-yy*z,dict(zip(terms,sol.x)),grad
models=["E0","E","T","C","I"];comps=[("structure","E0","E"),("quantity","E","T"),("composition","T","C"),("interaction","C","I")]
def summary(q,mode):
    def avg(d):return d.groupby("plot")[models].mean().mean()
    ls=avg(q);out={"loss":ls.to_dict(),"comparisons":{}}
    for n,a,b in comps:
        g=q.assign(gain=q[a]-q[b]).groupby(["group","plot"]).gain.mean()
        pg=g;gg=g.groupby(level=0).mean();gain=float(ls[a]-ls[b])
        om=[float(avg(q[q.group!=k])[a]-avg(q[q.group!=k])[b]) for k in q.group.unique()]
        out["comparisons"][n]={"gain":gain,"percent_gain":100*gain/float(ls[a]),"positive_plots":int((pg>0).sum()),"plots":len(pg),"positive_groups":int((gg>0).sum()),"groups":len(gg),"omit_group_range":[min(om),max(om)],"screen_pass":bool(gain>0 and (pg>0).sum()>=2*len(pg)/3 and (gg>0).sum()>=2*len(gg)/3 and min(om)>0)}
    out["label_loss"]=q.groupby("label")[models].mean().to_dict("index")
    return out
pred=[];coefs=[];result={"stage":"B59S","height_calibrated":False,"source":src,"arms":{},"support":{k:v[2] for k,v in arms.items()}};gr=[]
for name,(q,fs,su) in arms.items():
    for sens in [False,True] if su["roster"]=="primary" else [False]:
        arm=name+("_moth_order_sensitivity" if sens else "")
        if not su["admitted"]:
            result["arms"][arm]={"status":"SUPPORT_STOP","support":su};continue
        pp=[]
        for f in fs:
            if not f["admitted"]:continue
            tr=np.array(f["train"],int);te=np.array(f["test"],int)
            req(not set(q.iloc[tr]["plot"])&set(q.iloc[te]["plot"]),"whole plot exclusion")
            if su["mode"]=="group":req(not set(q.iloc[tr].group)&set(q.iloc[te].group),"whole group exclusion")
            z={}
            for m in models:
                z[m]=fit(q,tr,te,m,sens);gr.append(z[m][3])
                for k,v in z[m][2].items():coefs.append({"arm":arm,"held":f["held"],"model":m,"term":k,"coef":float(v),"gradient":z[m][3]})
            for j,i in enumerate(te):
                r=q.iloc[i];pp.append({"arm":arm,"held":f["held"],"plot":r["plot"],"group":r.group,"label":r.label,"y":float(r.y),"ground":int(r.ground),"canopy":int(r.canopy),**{k:float(z[k][1][j]) for k in models},**{k+"_pred":float(z[k][0][j]) for k in models}})
        p=pd.DataFrame(pp);req(len(p)==su["test_rows"] and not p.duplicated(["plot","label"]).any(),"held row replay")
        ans={"status":"COMPUTED","support":su,**summary(p,su["mode"])}
        result["arms"][arm]=ans;pred+=pp;emit("B59S_ARM",{"arm":arm,**ans})
# Descriptive within-plot relative acoustic proportions and observed prey differences.
desc=[]
for lab,q in D.groupby("label"):
    r=P.iloc[q.plot_index.to_numpy(int)]
    def cor(x,y):
        return float(np.corrcoef(x,y)[0,1]) if len(x)>=3 and np.std(x)>1e-12 and np.std(y)>1e-12 else None
    desc.append({"label":lab,"plots":len(q),"canopy_share_equal_plots":float(q.y.mean()),"canopy_share_pooled_counts":float(q.canopy.sum()/q.total.sum()),
                 "r_catch_ratio":cor(q.y,r.catch_ratio),"r_moth_fly_contrast":cor(q.y,r.composition),"r_open_diff":cor(q.y,r.open_diff)})
result["descriptive"]=desc;emit("B59S_DESCRIPTIVE",desc)
df=pd.DataFrame(pred);df.to_csv(OUT/"held_predictions.csv",index=False);pd.DataFrame(coefs).to_csv(OUT/"fold_coefficients.csv",index=False)
for arm,q in df.groupby("arm"):
    for m in models:
        pr=q[m+"_pred"].to_numpy(float);y=q.y.to_numpy(float);req(np.allclose(q[m],-(y*np.log(pr)+(1-y)*np.log1p(-pr)),atol=1e-10),"independent CE replay")
result["audit"]={"predictions":len(df),"max_gradient":max(gr) if gr else None,"loss_replay":"PASS"}
result["limits"]="Single old-growth beech forest campaign, plot and stand-signature groups not independent landscapes. No actual detector heights in table, no duration per row or feeding events. Insect traps and bat acoustic labels are observed indices."
save(OUT/"result.json",result);emit("B59S_AUDIT",result["audit"]);print("B59S_DONE",flush=True)
