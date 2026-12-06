"""MD4H2 independent source CT digit geometry vs physically measured wings; no performance proxy fit."""
import sys,io,zipfile,hashlib,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ctzip,phzip,castfile,out=map(Path,sys.argv[1:5]);out.mkdir(parents=True,exist_ok=True)
def sha(x):return hashlib.sha256(x).hexdigest()
def gitsha(x):return hashlib.sha1(f"blob {len(x)}\0".encode()+x).hexdigest()
assert sha(ctzip.read_bytes())=="65a79771c604491f18a251f7e6451ba0131c016bc57e354a9b67cc5984fff19f"
assert sha(phzip.read_bytes())=="fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09"
with zipfile.ZipFile(ctzip) as z:
    assert z.testzip() is None
    receipt=json.loads(z.read("receipt.json"))
    for f in receipt["files"]:
        b=z.read("source/"+f["name"])
        assert gitsha(b)==f["git_blob"] and sha(b)==f["sha256"]
    def read(n):return pd.read_csv(io.BytesIO(z.read("source/"+n)))
    ct=read("Bat_CT_process_list_Andrew_only_upload_copy.csv")
    eco=read("Bat_eco_metadata.csv")
    with np.load(io.BytesIO(z.read("handwing.npz"))) as a:
        hand=a["values"];names=a["names"]
    with np.load(io.BytesIO(z.read("radius.npz"))) as a:
        rad=a["values"];assert np.array_equal(a["names"],names)
assert hand.shape==(18,2,111) and rad.shape==(63,3,111)
assert np.isfinite(hand).all() and np.isfinite(rad).all()
d3=hand[11,1];d5=hand[17,1]
assert (d3>0).all() and (d5>0).all()
def length(a):
    return np.linalg.norm(a[:6].mean(0)-a[7:14].mean(0),axis=0)
def alt(a):
    return np.linalg.norm(a[0]-a[[12,13]].mean(0),axis=0)
radius=length(rad);ra=alt(rad)
assert (radius>0).all() and (ra>0).all()
# Rigid-coordinate transformation on each specimen independently.
theta=.731;M=np.array([[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1.]])
rr=np.einsum("ij,ljn->lin",M,rad)+np.array([13.,-7.,4.])[None,:,None]
audit={"radius_rotation_error":float(max(abs(length(rr)-radius).max(),abs(alt(rr)-ra).max())),
       "ridge_replay":0.,"prediction_replay":0.,"n_fits":0}
assert audit["radius_rotation_error"]<1e-8
A=pd.DataFrame({"species":names,"D3":d3,"D5":d5,"radius_proxy":radius,"radius_alt":ra})
ct["species"]=ct.Genus+"_"+ct.Species;eco["species_eco"]=eco.Genus+"_"+eco.Species
assert ct.Name.is_unique and eco.Name.is_unique and ct.species.is_unique
m=ct.merge(eco[["Name","species_eco","Family"]].rename(columns={"Family":"family_eco"}),on="Name",how="left",validate="one_to_one")
q=A.merge(m,on="species",how="inner",validate="one_to_one")
excluded=q.loc[q.species.ne(q.species_eco)|q.Family.ne(q.family_eco),["species","Name","species_eco","Family","family_eco"]]
q=q.loc[q.species.eq(q.species_eco)&q.Family.eq(q.family_eco)].copy()
assert len(q)==98
q["match"]=q.species.str.lower()
assert q.match.is_unique
q["adult"]=q.Lifestage.str.lower().eq("adult")
with zipfile.ZipFile(phzip) as z:
    assert z.testzip() is None
    b=z.read("primary_LSA_physical.csv")
    assert sha(b)=="99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"
    ph=pd.read_csv(io.BytesIO(b))
ph["match"]=ph["scientificName.iucn"].str.lower().str.replace(" ","_",regex=False)
assert len(ph)==280 and ph.match.is_unique
a=q.merge(ph,on="match",validate="one_to_one").sort_values("match").reset_index(drop=True)
assert len(a)==48 and a.Family.nunique()==14 and a.Genus.nunique()==40 and a.adult.sum()==44
for c in ["AR","WL_N_m2","mass_g_physical","D3","D5","radius_proxy","radius_alt"]:
    assert np.isfinite(a[c]).all() and (a[c]>0).all()
a["size"]=np.log(a.mass_g_physical);a["size_R"]=np.log(a.radius_proxy)
a["ratio"]=np.log(a.D3/a.D5)
a["D3_R"]=np.log(a.D3/a.radius_proxy);a["D5_R"]=np.log(a.D5/a.radius_proxy)
a["D3_Ralt"]=np.log(a.D3/a.radius_alt);a["D5_Ralt"]=np.log(a.D5/a.radius_alt)
# Separate admission census for measured speed. Do not fit unsupported endpoints.
sfile=Path(__file__).with_name("bullen2016_table3_transcription.csv")
assert sha(sfile.read_bytes())=="dea23e41c78f8a1853f8bac4cfd8f39afda95ec8bea1770deb23169f46088702"
v=pd.read_csv(sfile);assert len(v)==32 and v.species.nunique()==30
minok=v.vmin_individual_ms.str.fullmatch(r"[0-9.]+(?:;[0-9.]+)*",na=False)
modeok=v.vmode_literal.astype(str).str.fullmatch(r"[0-9.]+",na=False)
support={}
for label,roster in [("physical",set(ph.match)),("CT",set(q.match)),("both",set(a.match))]:
    support[label]={"all":sorted(set(v.species)&roster),"chamber_min":sorted(set(v.loc[minok,"species"])&roster),
                    "free_modal":sorted(set(v.loc[modeok,"species"])&roster)}
assert [len(support["physical"][k]) for k in ["all","chamber_min","free_modal"]]==[10,7,9]
# Independent cross-source digit comparisons on exact unflagged Castillo values.
b=castfile.read_bytes();assert gitsha(b)=="dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"
cast=pd.read_csv(io.BytesIO(b));assert len(cast)==97 and cast.species.is_unique
cast["match"]=cast.species.str.lower()
cc=q.merge(cast.loc[cast.flag=="ok",["match","n","FL","LD3","LD5"]],on="match",validate="one_to_one")
def concord(g):
    if len(g)<3:return {"n":len(g),"rho":None}
    x=np.log(g.D3/g.D5);y=np.log(g.LD3/g.LD5)
    return {"n":len(g),"rho":float(spearmanr(x,y).statistic),
            "median_signed_log_ratio_difference":float(np.median(x-y)),
            "median_abs_log_ratio_difference":float(np.median(abs(x-y))),
            "max_abs_log_ratio_difference":float(abs(x-y).max())}
R={"status":"START","protocol":"69f4554ef4a6952e8b1de0bb85557c67202ca2f4",
   "performance_gate":False,"matched_species":len(a),"families":a.Family.nunique(),"genera":a.Genus.nunique(),
   "ct_slots":len(A),"ct_admitted":len(q),"adults_matched":int(a.adult.sum()),
   "array_labels_without_exact_ct_metadata":sorted(set(A.species)-set(ct.species)),
   "ct_eco_exclusions":json.loads(excluded.to_json(orient="records")),
   "performance_support":support,"castillo_cross_source":{"all":concord(cc),"adults":concord(cc.loc[cc.adult])},
   "scenarios":{}}
foldrows=[];predrows=[]
def evaluate(d,scenario,eqtrain=False,altR=False,sizeR=False):
    size="size_R" if sizeR else "size"
    axes=["D3_Ralt","D5_Ralt"] if altR else ["D3_R","D5_R"]
    models={"B":[size],"T":[size,"ratio"],"D":[size,*axes]}
    rec={}
    for ykey in ["AR","WL_N_m2"]:
        yall=np.log(d[ykey].to_numpy(float));rr={}
        for key in ["Family","Genus"]:
            fr=[]
            for held in sorted(d[key].unique()):
                tr=d.loc[d[key]!=held];te=d.loc[d[key]==held]
                yy=np.log(tr[ykey].to_numpy(float));yt=np.log(te[ykey].to_numpy(float))
                w=np.ones(len(tr))
                if eqtrain:w=1/tr.groupby("Family").Family.transform("size").to_numpy(float)
                w/=w.sum()
                for model,cols in models.items():
                    X=tr[cols].to_numpy(float);Xt=te[cols].to_numpy(float)
                    mu=X.mean(0);sd=X.std(0);assert (sd>1e-10).all()
                    X=np.c_[np.ones(len(tr)),(X-mu)/sd];Xt=np.c_[np.ones(len(te)),(Xt-mu)/sd]
                    pen=np.r_[0.,np.full(len(cols),.1)]
                    beta=np.linalg.solve(X.T@(X*w[:,None])+np.diag(pen),X.T@(w*yy))
                    A=np.vstack([X*np.sqrt(w)[:,None],np.diag(np.sqrt(pen))]);Y=np.r_[yy*np.sqrt(w),np.zeros(len(pen))]
                    beta2=np.linalg.lstsq(A,Y,rcond=None)[0]
                    audit["ridge_replay"]=max(audit["ridge_replay"],float(abs(beta-beta2).max()))
                    p=Xt@beta;e=(yt-p)**2
                    row={"scenario":scenario,"endpoint":ykey,"split":key,"held":held,"model":model,"n":len(te),"mse":float(e.mean()),
                         "raw_coefficients":json.dumps(dict(zip(cols,(beta[1:]/sd).tolist())))}
                    fr.append(row);foldrows.append(row);audit["n_fits"]+=1
                    predrows.extend({"scenario":scenario,"endpoint":ykey,"split":key,"held":held,"model":model,"species":s,
                        "family":f,"observed":float(y),"prediction":float(v),"squared_error":float(err)}
                        for s,f,y,v,err in zip(te.match,te.Family,yt,p,e))
            f=pd.DataFrame(fr);p=f.pivot(index="held",columns="model",values="mse")
            mean=p.mean()
            rr[key]={"groups":len(p),"group_equal_mse":mean.to_dict(),
                "species_equal_mse":{m:float(np.average(g.mse,weights=g.n)) for m,g in f.groupby("model")},
                "contrasts":{m:{"gain_pct":float(100*(mean.B-mean[m])/mean.B),"wins":int((p[m]<p.B-1e-12).sum())} for m in ["T","D"]},
                "coefficients":{m:{k:[float(g.min()),float(g.max())] for k,g in pd.DataFrame([json.loads(x) for x in f.loc[f.model==m,"raw_coefficients"]]).items()} for m in models}}
        rec[ykey]=rr
    return {"n":len(d),"families":d.Family.nunique(),"genera":d.Genus.nunique(),"scores":rec}
for name,d,kw in [("all",a,{}),("adults",a.loc[a.adult],{}),("non_pteropodid",a.loc[a.Family!="Pteropodidae"],{}),
                  ("family_equal_train",a,{"eqtrain":True}),("radius_size",a,{"sizeR":True}),("alternative_radius",a,{"altR":True})]:
    R["scenarios"][name]=evaluate(d,name,**kw)
    print("MD4H2",name,json.dumps(R["scenarios"][name],allow_nan=False),flush=True)
def gate(endpoint):
    for sc in ["all","adults","non_pteropodid"]:
        for split in ["Family","Genus"]:
            v=R["scenarios"][sc]["scores"][endpoint][split]
            for c in v["contrasts"].values():
                if c["gain_pct"]<=0:return False
                if sc=="all" and split=="Family" and c["wins"]<=v["groups"]/2:return False
    return True
R["strong_geometry_gate"]={k:gate(k) for k in ["AR","WL_N_m2"]}
P=pd.DataFrame(predrows);F=pd.DataFrame(foldrows)
for keys,g in P.groupby(["scenario","endpoint","split","held","model"]):
    err=(g.observed-g.prediction)**2
    qf=F[(F.scenario==keys[0])&(F.endpoint==keys[1])&(F.split==keys[2])&(F.held==keys[3])&(F.model==keys[4])].iloc[0]
    assert len(g)==qf.n
    audit["prediction_replay"]=max(audit["prediction_replay"],float(abs(err-g.squared_error).max()),abs(float(err.mean())-qf.mse))
assert audit["prediction_replay"]<1e-12 and audit["ridge_replay"]<1e-9
R["status"]="GEOMETRY_BRIDGE_COMPLETE_PERFORMANCE_SUPPORT_STOP";R["audit"]=audit
a[["match","Family","Genus","adult","D3","D5","radius_proxy","radius_alt","AR","WL_N_m2","mass_g_physical"]].to_csv(out/"matched_geometry.csv",index=False)
cc[["match","Family","adult","D3","D5","LD3","LD5","n"]].to_csv(out/"cross_source_digits.csv",index=False)
P.to_csv(out/"held_predictions.csv",index=False);F.to_csv(out/"fold_scores.csv",index=False)
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4H2_COMPLETE",json.dumps({"gate":R["strong_geometry_gate"],"concordance":R["castillo_cross_source"],"audit":audit}),flush=True)
