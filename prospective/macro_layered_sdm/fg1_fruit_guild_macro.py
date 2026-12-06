"""FG1 frozen external diet guild macro contrast. No prior scores fitted."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(v,m):
    if not bool(v): raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
p=Path(__file__).with_name("stage_b58g_resource_geography.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b","pinned B58G loader")
prefix,sep,_=raw.decode().partition("\ndef run(");req(sep,"loader boundary")
ns={"__name__":"fg1_loader","__file__":str(p)};exec(compile(prefix,str(p),"exec"),ns)
D=ns["D"].copy();M=ns["M"];idx=ns["idx"];gen=ns["gen"];BASE=ns["BASE"];l2=ns["l2"]
G=ns["G"];geo={str(x["properties"]["LEVEL3_COD"]):x["properties"] for x in G["features"]}
# WGSRPD standard level-2 numeric codes have leading level-1 digits 7 (N America) and 8 (S America).
# Check continent code if provided; reject contradictory geometry metadata.
area0=sorted(D.area.value_counts().loc[lambda x:x>=5].index)
ar=[a for a in area0 if str(l2[a])[0] in ("7","8")]
for a in ar:
    q=geo[a]
    if "LEVEL1_COD" in q:req(str(q["LEVEL1_COD"])==str(l2[a])[0],"geographic code")
req(len(ar)>=24,"area support")
P=D[D.area.isin(ar)].copy();groups=np.array([l2[a] for a in ar],str)
data=(ROOT/"atlas.zip").read_bytes()
req(sha(data)=="61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1","atlas SHA")
with zipfile.ZipFile(io.BytesIO(data)) as z:
    req(z.testzip() is None,"atlas CRC")
    h=[n for n in z.namelist() if n.endswith("forest_foliage_profiles.csv.gz")];req(len(h)==1,"atlas member")
    prof=pd.read_csv(io.BytesIO(z.read(h[0])),compression="gzip").set_index("parent_id")
cols=[f"foliage_mass_{h}_{h+5}m" for h in range(0,80,5)]
req(len(prof)==3774 and prof.index.is_unique and set(P.parent_id)<=set(prof.index),"exact parent coverage")
P=P.join(prof[cols],on="parent_id",validate="one_to_one")
F=P[cols].to_numpy(float);height=P.RH98.to_numpy(float)
req(np.isfinite(F).all() and (F>=0).all() and np.allclose(F.sum(1),1,atol=1e-8,rtol=0),"foliage closure")
req(np.isfinite(height).all() and (height>0).all(),"RH98")
mid=np.arange(2.5,80,5)
for k,th in [("rel_half",height/2),("rel_third",height/3),("rel_twothirds",height*2/3),("abs10",np.full(len(P),10)),("abs20",np.full(len(P),20))]:
    P[k]=np.sum(F*(mid[None,:]>=th[:,None]),axis=1)
    req(P[k].between(0,1+1e-8).all(),"foliage share")
axes=["rel_half","rel_third","rel_twothirds","abs10","abs20"]
Z=P.groupby("area")[BASE+axes].mean().loc[ar]
C0=["platyrrhinus helleri","vampyriscus brocki","uroderma bilobatum","artibeus planirostris","artibeus lituratus","artibeus obscurus"]
U0=["rhinophylla pumilio","carollia castanea","sturnira tildae","carollia perspicillata"]
C=[s for s in C0 if s in idx];U=[s for s in U0 if s in idx]
def genus(s):return str(gen[idx[s]])
def support(s):return len(s)>=3 and len(set(map(genus,s)))>=2
allsp=C+U
Y=pd.DataFrame({s:[M[idx[s],P.loc[P.area==a,"parent_id"].to_numpy(int)].mean() for a in ar] for s in allsp},index=ar)
Y.to_csv(OUT/"species_area_mapped_fraction.csv")
Z.assign(level2=groups,parent_n=P.groupby("area").size().loc[ar]).to_csv(OUT/"area_predictors.csv")
ledger={"source":"Marques et al. 2012, DOI 10.3161/150811012X654862","canopy":C,"understory":U,"unmatched_canopy":sorted(set(C0)-set(C)),"unmatched_understory":sorted(set(U0)-set(U)),"genus":{s:genus(s) for s in allsp},"areas":len(ar),"parents":len(P),"level2_groups":sorted(set(groups)),"all_areas_before_realm_filter":len(area0),"area_labels":{a:str(geo[a].get("LEVEL3_NAM",a)) for a in ar}}
(OUT/"support.json").write_text(dump(ledger));print("FG1_SUPPORT",dump(ledger),flush=True)
def partial(E,x,y):
    # Train/input standardized, remove projection onto complete intercept/base span.
    S=np.std(E,axis=0);keep=S>1e-12
    A=np.c_[np.ones(len(E)),(E[:,keep]-E[:,keep].mean(0))/S[keep]]
    sx=x.std();rank=int(np.linalg.matrix_rank(A))
    if sx<=1e-12 or len(x)-rank<5:return None
    z=(x-x.mean())/sx
    q=z-A@np.linalg.lstsq(A,z,rcond=None)[0]
    d=float(q@q)
    if d<=1e-10:return None
    return float(q@y/d)
def ridge(a,y,q):
    mu=a.mean(0);sd=a.std(0);k=sd>1e-12
    A=np.c_[np.ones(len(a)),(a[:,k]-mu[k])/sd[k]];B=np.c_[np.ones(len(q)),(q[:,k]-mu[k])/sd[k]]
    reg=np.r_[0,np.full(k.sum(),.05)]
    beta=np.linalg.solve(A.T@A/len(a)+np.diag(reg),A.T@y/len(a))
    ref=np.linalg.lstsq(np.vstack([A/np.sqrt(len(a)),np.diag(np.sqrt(reg))]),np.r_[y/np.sqrt(len(a)),np.zeros(len(reg))],rcond=None)[0]
    req(np.allclose(beta,ref,rtol=0,atol=1e-8),"ridge replay")
    return B@beta
pred=[]
def score(tag,c,u,axis,mask):
    a=np.array(ar)[mask];g=groups[mask]
    ans={"canopy_species":len(c),"understory_species":len(u),"canopy_genera":len(set(map(genus,c))),"understory_genera":len(set(map(genus,u))),"areas":len(a),"groups":len(set(g))}
    if not(support(c) and support(u) and len(a)>=24 and len(set(g))>=4):return {**ans,"status":"SUPPORT_STOP"}
    yy=Y.loc[a,c].mean(1).to_numpy();uu=Y.loc[a,u].mean(1).to_numpy();y=yy-uu
    E=Z.loc[a,BASE].to_numpy(float);x=Z.loc[a,axis].to_numpy(float);X=np.c_[E,x]
    bc=partial(E,x,yy);bu=partial(E,x,uu);b=partial(E,x,y)
    if bc is not None and bu is not None:req(abs(b-(bc-bu))<1e-9,"linear contrast closure")
    f=[]
    for k in sorted(set(g)):
        te=g==k;tr=~te
        if te.sum()<3 or tr.sum()<15 or len(set(g[tr]))<3:continue
        p0=ridge(E[tr],y[tr],E[te]);p1=ridge(X[tr],y[tr],X[te])
        e0=float(np.mean((y[te]-p0)**2));e1=float(np.mean((y[te]-p1)**2))
        f.append({"level2":k,"n":int(te.sum()),"mse_CF":e0,"mse_CF_U":e1,"gain":e0-e1,"train_slope":partial(E[tr],x[tr],y[tr])})
        for j,i in enumerate(np.flatnonzero(te)):pred.append({"arm":tag,"axis":axis,"area":a[i],"fold":k,"observed":y[i],"CF":p0[j],"CF_U":p1[j]})
    n=sum(t["n"] for t in f)
    if len(f)<4 or n<.8*len(a):return {**ans,"status":"CV_SUPPORT_STOP","folds":f,"held_areas":n,"slope":b,"canopy_slope":bc,"understory_slope":bu}
    gains=np.array([t["gain"] for t in f]);e0=np.mean([t["mse_CF"] for t in f]);e1=np.mean([t["mse_CF_U"] for t in f]);loo=np.array([(gains.sum()-v)/(len(gains)-1) for v in gains])
    return {**ans,"status":"COMPUTED","slope":b,"canopy_slope":bc,"understory_slope":bu,"canopy_mean":float(yy.mean()),"understory_mean":float(uu.mean()),"held_areas":n,"mse_CF":e0,"mse_CF_U":e1,"relative_gain":float((e0-e1)/e0) if e0>0 else None,"positive_folds":int((gains>0).sum()),"positive_train_slopes":sum(t["train_slope"] is not None and t["train_slope"]>0 for t in f),"loo_min":float(loo.min()),"screen":bool((gains>0).sum()*3>=2*len(gains) and loo.min()>0),"folds":f}
mask=np.ones(len(ar),bool)
arms={a:score(a,C,U,a,mask) for a in axes}
for g in sorted(set(map(genus,allsp))):arms["omit_genus_"+g]=score("omit_genus_"+g,[s for s in C if genus(s)!=g],[s for s in U if genus(s)!=g],"rel_half",mask)
for s in allsp:arms["omit_species_"+s]=score("omit_species_"+s,[v for v in C if v!=s],[v for v in U if v!=s],"rel_half",mask)
brazil=groups=="84"
if brazil.any():
    # WGSRPD level-2 84 = Brazil. Retain geography metadata for verification.
    arms["omit_brazil"]=score("omit_brazil",C,U,"rel_half",~brazil)
else:arms["omit_brazil"]={"status":"NO_BRAZIL_GROUP"}
pd.DataFrame(pred).to_csv(OUT/"held_predictions.csv",index=False)
out={"stage":"FG1","support":ledger,"arms":arms,"limits":"Exploratory macro association of geographically sourced diet guild labels with mapped horizontal range fractions, not abundance or actual foraging height. Relative foliage is not fruit density. Guild is confounded with genus. No p-values or independent evolutionary replication."}
(OUT/"result.json").write_text(dump(out))
print("FG1_RESULT",dump({k:{a:b for a,b in v.items() if a!="folds"} for k,v in arms.items()}),flush=True)
