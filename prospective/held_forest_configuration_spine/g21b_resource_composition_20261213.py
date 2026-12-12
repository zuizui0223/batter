"""G21b: fixed conditional recorded bat composition models; no vertical or causal inference."""
import sys,hashlib,zipfile,sqlite3,json,math
from pathlib import Path
import requests,numpy as np,pandas as pd
from scipy.linalg import helmert
from scipy.special import logsumexp
from scipy.optimize import minimize

OUT=Path(sys.argv[2]);OUT.mkdir(parents=True,exist_ok=True)
URL="https://www.sciencebase.gov/catalog/file/get/62eafa71d34eacf53971d30b?f=__disk__62%2Ffd%2F03%2F62fd03b914f9b6dc2e04295182812b893ebff861"
MD5="5772384f5da4f8244acd5b28f0d43881"
resp=requests.get(URL,timeout=(10,60));resp.raise_for_status();raw=resp.content
assert len(raw)==372982 and hashlib.md5(raw).hexdigest()==MD5
(OUT/"Bat_Activity_Insect_Abundance_Data.csv").write_bytes(raw)
df=pd.read_csv(OUT/"Bat_Activity_Insect_Abundance_Data.csv")
assert len(df)==1428 and df.BarcodeID.is_unique
checks=0
max_identity=0.
max_gradient=0.
fit_count=0
def eq(a,b,tol=1e-8):
    global checks,max_identity
    a,b=np.asarray(a),np.asarray(b)
    assert a.shape==b.shape
    e=float(np.max(np.abs(a-b))) if a.size else 0.
    checks+=a.size;max_identity=max(max_identity,e)
    assert e<tol,(e,tol)
df["year"]=pd.to_datetime(df.Date,format="%m/%d/%Y").dt.year
assert set(df.year)=={2017,2018,2019,2020}
countcols=list(df.columns[df.columns.get_loc("ANPA"):df.columns.get_loc("TotalCalls")])
C=df[countcols].to_numpy(float)
assert np.isfinite(C).all() and (C>=0).all() and np.all(C==np.floor(C))
count_diff=df.TotalCalls.to_numpy()-C.sum(1)
prey=["AquaDipCR","AquaTriCR","AquaOtherCR","TerrMothCR","TerrOtherCR"]
p=df[prey].to_numpy(float);total=p.sum(axis=1);reported=df.TotalPreyRate.to_numpy(float)
assert np.isfinite(p).all() and (p>=0).all() and np.isfinite(reported).all() and (reported>=0).all()
# Source rounds rates; preserve discrepancies and use component sum for proportions.
# For k components and one published total rounded to 0.01, the maximum
# absolute discrepancy is (k+1)*0.005, plus floating-point tolerance.
# All affected columns must be at most two decimal places before accepting.
for name in prey+["TotalPreyRate","AquaticPreyRate","TerrestrialPreyRate"]:
    v=df[name].to_numpy(float)
    assert np.allclose(v*100,np.round(v*100),rtol=0,atol=1e-7),name
eq(total,reported,tol=.0300001)
eq(p[:,:3].sum(axis=1),df.AquaticPreyRate.to_numpy(),tol=.0200001)
eq(p[:,3:].sum(axis=1),df.TerrestrialPreyRate.to_numpy(),tol=.0150001)
shares=np.divide(p,total[:,None],out=np.zeros_like(p),where=total[:,None]>0)
eq(shares.sum(axis=1),(total>0).astype(float))
df["small_myotis"]=df.MYCA+df.MYYU;df["canyon_bat"]=df.LABL+df.PAHE
broad=["small_myotis","canyon_bat","EPFU","EUPE","LACI","LANO","MYCI","TABR"]
exact={"EPFU":"eptesicus_fuscus","EUPE":"eumops_perotis","LACI":"lasiurus_cinereus",
       "LANO":"lasionycteris_noctivagans","MYCI":"myotis_cilolabrum","TABR":"tadarida_brasiliensis"}
for col in ["TribDist","RapidDist","RivWidth","BatDuration"]:
    assert np.isfinite(df[col]).all() and (df[col]>=0).all()
env=np.column_stack([df.Jul,df.Jul**2,df.MinStartPostSunset,df.DailyTemp,df.MonthlyTemp,
    np.log1p(df.TribDist),np.log1p(df.RapidDist),np.log1p(df.RivWidth),df.TallVegByMSU,df.BatDuration])
assert np.isfinite(env).all()
quantity=np.column_stack([np.log1p(reported),(reported==0).astype(float)])
resource=np.column_stack([quantity,shares])
cat=df[["LunarPhase","BatCollector"]].astype(str).to_numpy()
trait_rows=[]
dbsha="28e01e4a41abbb4244cefa304a57204d3f98a4d7df4b2a76fe436ebb03151afc"
with zipfile.ZipFile(sys.argv[1]) as z:
    assert z.testzip() is None
    name="batter_vertical_db_v3.sqlite"
    assert z.namelist()==[name]
    dest=OUT.parent/"g21b.sqlite"; h=hashlib.sha256()
    with z.open(name) as src,dest.open("wb") as dst:
        while (b:=src.read(2**20)):
            h.update(b);dst.write(b)
    assert h.hexdigest()==dbsha
with sqlite3.connect(dest.resolve().as_uri()+"?mode=ro",uri=True) as db:
    assert db.execute("pragma quick_check").fetchone()==("ok",)
    for k,s in exact.items():
        rows=db.execute('select "aspect.ratio","peak.f" from conenna_traits where species=?',(s,)).fetchall()
        assert len(rows)<=1
        vals=rows[0] if rows else (None,None)
        try:ar,pf=map(float,vals)
        except (ValueError,TypeError):ar,pf=float("nan"),float("nan")
        ok=bool(np.isfinite(ar) and ar>0 and np.isfinite(pf) and pf>0 and (df[k]>0).sum()>=30)
        trait_rows.append(dict(code=k,species=s,AR=ar if np.isfinite(ar) else None,PF=pf if np.isfinite(pf) else None,eligible=ok,positive=int((df[k]>0).sum())))
trait_roster=[r["code"] for r in trait_rows if r["eligible"]]

def standard(train,test):
    mu=train.mean(axis=0);sd=train.std(axis=0);good=sd>1e-10
    return (train[:,good]-mu[good])/sd[good],(test[:,good]-mu[good])/sd[good]
def design(tr,te):
    e1,e2=standard(env[tr],env[te])
    # Preserve all centered main variables used in interactions; zero train variance makes zero interaction column.
    mu=env[tr].mean(axis=0);sd=env[tr].std(axis=0);sd=np.where(sd>1e-10,sd,1.)
    a=(env[tr]-mu)/sd;b=(env[te]-mu)/sd
    cats1=[];cats2=[]
    for c in range(cat.shape[1]):
        lev=np.unique(cat[tr,c])
        for v in lev:
            cats1.append((cat[tr,c]==v).astype(float));cats2.append((cat[te,c]==v).astype(float))
    if cats1:
        c1,c2=standard(np.column_stack(cats1),np.column_stack(cats2))
        e1=np.column_stack([e1,c1]);e2=np.column_stack([e2,c2])
    E1=np.column_stack([np.ones(len(tr)),e1]);E2=np.column_stack([np.ones(len(te)),e2])
    Q1,Q2=standard(quantity[tr],quantity[te]);R1,R2=standard(resource[tr],resource[te])
    m=resource[tr].mean(0);s=resource[tr].std(0);s=np.where(s>1e-10,s,1.)
    v1=(resource[tr]-m)/s;v2=(resource[te]-m)/s
    # Interaction: log-total and five proportions, not zero-total indicator.
    idx=[0,2,3,4,5,6]
    z1=np.column_stack([v1[:,idx]*a[:,7,None],v1[:,idx]*a[:,8,None]])
    z2=np.column_stack([v2[:,idx]*b[:,7,None],v2[:,idx]*b[:,8,None]])
    i1,i2=standard(z1,z2)
    return (E1,E2),{"E":(np.empty((len(tr),0)),np.empty((len(te),0))),
      "Q":(Q1,Q2),"R":(R1,R2),"I":(np.column_stack([R1,i1]),np.column_stack([R2,i2]))}
def fit(A,X,Z,T,Y,At,Xt,lam):
    global max_gradient,fit_count
    # A free environmental design, Z orthonormal class contrast.
    # Resource slope basis T is either Z (free) or centered trait span.
    n,k=Y.shape;na=A.shape[1];nx=X.shape[1];nz=Z.shape[1];nt=T.shape[1]
    size=na*nz+nx*nt
    def unpack(v):
        return v[:na*nz].reshape(na,nz),v[na*nz:].reshape(nx,nt)
    def objective(v):
        b,c=unpack(v);z=(A@b)@Z.T
        if nx:z+=(X@c)@T.T
        lp=z-logsumexp(z,axis=1,keepdims=True)
        diff=np.exp(lp)-Y
        val=(-np.sum(Y*lp)+.5*lam*(np.sum(b[1:]**2)+np.sum(c*c)))/n
        gb=A.T@(diff@Z);gb[1:]+=lam*b[1:]
        gc=X.T@(diff@T)+lam*c
        return float(val),np.r_[gb.ravel(),gc.ravel()]/n
    init=np.zeros(size);prior=np.log(np.maximum(Y.mean(0),1e-10));init[:nz]=prior@Z
    opt=minimize(objective,init,jac=True,method="L-BFGS-B",options={"maxiter":1000,"ftol":1e-13,"gtol":1e-8,"maxls":40})
    grad=float(np.max(np.abs(objective(opt.x)[1])));max_gradient=max(max_gradient,grad);fit_count+=1
    assert grad<2e-5,(opt.message,grad)
    b,c=unpack(opt.x);z=(At@b)@Z.T
    if nx:z+=(Xt@c)@T.T
    lp=z-logsumexp(z,axis=1,keepdims=True)
    eq(np.exp(lp).sum(1),np.ones(len(lp)))
    return lp
def comparisons(rows,a,b):
    gains=np.array([r["loss"][a]-r["loss"][b] for r in rows])
    base=np.mean([r["loss"][a] for r in rows])
    return {"gain":float(gains.mean()),"relative":float(gains.mean()/base),"wins":int((gains>1e-12).sum()),
      "delete_min":float(min(np.delete(gains,i).mean() for i in range(len(gains)))) if len(gains)>1 else None}
def evaluate(roster,cutoff,lam,split,trait=False):
    y=df[roster].to_numpy(float);n=y.sum(1);eligible=n>=cutoff
    ix=np.flatnonzero(eligible);Y=np.divide(y,n[:,None],out=np.zeros_like(y),where=n[:,None]>0)
    Z=helmert(len(roster),full=False).T
    eq(Z.T@Z,np.eye(len(roster)-1));eq(Z.sum(0),np.zeros(len(roster)-1))
    basis=Z
    if trait:
        traits=np.log(np.array([[r["AR"],r["PF"]] for r in trait_rows if r["eligible"]]))
        assert len(traits)==len(roster)
        traits=(traits-traits.mean(0))/traits.std(0)
        basis=np.linalg.svd(traits,full_matrices=False)[0][:,:np.linalg.matrix_rank(traits)]
        eq(basis.sum(0),np.zeros(basis.shape[1]));eq(basis.T@basis,np.eye(basis.shape[1]))
    label=df[split].astype(str).to_numpy()
    rows=[];ledger=[]
    for g in sorted(set(label[ix])):
        tr=ix[label[ix]!=g];te=ix[label[ix]==g]
        if len(tr)<30 or len(te)==0 or (y[tr].sum(0)==0).any():continue
        assert not set(label[tr])&set(label[te])
        # Site-label and date overlaps are explicitly reported for every held group.
        (A,At),D=design(tr,te)
        lp0=np.tile(np.log(Y[tr].mean(0)),(len(te),1))
        probs={"P0":lp0}
        for m,(X,Xt) in D.items():
            probs[m]=fit(A,X,Z,Z,Y[tr],At,Xt,lam)
            if trait and m!="E":probs["T"+m]=fit(A,X,Z,basis,Y[tr],At,Xt,lam)
        loss={m:float(np.mean(-np.sum(Y[te]*lp,axis=1))) for m,lp in probs.items()}
        rows.append({"group":str(g),"events":len(te),"training_events":len(tr),"loss":loss,
           "overlap_site_labels":int(len(set(df.Site.iloc[tr])&set(df.Site.iloc[te]))),
           "overlap_dates":int(len(set(df.Date.iloc[tr])&set(df.Date.iloc[te])))})
        for i,r in enumerate(te):
            ledger.append({"row":int(r),"group":str(g),**{m:float(-Y[r]@lp[i]) for m,lp in probs.items()}})
    if not rows:return {"status":"support_stop","events":int(len(ix))}
    keys=list(rows[0]["loss"]);loss={m:float(np.mean([r["loss"][m] for r in rows])) for m in keys}
    comp={a+"_"+b:comparisons(rows,a,b) for a,b in [("P0","E"),("E","Q"),("Q","R"),("R","I"),("P0","R"),("P0","I"),("E","R"),("Q","I")]}
    if trait:
        for a,b in [("E","TQ"),("TQ","TR"),("TR","TI"),("Q","TQ"),("R","TR"),("I","TI"),("P0","TR"),("P0","TI"),("E","TR")]:
            comp[a+"_"+b]=comparisons(rows,a,b)
    df_l=pd.DataFrame(ledger)
    assert not df_l.row.duplicated().any()
    for m in keys: eq(loss[m],float(df_l.groupby("group")[m].mean().mean()))
    return {"status":"ok","roster":roster,"eligible_events":int(len(ix)),"scored_events":len(ledger),
      "groups":len(rows),"loss":loss,"comparisons":comp,"folds":rows,
      "counts":{k:int(v) for k,v in zip(roster,y[ix].sum(0))},"positive_events":{k:int(v) for k,v in zip(roster,(y[ix]>0).sum(0))}}
out={"source":{"doi":"10.5066/P9R3HLVZ","bytes":len(raw),"md5":MD5,"sha256":hashlib.sha256(raw).hexdigest(),
  "rows":len(df),"unique_site_labels":int(df.Site.nunique()),"dates":int(df.Date.nunique()),"georeaches":int(df.GeoReach.nunique()),
  "total_count_diff_max":float(np.max(np.abs(count_diff))),"total_count_mismatched_rows":int((count_diff!=0).sum()),
  "auto_id_label_counts":{k:int(df[k].sum()) for k in countcols},"zero_prey":int((total==0).sum()),
  "prey_identity_max_difference":float(np.max(abs(total-reported)))},
  "trait_rows":trait_rows,"arms":{}}
for nm,roster,trait in [("primary",broad[:2],False),("broad",broad,False),("trait",trait_roster,True)]:
    if trait and len(roster)<5:
        out["arms"][nm]={"status":"trait_support_stop","n":len(roster)};continue
    for split in ["GeoReach","year"]:
        for name,cut,lam in [("main",1,5),("min5",5,5),("ridge1",1,1),("ridge20",1,20)]:
            key=nm+"_"+split+"_"+name
            out["arms"][key]=evaluate(roster,cut,lam,split,trait)
out["audit"]={"numerical_checks":checks,"max_identity_error":max_identity,"fit_count":fit_count,"max_scaled_gradient":max_gradient}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
# Concise execution receipt; full score-by-fold ledger in artifact.
slim={"source":out["source"],"trait_rows":trait_rows,"audit":out["audit"],"arms":{}}
for k,v in out["arms"].items():
    if v.get("status")!="ok":slim["arms"][k]=v;continue
    slim["arms"][k]={x:v[x] for x in ["status","roster","eligible_events","scored_events","groups","loss","comparisons","counts","positive_events"]}
    if k.endswith("_main"):slim["arms"][k]["folds"]=v["folds"]
slim["result_sha256"]=hashlib.sha256((OUT/"result.json").read_bytes()).hexdigest()
(OUT/"receipt.json").write_text(json.dumps(slim,indent=2,allow_nan=False)+"\n")
print("G21B_SOURCE="+json.dumps({k:slim[k] for k in ["source","trait_rows","audit","result_sha256"]},separators=(",",":"),allow_nan=False))
for k,v in slim["arms"].items():
    print("G21B_ARM="+json.dumps({"id":k,**v},separators=(",",":"),allow_nan=False))
