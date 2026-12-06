"""B58U: site-held isotope composition, never converted into height."""
from pathlib import Path
import io,json,hashlib,zipfile,sys
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def require(ok,msg):
    if not bool(ok):raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(d):return json.dumps(d,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
raw=(ROOT/"b58t.zip").read_bytes();require(sha(raw)=="2ae3b3ccb38da440152bb8ce356a59214bc8b6fb46adcac2fbda41db78b74681","source archive")
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    require(z.testzip() is None,"CRC")
    q=[n for n in z.namelist() if n.endswith("Reuter2016_S1.xlsx")];require(len(q)==1,"source member");b=z.read(q[0])
require(sha(b)=="cef63d817f8c5c502f32fcb96b051e292b46ac737dd1f54ce91d62bb678caf56","source workbook")
cols=["City","Species","Location Hunted","5km % FC","15km % FC","30km % FC","delta 13C","delta N15","City population","Annual precipitation","Annual temperature","Temperature seasonality","Precipitation seasonality"]
d=pd.read_excel(io.BytesIO(b),sheet_name="Stable isotope data - supplemen")
require(list(d.columns)==cols,"exact workbook schema")
d["source_row"]=np.arange(len(d))+2
def norm(s):return "" if pd.isna(s) else " ".join(str(s).strip().casefold().split())
for k,c in [("site","Location Hunted"),("city","City"),("species","Species")]:d[k]=d[c].map(norm)
focal=["p. rufus","e. dupreanum"]
Y=["delta 13C","delta N15"]
C=["Annual precipitation","Annual temperature","Temperature seasonality","Precipitation seasonality"]
F=["5km % FC","15km % FC","30km % FC"];X=C+F
for c in X+Y:d[c]=pd.to_numeric(d[c],errors="coerce")
is_finite=np.isfinite(d[Y]).all(1)
site_receipt=[];consistent=[]
for site,a in d.groupby("site",sort=True):
    v=a[X].drop_duplicates()
    ok=site!="" and len(v)==1 and np.isfinite(v.to_numpy(float)).all() and len(set(a.city))==1 and a.city.iloc[0]!="" and ((v[F]>=0)&(v[F]<=100)).all().all()
    if ok:consistent.append(site)
    site_receipt.append({"site":site,"towns":sorted(set(a.city)),"samples":len(a),"species":a.species.value_counts().to_dict(),"distinct_covariate_rows":len(v),"eligible_covariates":bool(ok)})
source={"actual_rows":len(d),"species_counts":d.species.value_counts().to_dict(),"reported_counts":{"p. rufus":138,"e. dupreanum":52,"r. madagascariensis":7},
        "site_names":len(set(d.site)-{""}),"town_names":len(set(d.city)-{""}),"joint_finite_isotopes":int(is_finite.sum()),"missing_isotope_rows":d.loc[~is_finite,"source_row"].tolist(),
        "covariate_eligible_sites":len(consistent),"site_receipt":site_receipt,"source_climate_labels":C,
        "limitations":"Source workbook lacks GPS coordinates and unique individual IDs; hunting location is not feeding location; isotope axes not converted into height."}
(OUT/"source_receipt.json").write_text(dump(source))
print("B58U_SOURCE",dump({k:v for k,v in source.items() if k!="site_receipt"}).replace("\n"," "),flush=True)
q=d[d.species.isin(focal)&is_finite&d.site.ne("")].copy()
def aggregate(a):
    keys=["site","species"];res=a.groupby(keys)[Y].agg(["mean","std","count"]);res.columns=["_".join(c) for c in res.columns]
    res=res.reset_index();res["n"]=res[Y[0]+"_count"]
    for c in Y:res[c]=res[c+"_mean"]
    # Only site-consistent covariates are used in predictive models.
    meta=d[d.site.isin(consistent)].drop_duplicates("site")[["site","city"]+X]
    return res.merge(meta,on="site",how="left",validate="many_to_one")
A=aggregate(q)
A.to_csv(OUT/"species_site_means.csv",index=False)
def weights(a):
    w=np.zeros(len(a));a=a.reset_index(drop=True)
    for _,g in a.groupby("site"):w[g.index]=1/(a.site.nunique()*len(g))
    require(abs(w.sum()-1)<1e-12,"site weights");return w
def support(a):
    return {"sites":int(a.site.nunique()),"towns":int(a.city.nunique()),"site_species_rows":len(a),"species_sites":a.groupby("species").site.nunique().to_dict(),"samples":int(a.n.sum())}
def fit_predict(tr,te):
    w=weights(tr);y=tr[Y].to_numpy(float)
    ym=w@y;ys=np.sqrt(w@((y-ym)**2));require(np.all(ys>1e-12),"train isotope scale")
    x=tr[X].to_numpy(float);xm=w@x;xs=np.sqrt(w@((x-xm)**2));xs=np.where(xs>1e-12,xs,1)
    def matrix(a,model):
        n=len(a);s=(a.species.to_numpy()==focal[1]).astype(float)[:,None]
        z=(a[X].to_numpy(float)-xm)/xs;z[:,np.sqrt(w@((x-xm)**2))<=1e-12]=0
        parts={"N":[],"S":[s],"C":[z],"SC":[s,z],"SCI":[s,z,s*z],
               "S_climate":[s,z[:,:4]],"S_forest":[s,z[:,4:]]}[model]
        return np.column_stack([np.ones(n),*parts])
    out={}
    for model in ["N","S","C","SC","SCI","S_climate","S_forest"]:
        a=matrix(tr,model);b=matrix(te,model);reg=np.r_[0,np.full(a.shape[1]-1,.1)]
        beta=np.linalg.solve(a.T@(w[:,None]*a)+np.diag(reg),a.T@(w[:,None]*((y-ym)/ys)))
        p=(b@beta)*ys+ym
        # Direct augmented least squares audit.
        check=np.linalg.lstsq(np.vstack([a*np.sqrt(w[:,None]),np.diag(np.sqrt(reg))]),np.vstack([((y-ym)/ys)*np.sqrt(w[:,None]),np.zeros((len(reg),len(Y)))]),rcond=None)[0]
        require(np.allclose(beta,check,rtol=1e-9,atol=1e-10),"ridge replay")
        out[model]=p
    return out,ys
def cv(a,hold):
    rows=[];folds=[]
    for held in sorted(set(a[hold])):
        tr=a[a[hold]!=held].copy();te=a[a[hold]==held].copy()
        ts=support(tr)
        if ts["sites"]<8 or any(ts["species_sites"].get(s,0)<3 for s in focal):
            folds.append({"held":held,"status":"TRAIN_SUPPORT_STOP","train":ts,"test":support(te)});continue
        require(not set(tr.site)&set(te.site),"site leakage")
        p,ys=fit_predict(tr,te)
        folds.append({"held":held,"status":"COMPUTED","train":ts,"test":support(te)})
        for model,v in p.items():
            for k,(r,pred) in enumerate(zip(te.itertuples(),v)):
                yy=te.iloc[k][Y].to_numpy(float);e=(yy-pred)**2
                rows.append({"held":held,"site":r.site,"city":r.city,"species":r.species,"n":int(r.n),"model":model,
                    "carbon_observed":yy[0],"nitrogen_observed":yy[1],"carbon_predicted":pred[0],"nitrogen_predicted":pred[1],
                    "carbon_mse":e[0],"nitrogen_mse":e[1],"joint_std_mse":float(np.mean(e/ys**2))})
    if not rows:return {"status":"SUPPORT_STOP","folds":folds},pd.DataFrame()
    t=pd.DataFrame(rows);site=t.groupby(["model","site"])[["carbon_mse","nitrogen_mse","joint_std_mse"]].mean().reset_index()
    score=site.groupby("model")[["carbon_mse","nitrogen_mse","joint_std_mse"]].mean().to_dict("index")
    contrasts={}
    for a0,b0 in [("S","SC"),("C","SC"),("SC","SCI"),("N","S"),("S","S_climate"),("S","S_forest")]:
        v=site.pivot(index="site",columns="model",values="joint_std_mse");g=v[a0]-v[b0]
        contrasts[a0+"_minus_"+b0]={"gain":float(g.mean()),"positive_sites":int((g>0).sum()),"sites":len(g),"by_site":g.to_dict()}
    n=t.site.nunique();town=t.city.nunique();coverage=n/a.site.nunique()
    out={"status":"COMPUTED","support_gate":bool(n>=10 and town>=4 and coverage>=.8),"sites":n,"towns":town,"coverage":coverage,"folds":folds,"scores":score,"contrasts":contrasts,
         "per_species":t.groupby(["species","model"])[["carbon_mse","nitrogen_mse","joint_std_mse"]].mean().unstack(0).to_json()}
    return out,t
def paired(a):
    valid=a[a.n>=2];s=[]
    for site,g in valid.groupby("site"):
        if set(g.species)!=set(focal):continue
        e=g.set_index("species").loc[focal[1]];p=g.set_index("species").loc[focal[0]]
        s.append({"site":site,"P_n":int(p.n),"E_n":int(e.n),"carbon_E_minus_P":float(e[Y[0]]-p[Y[0]]),"nitrogen_E_minus_P":float(e[Y[1]]-p[Y[1]])})
    p0=q.groupby("species")[Y].mean()
    r={"paired_sites":len(s),"sites":s,"pooled_E_minus_P":(p0.loc[focal[1]]-p0.loc[focal[0]]).to_dict()}
    if s:
        x=np.array([[v["carbon_E_minus_P"],v["nitrogen_E_minus_P"]] for v in s]);r["equal_shared_site_E_minus_P"]=dict(zip(Y,x.mean(0).tolist()));r["positive_sites"]=dict(zip(Y,(x>0).sum(0).tolist()))
        if len(x)>=3:
            pr=(x.sum(0)-x)/(len(x)-1);r["held_shared_site_contrast_mse"]=dict(zip(Y,np.mean((x-pr)**2,axis=0).tolist()));r["zero_baseline_mse"]=dict(zip(Y,np.mean(x*x,axis=0).tolist()))
    sets={k:set(v.species) for k,v in a.groupby("site")}
    shifts={}
    for sp in focal:
        shared=valid[(valid.species==sp)&valid.site.map(lambda x:sets[x]==set(focal))]
        alone=valid[(valid.species==sp)&valid.site.map(lambda x:sets[x]=={sp})]
        shifts[sp]={"shared_sites":len(shared),"single_recorded_sites":len(alone),
            "shift_shared_minus_single":(shared[Y].mean()-alone[Y].mean()).to_dict() if len(shared) and len(alone) else None}
    r["co_record_shift"]=shifts
    if all(shifts[k]["shift_shared_minus_single"] is not None for k in focal):
        p=np.array([shifts[focal[0]]["shift_shared_minus_single"][k] for k in Y]);e=np.array([shifts[focal[1]]["shift_shared_minus_single"][k] for k in Y])
        r["common_shift"]=dict(zip(Y,((p+e)/2).tolist()));r["differential_shift_E_minus_P"]=dict(zip(Y,(e-p).tolist()))
    return r
out={"stage":"B58U independent isotope context diagnostic","source":source,"paired":paired(A),"arms":{}}
print("B58U_PAIRED",json.dumps(out["paired"],default=str),flush=True)
for n in [2,1,3]:
    a=A[(A.n>=n)&A.site.isin(consistent)].copy()
    for hold in ["site","city"]:
        tag=f"min{n}_held_{hold}";ans,t=cv(a,hold);out["arms"][tag]={"input":support(a),**ans}
        if len(t):t.to_csv(OUT/(tag+"_predictions.csv"),index=False)
        (OUT/"result.json").write_text(dump(out))
        print("B58U_ARM",tag,json.dumps({k:v for k,v in out["arms"][tag].items() if k not in ["folds","per_species"]},default=str),flush=True)
