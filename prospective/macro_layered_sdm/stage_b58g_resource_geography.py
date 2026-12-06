"""B58G exploratory held-reference botanical resource geography."""
import hashlib,io,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
SEED=20261206; DRAWS=1999
def require(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def loadz(f,pin,members):
    raw=(ROOT/f).read_bytes();require(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,f+" CRC")
        a={}
        for n in members:
            hit=[x for x in z.namelist() if x.endswith(n)];require(len(hit)==1,n+" unique")
            a[n]=z.read(hit[0])
        return a
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def report(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def csv(x,**kwargs):return pd.read_csv(io.BytesIO(x),**kwargs)
Z=loadz("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["result.json","resource_source_ledger.csv","plant_native_areas.csv","plant_current_areas.csv","parent_botanical_area.csv","site_botanical_area.csv"])
require(json.loads(Z["result.json"])["status"]=="PASS","B58F gate")
A=loadz("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",["h1_parent_results.csv"])
B=loadz("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
N=loadz("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["NeoBat_Interactions_Records.csv"])
with np.load(io.BytesIO(B["all_bat_range_cache.npz"]),allow_pickle=False) as r:
    names=np.array([norm(x) for x in r["names"]]);fam=r["family"];gen=r["genus"];M=np.unpackbits(r["packed"],axis=1,count=51120)
require(len(names)==1141 and M.shape==(1141,51120),"range census")
D=csv(A["h1_parent_results.csv"]);P=csv(Z["parent_botanical_area.csv"],dtype={"area":str},keep_default_na=False)
require(len(D)==3774 and D.parent_id.is_unique and P.parent_id.is_unique,"parent source")
require((P.area_status=="UNIQUE").sum()==1645,"exact unique geometry roster")
D=D.merge(P[P.area_status=="UNIQUE"][["parent_id","area"]],on="parent_id",validate="one_to_one")
require(len(D)==1645 and D.area.nunique()==84,"area join")
require(np.array_equal(M[:,D.parent_id.to_numpy(int)].sum(0),D.richness),"range richness replay")
L=csv(Z["resource_source_ledger.csv"],dtype=str,keep_default_na=False);S=csv(Z["site_botanical_area.csv"],dtype=str,keep_default_na=False)
raw=csv(N["NeoBat_Interactions_Records.csv"],dtype=str,keep_default_na=False,encoding="latin-1")
require(len(raw)==2571 and len(L)==1840 and len(S)==200 and S.SiteCode.is_unique,"source census")
# Exclusion set uses ALL original interaction rows and site-reference rows,
# including records that were not eligible binomial food links.
refs=pd.concat([raw[["RefCode","SiteCode"]],S[["RefCode","SiteCode"]]],ignore_index=True).drop_duplicates()
refs=refs.merge(S[["SiteCode","area","area_status"]],on="SiteCode",validate="many_to_one",how="left")
require(len(refs)>0 and refs.area_status.notna().all(),"all reference-site keys")
unsafe=set(refs.loc[refs.area_status!="UNIQUE","RefCode"])
refarea={r:set(a.area) for r,a in refs[refs.area_status=="UNIQUE"].groupby("RefCode")}
geo=(ROOT/"level3.geojson").read_bytes();require(hashlib.sha1(b"blob "+str(len(geo)).encode()+b"\0"+geo).hexdigest()=="91104e5159e31f88154833a51d3b0d1c9271083f","geometry pin")
G=json.loads(geo);l2={str(f["properties"]["LEVEL3_COD"]):str(f["properties"]["LEVEL2_COD"]) for f in G["features"]}
require(set(D.area)<=set(l2),"all mapped area level2 keys")
areasets={}
for tag in ["native","current"]:
    a=csv(Z[f"plant_{tag}_areas.csv"],dtype=str,keep_default_na=False)
    require(not a.duplicated(["accepted_id","area"]).any(),"unique plant areas")
    areasets[tag]={p:set(x.area) for p,x in a.groupby("accepted_id")}
require(all(v<=areasets["current"].get(k,set()) for k,v in areasets["native"].items()),"native subset")
BASE=["bio1","bio4","bio5","bio6","bio12","bio15","within_entropy","between_js","horizontal_entropy","RH98","npp","x","y"]
idx={n:j for j,n in enumerate(names)}
def standard(a):
    x=np.asarray(a,float);mu=x.mean(0);sd=x.std(0);keep=[];removed=[];z=[]
    for j,n in enumerate(BASE):
        if sd[j]<=1e-12:removed.append([n,"constant"]);continue
        q=(x[:,j]-mu[j])/sd[j]
        if any(min(np.max(abs(q-v)),np.max(abs(q+v)))<=1e-12 for v in z):removed.append([n,"affine duplicate"]);continue
        keep.append(j);z.append(q)
    a=np.column_stack([np.ones(len(x)),*z])
    return a,{"rank":int(np.linalg.matrix_rank(a)),"columns":a.shape[1],"residual_df":len(a)-a.shape[1],"removed":removed}
def project(X,E):
    Q=np.linalg.qr(E,mode="reduced")[0]
    v=X-X@Q@Q.T
    v=v-v.mean(0)
    require(np.max(abs(v@E))<1e-7 and np.max(abs(v.mean(0)))<1e-10,"projection closure")
    return v
def stat(X,Y):
    den=np.sqrt(np.mean(X**2)*np.mean(Y**2))
    return float(np.mean(X*Y)/den) if den>1e-14 else None
def permutation(X,Y,group):
    pools=[np.flatnonzero(group==g) for g in sorted(set(group))]
    pools=[j for j in pools if len(j)>1 and np.max(np.ptp(X[j],axis=0))>1e-12]
    obs=stat(X,Y)
    if obs is None:return {"status":"STOP","reason":"constant residual"}
    rng=np.random.default_rng(SEED);v=[];seen=set()
    for _ in range(DRAWS):
        j=np.arange(len(X))
        for p in pools:j[p]=rng.permutation(p)
        seen.add(sha(j.tobytes()));v.append(stat(X[j],Y))
    v=np.asarray(v);mu=float(v.mean());sd=float(v.std());ok=sd>1e-12 and len(seen)>1
    return {"status":"PASS" if ok else "DEGENERATE","observed":obs,"null_mean":mu,"null_sd":sd,
            "null_ci95":np.quantile(v,[.025,.975]).tolist(),"p":float((1+(abs(v-mu)>=abs(obs-mu)).sum())/(DRAWS+1)) if ok else None,
            "movable_species":sum(map(len,pools)),"exchangeable_groups":len(pools),"distinct_draws":len(seen)}
def ridge(a,y,q):
    mu=a.mean(0);sd=a.std(0);k=sd>1e-12
    X=np.c_[np.ones(len(a)),(a[:,k]-mu[k])/sd[k]];Z=np.c_[np.ones(len(q)),(q[:,k]-mu[k])/sd[k]]
    # fixed penalty in average squared-error units, unpenalized intercept.
    reg=np.r_[0,np.full(k.sum(),.05)]
    c=np.linalg.solve(X.T@X/len(a)+np.diag(reg),X.T@y/len(a))
    return Z@c
def crossval(X,Y,E,group):
    fold=[];gains=[];total_held=0
    for g in sorted(set(group)):
        te=group==g;tr=~te
        if te.sum()<3 or tr.sum()<15 or len(set(group[tr]))<3:continue
        err=[]
        for i in range(len(Y)):
            y=Y[i];a=E;full=np.c_[E,X[i]]
            q0=ridge(a[tr],y[tr],a[te]);q1=ridge(full[tr],y[tr],full[te])
            err.append([np.mean((y[te]-q0)**2),np.mean((y[te]-q1)**2)])
        e=np.asarray(err);diff=e[:,0]-e[:,1];total_held+=te.sum();gains.append(diff)
        fold.append({"level2":g,"test_areas":int(te.sum()),"train_areas":int(tr.sum()),
                     "baseline":float(e[:,0].mean()),"full":float(e[:,1].mean()),"gain":float(diff.mean()),
                     "positive_species":int((diff>0).sum())})
    ok=len(fold)>=4 and total_held>=.8*len(group)
    return {"status":"PASS" if ok else "SUPPORT_STOP","folds":fold,"held_areas":int(total_held),"area_coverage":total_held/len(group),
            "mean_gain":float(np.mean(gains)) if gains else None,
            "baseline":float(np.mean([v["baseline"] for v in fold])) if fold else None,"full":float(np.mean([v["full"] for v in fold])) if fold else None,
            "positive_groups":sum(x["gain"]>0 for x in fold),"positive_species":int((np.mean(gains,axis=0)>0).sum()) if gains else None}
def run(typ,min_parent,mode):
    ar=sorted(D.area.value_counts().loc[lambda x:x>=min_parent].index)
    geo=D[D.area.isin(ar)].groupby("area")[BASE].mean().loc[ar]
    g=np.array([l2[a] for a in ar]);E,es=standard(geo.to_numpy())
    info={"areas":len(ar),"level2_groups":len(set(g)),"parents":int(D.area.isin(ar).sum()),"design":es,
          "excluded_reference_count":len(unsafe),"mode":mode,"min_parents":min_parent}
    if len(ar)<24 or len(set(g))<4 or es["rank"]!=es["columns"] or es["residual_df"]<10:
        return {**info,"status":"AREA_SUPPORT_STOP"}
    lists=L[(L.Interaction==typ)&L.bat.isin(idx)&~L.RefCode.isin(unsafe)].copy()
    cand=sorted(n for n in set(lists.bat) if fam[idx[n]]=="Phyllostomidae")
    rows=[];coverage={};X=[];Y=[];sp=[];degrees=[]
    plant=areasets[mode]
    # Strict balanced complete species×area support; no use of mapped outcome in admission.
    for bat in cand:
        x=[];degree=[];valid=[];cov=[]
        a=lists[lists.bat==bat]
        for area in ar:
            q=a[~a.RefCode.map(lambda r:area in refarea.get(r,set()))]
            require(not q.RefCode.isin(unsafe).any() and not any(area in refarea.get(r,set()) for r in q.RefCode),"target ref leakage")
            good=q[(q.status=="matched")&q.accepted_id.isin(plant)]
            k=set(good.accepted_id);nt=q.plant.nunique();cv=good.plant.nunique()/nt if nt else 0
            valid.append(len(k)>=3 and cv>=.8);cov.append(cv);degree.append(len(k))
            x.append(sum(area in plant[j] for j in k)/len(k) if k else np.nan)
        coverage[bat]={"valid_areas":int(sum(valid)),"min_list_size":min(degree),"min_name_coverage":min(cov),
                       "admitted":bool(all(valid))}
        if not all(valid):continue
        sidx=idx[bat];y=[]
        for area in ar:
            p=D.loc[D.area==area,"parent_id"].to_numpy(int);y.append(float(M[sidx,p].mean()))
        sp.append(bat);X.append(x);Y.append(y)
        k=set(a.loc[(a.status=="matched")&a.accepted_id.isin(plant),"accepted_id"])
        degrees.append(int(math.floor(math.log2(max(1,len(k))))))
        for j,area in enumerate(ar):
            rows.append({"bat":bat,"area":area,"level2":g[j],"food_fraction":x[j],"mapped_fraction":y[j],"food_list_size":degree[j],"name_coverage":cov[j]})
    info.update(candidate_bats=len(cand),bats=len(sp),genera=len(set(gen[[idx[s] for s in sp]])),species_coverage=coverage)
    if len(sp)<10 or info["genera"]<5:return {**info,"status":"SPECIES_SUPPORT_STOP"}
    X=np.array(X);Y=np.array(Y);require(X.shape==Y.shape and np.isfinite(X).all(),"balanced design")
    xx=project(X,E);yy=project(Y,E);s=stat(xx,yy)
    if s is None:return {**info,"status":"CONSTANT_RESIDUAL_STOP"}
    gg=gen[[idx[s] for s in sp]];degree=np.asarray(degrees).astype(str)
    nulls={"genus":permutation(xx,yy,gg),"family_degree":permutation(xx,yy,degree),
           "genus_degree":permutation(xx,yy,np.array([f"{a}|{b}" for a,b in zip(gg,degree)]))}
    omit={}
    for held in sorted(set(g)):
        keep=g!=held;E0,es0=standard(geo.to_numpy()[keep])
        omit[held]=stat(project(X[:,keep],E0),project(Y[:,keep],E0)) if es0["rank"]==es0["columns"] and es0["residual_df"]>=5 else None
    # Exact fixed roster and resource lists saved; all rows retained.
    fn=f"{typ}_{min_parent}_{mode}".lower()
    pd.DataFrame(rows).to_csv(OUT/(fn+"_cells.csv"),index=False)
    return {**info,"status":"COMPUTED","residual_correlation":s,"nulls":nulls,"leave_level2_out":omit,
            "cv":crossval(X,Y,geo.to_numpy(),g),
            "species_contributions":dict(zip(sp,np.mean(xx*yy,axis=1).tolist())),
            "area_contributions":dict(zip(ar,np.mean(xx*yy,axis=0).tolist()))}
out={"stage":"B58G exploratory area-level","original_H1_H2_supported":False,"arms":{}}
for typ in ["Frugivory","Nectarivory"]:
    out["arms"][typ]={}
    for name,k,mode in [("primary",5,"native"),("min3",3,"native"),("min10",10,"native"),("current",5,"current")]:
        a=run(typ,k,mode);out["arms"][typ][name]=a
        print("B58G_ARM",typ,name,report({k:v for k,v in a.items() if k not in ["species_coverage","species_contributions","area_contributions"]}),flush=True)
    # No scoring if support stops, and no switch between resource modes.
pv={k:v["primary"].get("nulls",{}).get("genus",{}).get("p") for k,v in out["arms"].items()}
valid=sorted((v,k) for k,v in pv.items() if v is not None)
adj={k:None for k in pv};prev=0
for j,(v,k) in enumerate(valid):prev=max(prev,min(1,v*(2-j)));adj[k]=prev
out["primary_genus_holm"]=adj
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
print("B58G_DONE",report(adj),flush=True)
