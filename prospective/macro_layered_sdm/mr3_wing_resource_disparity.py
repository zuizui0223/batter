"""MR3: fixed matched MR2 wing/resource disparity, no previous model refit."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def load(f,pin):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,f+" CRC");return z
def mem(z,n):
    a=[s for s in z.namelist() if s==n or s.endswith("/"+n)];req(len(a)==1,n+" unique");return z.read(a[0])
def tab(z,n,**kw):return pd.read_csv(io.BytesIO(mem(z,n)),**kw)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
M=load("mr2.zip","6c7a97dcd7379d830aaf7bd8cf22f124cc3bbcc72de83f0225f3923e28975b57")
W=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213")
C=load("combine.zip","95a23348f439c8dff9545427509653e19a1bc6092b0e4ff8b4830f51e7b86b91")
prior=json.loads(mem(M,"result.json"))
req(prior["stage"]=="MR2","MR2 source")
x=tab(W,"fine_trait_mapping.csv");x["name"]=x.species.map(norm)
x=x[np.isfinite(x[["AR","WL_N_m2"]]).all(axis=1)&(x[["AR","WL_N_m2"]]>0).all(axis=1)].set_index("name")
req(len(x)==264 and x.index.is_unique,"wing roster")
def zs(z):
    z=np.asarray(z,float);req(np.all(z.std(0)>1e-12),"standard deviation");return (z-z.mean(0))/z.std(0)
x[["zAR","zWL"]]=zs(np.log(x[["AR","WL_N_m2"]]))
req(sha(mem(C,"combine_reported.csv"))=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","mass reported")
req(sha(mem(C,"combine_sources.csv"))=="f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","mass provenance")
a=tab(C,"combine_reported.csv",dtype=str,keep_default_na=False);b=tab(C,"combine_sources.csv",dtype=str,keep_default_na=False)
k=["order","iucn2020_binomial","phylacine_binomial"]
req(len(a)==len(b)==6263 and not a.duplicated(k).any() and not b.duplicated(k).any(),"mass keys")
a=a[k+["adult_mass_g"]].merge(b[k+["adult_mass_g"]],on=k,suffixes=("","_source"),validate="one_to_one")
a=a[a.order.str.casefold()=="chiroptera"].copy();a["name"]=a.iucn2020_binomial.map(norm);a["mass"]=pd.to_numeric(a.adult_mass_g,errors="coerce")
bad=a.adult_mass_g_source.str.casefold().str.strip()
a=a[(a.name==a.phylacine_binomial.map(norm))&~a.name.duplicated(keep=False)&np.isfinite(a.mass)&(a.mass>0)&~bad.isin(["","na","nan","unknown"])&~bad.str.contains("imput|split from",regex=True)].set_index("name")
req(a.index.is_unique and len(a)>100,"mass roster")
a["zMass"]=zs(np.log(a.mass))
trait=x[["AR","WL_N_m2","zAR","zWL"]].join(a[["mass","zMass"]],how="inner")
trait.to_csv(OUT/"exact_trait_source.csv")
def counts(d):
    bats=set(d.a)|set(d.b);g=set(d.genus_a)|set(d.genus_b)
    return dict(rows=len(d),bats=len(bats),genera=len(g),pairs=d[["a","b"]].drop_duplicates().shape[0],areas=d.area.nunique(),groups=d.group.nunique(),pair_incidences=int(d.co_parent_count.sum()))
def weights(d):
    req(len(d)>0,"nonempty weights")
    w=d.co_parent_count/d.groupby(["group","area"]).co_parent_count.transform("sum")/d.groupby("group").area.transform("nunique")/d.group.nunique()
    req(abs(w.sum()-1)<1e-10,"weights")
    return w.to_numpy(float)
def corr(x,y,w):
    x=np.asarray(x,float);y=np.asarray(y,float);w=np.asarray(w,float);w=w/w.sum();x=x-w@x;y=y-w@y;den=np.sqrt((w@(x*x))*(w@(y*y)))
    return float(w@(x*y)/den) if den>1e-12 else None
def description(d):
    if not len(d):return None
    w=weights(d);out=counts(d)
    out.update(wing_distance=float(w@d.wing),resource_distance=float(w@d.Y),raw_r=corr(d.wing,d.Y,w),full_list_r=corr(d.wing,d.full,w),AR_r=corr(d.dAR,d.Y,w),WL_r=corr(d.dWL,d.Y,w),within_group_r=None,same_genus_pairs=d.loc[d.same_genus==1,["a","b"]].drop_duplicates().shape[0])
    v=d[["wing","Y"]].to_numpy().copy()
    for g in d.group.unique():
        ii=np.flatnonzero(d.group.to_numpy()==g);z=w[ii]/w[ii].sum();v[ii]-=z@v[ii]
    out["within_group_r"]=corr(v[:,0],v[:,1],w)
    return out
BASE=["mass_abs","mass_mean","same_genus","degree_abs","degree_mean","log_co","geo_j","log_parent_mean"]
def fit(tr,te,cols):
    w=weights(tr);X=tr[cols].to_numpy(float);Z=te[cols].to_numpy(float);mu=w@X;sd=np.sqrt(w@((X-mu)**2));keep=sd>1e-12
    X=np.c_[np.ones(len(X)),(X[:,keep]-mu[keep])/sd[keep]];Z=np.c_[np.ones(len(Z)),(Z[:,keep]-mu[keep])/sd[keep]]
    reg=np.r_[0,np.full(keep.sum(),.05)];y=tr.Y.to_numpy()
    c=np.linalg.solve(X.T@(w[:,None]*X)+np.diag(reg),X.T@(w*y))
    c2=np.linalg.lstsq(np.vstack([X*np.sqrt(w)[:,None],np.diag(np.sqrt(reg))]),np.r_[np.sqrt(w)*y,np.zeros(len(reg))],rcond=None)[0]
    req(np.allclose(c,c2,atol=1e-8,rtol=1e-8),"weighted ridge replay")
    coeff=dict(zip(np.array(cols)[keep],c[1:]))
    return Z@c,coeff.get("wing",0.)
def qualified(d):
    n=counts(d);return n["pairs"]>=20 and n["bats"]>=10 and n["genera"]>=5 and n["groups"]>=3
def transfers(d,endpoint,design):
    if d.empty:return {"status":"SUPPORT_STOP","reason":"no trait-complete pair"}
    original=d.copy();original["orig_w"]=weights(original);out=[];aud=[];cols=BASE+(["full"] if endpoint=="conditional_full" else [])
    for g,te0 in original.groupby("group",sort=True):
        if te0[["a","b"]].drop_duplicates().shape[0]<5:
            aud.append(dict(group=g,status="HELD_PAIR_SUPPORT_STOP",rows=len(te0)));continue
        tr0=original[original.group!=g]
        splits=[("all",te0)] if design=="region" else list(te0.groupby("genus_pair",sort=True))
        for s,te in splits:
            tr=tr0
            if design=="region_genus":
                hold=set(te.genus_a)|set(te.genus_b)
                tr=tr0[~tr0.genus_a.isin(hold)&~tr0.genus_b.isin(hold)]
                req(not (hold&(set(tr.genus_a)|set(tr.genus_b))),"genus leakage")
            z=counts(tr);ok=qualified(tr)
            aud.append(dict(group=g,held_genus_pair=s,status="FIT" if ok else "TRAIN_SUPPORT_STOP",held_rows=len(te),held_weight=float(te.orig_w.sum()),**{"train_"+k:v for k,v in z.items()}))
            if not ok:continue
            pred,_=fit(tr,te,cols);full,coef=fit(tr,te,cols+["wing"])
            q=te[["group","area","a","b","co_parent_count","Y","orig_w"]].copy();q["baseline"]=pred;q["wing_model"]=full;q["coef"]=coef;q["held_genus_pair"]=s
            out.append(q)
    stem=f"{endpoint}_{design}"
    pd.DataFrame(aud).to_csv(OUT/(tag_global+"_"+stem+"_support.csv"),index=False)
    if not out:return {"status":"SUPPORT_STOP","coverage":0.,"evaluated_groups":0,"reason":"training support"}
    z=pd.concat(out,ignore_index=True);z.to_csv(OUT/(tag_global+"_"+stem+"_predictions.csv"),index=False);req(not z.duplicated(["group","area","a","b"]).any(),"unique held rows")
    z["loss0"]=(z.Y-z.baseline)**2;z["loss1"]=(z.Y-z.wing_model)**2
    g0=[]
    for g,q in z.groupby("group"):
        w=weights(q);g0.append(dict(group=g,baseline=float(w@q.loss0),full=float(w@q.loss1),gain=float(w@(q.loss0-q.loss1))))
    f=pd.DataFrame(g0);m=float(f.gain.mean());loo=[float(f.loc[f.group!=g,"gain"].mean()) for g in f.group] if len(f)>1 else []
    cov=float(z.orig_w.sum());n=counts(original);good_groups=sum(q[["a","b"]].drop_duplicates().shape[0]>=5 for _,q in original.groupby("group"))
    sup=n["bats"]>=10 and n["genera"]>=5 and n["pairs"]>=30 and good_groups>=4 and len(f)>=4 and cov>=.8-1e-10
    b0=float(f.baseline.mean());b1=float(f.full.mean())
    co=z[["group","held_genus_pair","coef"]].drop_duplicates().coef
    return dict(status="SUPPORT_PASS" if sup else "SUPPORT_STOP",coverage=cov,evaluated_groups=len(f),rows=len(z),baseline=b0,full=b1,gain=m,relative_gain=m/b0 if b0>0 else None,positive_groups=int((f.gain>0).sum()),loo=[min(loo),max(loo)] if loo else None,wing_coefficient_median=float(co.median()),screen=bool(sup and m>0 and (f.gain>0).sum()*3>=2*len(f) and loo and min(loo)>0),folds=g0)
def run(tag):
    global tag_global
    tag_global=tag
    kw={"dtype":{"group":str,"area":str}}
    p=tab(M,tag+"_co_mapped_pairs.csv",**kw)
    p=p[p.both_nonempty.astype(bool)].copy()
    allp=tab(M,tag+"_all_opportunity_pairs.csv",**kw)
    d=allp[allp.co_parent_count>0].copy();key=["group","area","a","b"]
    p=p.set_index(key).sort_index();d=d.set_index(key).sort_index()
    req(p.index.equals(d.index),"MR2 matched opportunity identity")
    for col in ["full_jaccard","regional_jaccard","co_parent_count"]:req(np.allclose(p[col],d[col],rtol=0,atol=1e-12),"MR2 exact pair values "+col)
    d=d.reset_index();req(len(d)==prior[tag]["co_mapped_descriptive"]["both_rows"],"MR2 exact row total")
    for col in ["a","b"]:req((d[col].map(norm)==d[col]).all(),"source normalized names")
    d["wing_both"]=d.a.isin(x.index)&d.b.isin(x.index)
    d["mass_both"]=d.a.isin(a.index)&d.b.isin(a.index)
    d["complete"]=d.wing_both&d.mass_both
    w0=weights(d);coverage={"wing_pair_weight":float(w0@d.wing_both),"mass_pair_weight":float(w0@d.mass_both),"joint_pair_weight":float(w0@d.complete)}
    d.to_csv(OUT/(tag+"_all_matched_support.csv"),index=False)
    orig=counts(d);d=d[d.complete].copy()
    if d.empty:return dict(original=orig,coverage=coverage,matched=counts(d),status="NO_MATCH")
    A=trait.loc[d.a];B=trait.loc[d.b]
    ar=A.zAR.to_numpy()-B.zAR.to_numpy();wl=A.zWL.to_numpy()-B.zWL.to_numpy();ma=A.zMass.to_numpy();mb=B.zMass.to_numpy()
    d["dAR"]=abs(ar);d["dWL"]=abs(wl);d["wing"]=np.sqrt((ar**2+wl**2)/2);d["mass_abs"]=abs(ma-mb);d["mass_mean"]=(ma+mb)/2
    d["same_genus"]=(d.genus_a==d.genus_b).astype(float)
    d["genus_pair"]=["|".join(sorted((a,b))) for a,b in zip(d.genus_a,d.genus_b)]
    da,db=np.log(d.degree_a),np.log(d.degree_b)
    d["degree_abs"]=abs(da-db);d["degree_mean"]=(da+db)/2;d["log_co"]=np.log(d.co_parent_count)
    d["geo_j"]=d.co_parent_count/(d.n_a+d.n_b-d.co_parent_count)
    d["log_parent_mean"]=(np.log(d.n_a)+np.log(d.n_b))/2
    d["Y"]=1-d.regional_jaccard;d["full"]=1-d.full_jaccard
    req(np.isfinite(d[BASE+["wing","Y","full"]]).all().all(),"finite features")
    d.to_csv(OUT/(tag+"_matched_pairs.csv"),index=False)
    by=[]
    for (g,r),q in d.groupby(["group","area"]):
        w=q.co_parent_count.to_numpy(float);w/=w.sum()
        by.append(dict(group=g,area=r,wing_distance=float(w@q.wing),wing_squared_distance=float(w@(q.wing**2)),resource_distance=float(w@q.Y),pairs=len(q),pair_incidences=int(q.co_parent_count.sum())))
    z=pd.DataFrame(by);z.to_csv(OUT/(tag+"_matched_area_disparity.csv"),index=False);w=1/z.groupby("group").area.transform("size")/z.group.nunique()
    desc=description(d)
    desc["area_wing_resource_r"]=corr(z.wing_squared_distance,z.resource_distance,w)
    eq=d.copy();eq["co_parent_count"]=1
    desc["equal_pair_area_r"]=description(eq)["raw_r"]
    desc["within_genus"]=description(d[d.same_genus==1])
    return dict(original=orig,coverage=coverage,matched=counts(d),description=desc,transfers={e+"_"+v:transfers(d,e,v) for e in ["regional","conditional_full"] for v in ["region","region_genus"]})
nw=run("new_world");ow=run("old_world")
def recur(design):
    z=[t.get("transfers",{}).get("regional_"+design,{}) for t in [nw,ow]]
    return bool(all(t.get("screen",False) for t in z) and np.sign(z[0]["wing_coefficient_median"])==np.sign(z[1]["wing_coefficient_median"])!=0)
out=dict(stage="MR3",status="COMPUTED",wing_source_species=len(x),reported_mass_species=len(a),joint_source_species=len(trait),new_world=nw,old_world=ow,region_recurrence=recur("region"),strict_recurrence=recur("region_genus"),limits="Mapped co-membership and documented food taxa only, no branch-length phylogeny, measured height, functional equivalence or causal competition. Taxonomic controls only, no p-values; support-limited fits descriptive.")
(OUT/"result.json").write_text(dump(out));print("MR3_RESULT",dump(out),flush=True)
