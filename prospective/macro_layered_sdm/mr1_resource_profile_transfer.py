"""MR1: new held-area profile shape tests using frozen resource support."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x): raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def op(name,pin):
    b=(ROOT/name).read_bytes();req(sha(b)==pin,name+" SHA")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,name+" CRC");return z
def member(z,name):
    hit=[x for x in z.namelist() if x==name or x.endswith("/"+name)]
    req(len(hit)==1,name+" unique");return z.read(hit[0])
def tab(z,name,**kw):return pd.read_csv(io.BytesIO(member(z,name)),**kw)
def close(a,b,m,tol=1e-9):req(np.allclose(a,b,rtol=0,atol=tol),m)
def dump(x):return json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def ridge(a,y,q):
    mu=a.mean(0);sd=a.std(0);k=sd>1e-12
    X=np.c_[np.ones(len(a)),(a[:,k]-mu[k])/sd[k]]
    Z=np.c_[np.ones(len(q)),(q[:,k]-mu[k])/sd[k]]
    reg=np.r_[0,np.full(k.sum(),.05)]
    c=np.linalg.solve(X.T@X/len(a)+np.diag(reg),X.T@y/len(a))
    c2=np.linalg.lstsq(np.vstack([X/np.sqrt(len(a)),np.diag(np.sqrt(reg))]),np.r_[y/np.sqrt(len(a)),np.zeros(len(reg))],rcond=None)[0]
    close(c,c2,"ridge replay",1e-8)
    return Z@c
# Recover original B58G inputs via its pinned loader only, never run prior scoring.
p=Path(__file__).with_name("stage_b58g_resource_geography.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b","original loader")
prefix,sep,_=raw.decode().partition("\ndef run(");req(bool(sep),"loader boundary")
ns={"__name__":"mr1_input_loader","__file__":str(p)};exec(compile(prefix,str(p),"exec"),ns)
# The native atlas independently verified the complete forest profile release.
atlas=op("atlas.zip","61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1")
prof=tab(atlas,"forest_foliage_profiles.csv.gz",compression="gzip").set_index("parent_id")
cols=[f"foliage_mass_{h}_{h+5}m" for h in range(0,80,5)]
req(len(prof)==3774 and prof.index.is_unique,"atlas parents")
req(np.isfinite(prof[cols]).all().all() and (prof[cols]>=0).all().all(),"profile values")
close(prof[cols].sum(1),1,"profile closure",1e-8)
def area_profiles(P,ar):
    req(P.parent_id.is_unique and set(P.parent_id)<=set(prof.index),"exact profile parent coverage")
    q=P[["parent_id","area"]].join(prof[cols],on="parent_id",validate="one_to_one")
    req(set(q.area)==set(ar),"area support")
    V=q.groupby("area")[cols].mean().loc[ar].to_numpy()
    close(V.sum(1),1,"area closure",1e-8)
    return V
nwold=op("b58g.zip","c31f3db90301711f26aa380c14d6b4e22e313035c0fa8c2cc0218b13e864c30a")
nwref=op("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937")
owref=op("b59c.zip","845787004a4ddcad90fe8bfc2446e446cf846ec0978136c838c2c8806406780b")
owprep=op("prepared.zip","91a1ad349c8185155aba6c8db1a341923adc9f191b4ba9f44959dc2a25d05450")
def nw():
    t=tab(nwold,"frugivory_5_native_cells.csv",dtype={"area":str,"level2":str})
    ar=sorted(t.area.unique());sp=sorted(t.bat.unique());Y=t.pivot(index="bat",columns="area",values="mapped_fraction").loc[sp,ar].to_numpy()
    D=ns["D"];P=D[D.area.isin(ar)][["parent_id","area"]].copy()
    E=D[D.area.isin(ar)].groupby("area")[ns["BASE"]].mean().loc[ar].to_numpy()
    G=np.array([ns["l2"][a] for a in ar]).astype(str)
    ref=tab(nwref,"frugivory_primary_predictions.csv",dtype={"area":str,"level2":str}).rename(columns={"mapped_fraction":"Y","strict_food_fraction":"R"})
    folds=sorted(ref.level2.unique())
    lists=ns["L"][(ns["L"].Interaction=="Frugivory")&ns["L"].bat.isin(sp)&~ns["L"].RefCode.isin(ns["unsafe"])]
    plant=ns["areasets"]["native"];rg={r:{str(ns["l2"][a]) for a in aa} for r,aa in ns["refarea"].items()}
    F={}
    for g in folds:
        ban={r for r,v in rg.items() if g in v}|ns["unsafe"]
        ext=lists[~lists.RefCode.isin(ban)]
        req(not any(g in rg.get(r,set()) for r in ext.RefCode),"reference exclusion")
        for s in sp:
            q=ext[ext.bat==s];good=q[(q.status=="matched")&q.accepted_id.isin(plant)]
            ids=set(good.accepted_id);nt=q.plant.nunique();cov=good.plant.nunique()/nt if nt else 0
            if len(ids)>=3 and cov>=.8:F[g,s]=np.array([sum(a in plant[v] for v in ids)/len(ids) for a in ar])
    for i,s in enumerate(sp):
        close(Y[i],[ns["M"][ns["idx"][s],P.loc[P.area==a,"parent_id"].to_numpy(int)].mean() for a in ar],"NW mapped response")
    req((len(sp),len(ar),len(folds),len(F),len(ref))==(14,63,11,152,802),"NW roster")
    return ar,sp,Y,E,G,P,F,ref
def ow():
    s=json.loads(member(owprep,"result.json"))
    req(s["effect_scoring"] is False,"frozen support")
    for n,k in [("features.npz","features_sha256"),("parent_ids.csv","parent_sha256")]:req(sha(member(owprep,n))==s[k],n)
    with np.load(io.BytesIO(member(owprep,"features.npz")),allow_pickle=False) as a:
        ar,sp,G,allg,foldg,E,F0=[a[k].copy() for k in ["areas","species","groups","allgroups","foldgroups","env","foldX"]]
    ar=list(ar.astype(str));sp=list(sp.astype(str));G=G.astype(str);allg=allg.astype(str);foldg=foldg.astype(str)
    P=tab(owprep,"parent_ids.csv",dtype={"area":str})
    F={(g,s):F0[j,i] for g in foldg for j in np.flatnonzero(allg==g) for i,s in enumerate(sp) if np.isfinite(F0[j,i]).all()}
    Y=np.array([[ns["M"][ns["idx"][s],P.loc[P.area==a,"parent_id"].to_numpy(int)].mean() for a in ar] for s in sp])
    ref=tab(owref,"predictions.csv",dtype={"area":str,"level2":str}).rename(columns={"observed":"Y"})
    req((len(sp),len(ar),len(foldg),len(F),len(ref))==(34,62,10,331,1558),"OW roster")
    return ar,sp,Y,E,G,P,F,ref
MODS=["CF","CFR","CFP","CFRP"]
def run(tag,data):
    ar,sp,Y,E,G,P,F,ref=data
    req(E.shape==(len(ar),13) and np.isfinite(E).all(),"original baseline")
    V=area_profiles(P,ar);H=np.sqrt(V)
    ref=ref.set_index(["level2","bat","area"])
    req(ref.index.is_unique,"held row keys")
    rows=[];axes=[];seen=set();audit=0
    for g in sorted(set(k[0] for k in F)):
        tr=G!=g;te=~tr;req(te.sum()>=3 and tr.sum()>=15,"fold support")
        Z=H-H[tr].mean(0)
        _,sv,vt=np.linalg.svd(Z[tr],full_matrices=False)
        req(sv[2]>1e-12,"profile PCA rank")
        Q=Z@vt[:3].T
        axes.append(dict(group=g,loadings=vt[:3].tolist(),explained_fraction=(sv[:3]**2/(sv**2).sum()).tolist()))
        for i,s in enumerate(sp):
            if (g,s) not in F:continue
            R=F[g,s];y=Y[i]
            keys=[(g,s,a) for a in np.array(ar)[te]]
            old=ref.loc[keys]
            close(old.Y,y[te],"held Y");close(old.R,R[te],"held resource fraction")
            if not audit:
                for name,A in [("CF",E),("CFR",np.c_[E,R])]:close(ridge(A[tr],y[tr],A[te]),old[name],"original model audit",1e-8)
                audit=1
            v={}
            for name,A in [("CFP",np.c_[E,Q]),("CFRP",np.c_[E,R,Q])]:
                v[name]=ridge(A[tr],y[tr],A[te])
            for j,k in enumerate(keys):
                req(k not in seen,"duplicate key");seen.add(k)
                rows.append({"group":g,"bat":s,"area":k[2],"Y":float(y[te][j]),"active":bool(np.ptp(y)>1e-12),"CF":float(old.CF.iloc[j]),"CFR":float(old.CFR.iloc[j]),"CFP":float(v["CFP"][j]),"CFRP":float(v["CFRP"][j])})
    req(seen==set(ref.index),"exact prediction support")
    d=pd.DataFrame(rows);d.to_csv(OUT/(tag+"_predictions.csv"),index=False)
    (OUT/(tag+"_profile_axes.json")).write_text(dump(axes))
    for m in MODS:d[m+"_loss"]=(d.Y-d[m])**2
    loss=[m+"_loss" for m in MODS];fold=d.groupby(["group","bat"])[loss].mean().groupby("group").mean()
    fold.to_csv(OUT/(tag+"_fold_losses.csv"))
    def summary(d):
        q=d.groupby(["group","bat"])[loss].mean();f=q.groupby("group").mean();b=q.groupby("bat").mean();out={"rows":len(d),"species":len(b),"folds":len(f),"losses":dict(zip(MODS,f.mean().tolist())),"contrasts":{}}
        for m,n in [("CFP","CFRP"),("CFR","CFRP"),("CF","CFP"),("CF","CFR")]:
            k=m+"_loss";l=n+"_loss";z=f[k]-f[l];mean=float(z.mean());loo=[float(z.drop(g).mean()) for g in z.index] if len(z)>1 else []
            out["contrasts"][m+"_minus_"+n]={"absolute":mean,"relative":mean/float(f[k].mean()) if f[k].mean()>0 else None,"positive_folds":int((z>0).sum()),"positive_species":int((b[k]>b[l]).sum()),"fold_gains":z.to_dict(),"loo_min":min(loo) if loo else None,"screen":bool(mean>0 and (z>0).sum()*3>=2*len(z) and loo and min(loo)>0)}
        return out
    # Conditional readout with original weights, not equalizing new outcome strata.
    d["w"]=1/d.group.nunique()/d.groupby("group").bat.transform("nunique")/d.groupby(["group","bat"]).Y.transform("size")
    close(d.w.sum(),1,"weights")
    strata={}
    for k,s in [("positive",d.Y>0),("zero",d.Y==0)]:
        z=d[s];w=z.w.sum();strata[k]={"rows":len(z),"weight":float(w),"conditional_losses":{m:float((z.w*z[m+"_loss"]).sum()/w) if w>0 else None for m in MODS}}
    a=summary(d);a["active_sensitivity"]=summary(d[d.active]);a["mapped_strata"]=strata;a["PCA_explained_fraction_median"]=np.median([x["explained_fraction"] for x in axes],axis=0).tolist()
    return a
result={"stage":"MR1","status":"COMPUTED","new_world":run("new_world",nw()),"old_world":run("old_world",ow()),"limits":"Exploratory held geographic transfer on fixed mapped-range outcomes, no new p-values, measured foliage not fruit density or bat use; resource predictors horizontal only."}
(OUT/"result.json").write_text(dump(result));print("MR1_RESULT",json.dumps(result,allow_nan=False),flush=True)
