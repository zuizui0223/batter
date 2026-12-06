"""MD4J: CT-only captured-layer transfer. Not true vertical occupancy or flight height."""
import sys,io,zipfile,hashlib,json,itertools
from pathlib import Path
import numpy as np
import pandas as pd
ctzip,oldzip,out=map(Path,sys.argv[1:4])
out.mkdir(parents=True,exist_ok=True)
base=Path(__file__).resolve().parent.parent/"all_pair_layer_transfer"
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def pin(p,h):
    assert gitsha(p.read_bytes())==h,(p,gitsha(p.read_bytes()),h)
    return p
def archive(p,h):
    assert sha(p.read_bytes())==h,(p,h)
    z=zipfile.ZipFile(p);assert z.testzip() is None;return z
with archive(ctzip,"65a79771c604491f18a251f7e6451ba0131c016bc57e354a9b67cc5984fff19f") as z:
    rec=json.loads(z.read("receipt.json"))
    for f in rec["files"]:
        b=z.read("source/"+f["name"]);assert sha(b)==f["sha256"] and gitsha(b)==f["git_blob"]
    with np.load(io.BytesIO(z.read("handwing.npz")),allow_pickle=False) as a:
        hand=a["values"];names=a["names"]
    with np.load(io.BytesIO(z.read("radius.npz")),allow_pickle=False) as a:
        rad=a["values"];assert np.array_equal(names,a["names"])
    ct=pd.read_csv(z.open("source/Bat_CT_process_list_Andrew_only_upload_copy.csv"))
    eco=pd.read_csv(z.open("source/Bat_eco_metadata.csv"))
assert hand.shape==(18,2,111) and rad.shape==(63,3,111)
assert np.isfinite(hand).all() and np.isfinite(rad).all() and len(set(names))==111
def radius(a):return np.linalg.norm(a[:6].mean(0)-a[7:14].mean(0),axis=0)
def radius_alt(a):return np.linalg.norm(a[0]-a[[12,13]].mean(0),axis=0)
A=pd.DataFrame({"species":names,"D3":hand[11,1],"D5":hand[17,1],"R":radius(rad),"Ralt":radius_alt(rad)})
assert (A[["D3","D5","R","Ralt"]]>0).all().all()
ct["species"]=ct.Genus+"_"+ct.Species;eco["species_eco"]=eco.Genus+"_"+eco.Species
m=ct.merge(eco[["Name","species_eco","Family"]].rename(columns={"Family":"family_eco"}),on="Name",how="left",validate="one_to_one")
T=A.merge(m,on="species",validate="one_to_one")
T=T.loc[T.species.eq(T.species_eco)&T.Family.eq(T.family_eco)].copy()
assert len(T)==98
T["species"]=T.species.str.lower();assert T.species.is_unique
T["adult"]=T.Lifestage.str.lower().eq("adult")
C=pd.read_csv(pin(base/"wing_convergence/castillo2020_table1_means.csv","dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"))
assert len(C)==97 and C.species.is_unique
shared=set(C.loc[C.flag.eq("ok"),"species"]);assert len(shared)==88
T["status"]=np.where(T.species.isin(shared),"shared",np.where(T.species.isin(C.species),"flagged_prior","absent_prior"))
T["novel"]=T.status.ne("shared")
assert sum(~T.novel)==17
T=T.set_index("species").sort_index()
F=pd.read_csv(pin(base/"field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"))
with np.load(pin(base/"node_ages.npz","f94a6f2547711512d8191e69861d331936bfc12a"),allow_pickle=False) as z:
    names=list(z["names"]);ages=z["ages_ma"]
assert len(ages)==20
K=pd.DataFrame((1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0),index=names,columns=names)
with archive(oldzip,"a2ccaecbe023ba5d61d50c62ad5d56ab34cf2c1c982e4a3d3000764f5bd75e0b") as z:
    old=json.loads(z.read("result.json"))
    prev=pd.read_csv(z.open("measurement_crosswalk.csv"))
assert old["primary_gate"] and len(prev)==17
assert set(prev.species)==set(T.index[~T.novel])
assert np.max(abs(T.loc[prev.species,"D3"].values-prev.ct_d3))<1e-9
assert np.max(abs(T.loc[prev.species,"D5"].values-prev.ct_d5))<1e-9
def supported(f):
    return f.loc[f.groupby(["forest","condition"]).species.transform("size")>=2].copy()
def genus(s):return s.split("_")[0]
def census(cut=5,adult=False,nonptero=False):
    elig=T.index
    if adult:elig=T.index[T.adult]
    if nonptero:elig=elig.intersection(T.index[T.Family.ne("Pteropodidae")])
    f=F.loc[F.method.eq("capture")&F.forest.ne("PedrasGrandes")&F.tree_match&
        F.records.ge(cut)&F.species.eq(F.source_species)&F.species.isin(elig)&F.species.isin(names)].copy()
    assert np.isfinite(f[["low","high","records"]]).all().all() and (f[["low","high"]]>=0).all().all()
    assert f.records.eq(f.low+f.high).all() and not f.duplicated(["forest","condition","species"]).any()
    f=supported(f)
    f["y"]=np.log((f.high+.5)/(f.low+.5));f["genus"]=f.species.map(genus)
    f["novel"]=f.species.map(T.novel)
    return f
f0=census()
assert (len(f0),f0.species.nunique(),f0.forest.nunique(),f0.loc[f0.novel,"species"].nunique())==(36,18,9,9)
fcommon=supported(f0.loc[~f0.novel])
pr=old["scenarios"]["primary"]
assert (len(fcommon),fcommon.species.nunique(),fcommon.forest.nunique())==(pr["candidate_target_rows"],pr["candidate_target_species"],pr["candidate_target_forests"])
assert {k:sorted(g.species.unique()) for k,g in fcommon.groupby("forest")}==pr["target_forests"]
R={"status":"START","protocol":"5be54eca9f9016797fa069a8b0d8ba0bbe1f6b33","ct_roster":len(T),"shared_ct_roster":17,
   "source_hashes":{"ct":sha(ctzip.read_bytes()),"md4i":sha(oldzip.read_bytes())},"scenarios":{},"seven_band_refit":False,"occupancy_gate":False}
audit={"n_fits":0,"ridge_replay":0.,"kernel_replay":0.,"pair_replay":0.,"aggregate_replay":0.}
folds=[];preds=[];support=[]
models=["Z","K","B","T","D","S"]
def summarize(p,split,tag,subset):
    if subset=="novel_any":q=p.loc[p.kind.ne("shared")]
    elif subset=="all":q=p
    elif subset in ["novel_both","mixed","shared"]:q=p.loc[p.kind.eq(subset)]
    else:raise ValueError(subset)
    if q.empty:return {"forests":0,"novel_species":0,"pairs":0,"gate":False}
    scored=q.loc[q.model.eq("Z")]
    nov=set(scored.a[scored.a_novel])|set(scored.b[scored.b_novel])
    taxa=set(scored.a)|set(scored.b)
    g=q.groupby(["forest","model","condition"])[["ae","rank"]].mean().groupby(["forest","model"]).mean().reset_index()
    d=g.pivot(index="forest",columns="model",values="ae");rank=g.pivot(index="forest",columns="model",values="rank")
    assert d.notna().all().all() and set(d.columns)==set(models)
    mean=d.mean();contrasts={}
    for new,old in [("T","B"),("D","B"),("S","B"),("D","T"),("B","K")]:
        delta=d[old]-d[new];loo=[float(delta.drop(i).mean()) for i in delta.index] if len(delta)>1 else []
        contrasts[new+"-"+old]={"gain":float(delta.mean()),"gain_pct":float(100*delta.mean()/mean[old]) if mean[old]>0 else None,
            "wins":int((delta>1e-12).sum()),"loo_range":[min(loo),max(loo)] if loo else None,"by_forest":delta.to_dict()}
    c=contrasts["T-B"]
    gate=len(d)>=5 and len(nov)>=8 and c["gain"]>0 and c["wins"]>len(d)/2 and c["loo_range"] is not None and c["loo_range"][0]>0
    region={}
    for label in ["Asia","Neotropics"]:
        sel=[f for f in d.index if (f in ["Makiling","Palanan"])==(label=="Asia")]
        if sel:region[label]={"forests":len(sel),"mae":d.loc[sel].mean().to_dict()}
    return {"forests":len(d),"novel_species":len(nov),"novel_names":sorted(nov),"taxa":len(taxa),"pairs":len(scored),
        "mae":mean.to_dict(),"rank":rank.mean().to_dict(),"contrasts":contrasts,"forest_mae":d.to_dict("index"),
        "forest_rank":rank.to_dict("index"),"region":region,"gate":bool(gate)}
def run(tag,cut=5,adult=False,nonptero=False,alt=False,shared_train=False):
    f=census(cut,adult,nonptero)
    spp=sorted(f.species.unique());idx={s:i for i,s in enumerate(spp)}
    k=K.loc[spp,spp].values+1e-8*np.eye(len(spp));L=np.linalg.cholesky(k)
    audit["kernel_replay"]=max(audit["kernel_replay"],float(abs(L@L.T-k).max()))
    a=T.loc[spp].copy();r=a.Ralt if alt else a.R
    a["size"]=np.log(r);a["ratio"]=np.log(a.D3/a.D5)
    a["d3rel"]=np.log(a.D3/r);a["d5rel"]=np.log(a.D5/r)
    a["joint"]=.5*(a.d3rel+a.d5rel)
    assert np.max(abs(a.ratio-a.d3rel+a.d5rel))<1e-12
    features={"K":[],"B":["size"],"T":["size","ratio"],"D":["size","d3rel","d5rel"],"S":["size","joint"]}
    rec={"rows":len(f),"taxa":len(spp),"forests":f.forest.nunique(),"novel_names":sorted(f.loc[f.novel,"species"].unique()),
        "novel_status":{s:T.loc[s,"status"] for s in spp if T.loc[s,"novel"]},"splits":{}}
    for split in ["forest","species","genus"]:
        if shared_train and split!="genus":continue
        pp=[];good=[]
        for forest,te in f.groupby("forest"):
            tr=f.loc[f.forest.ne(forest)].copy()
            if shared_train:tr=tr.loc[~tr.novel]
            if split!="forest":tr=tr.loc[~tr[split].isin(te[split])]
            tr=supported(tr)
            sup={"scenario":tag,"split":split,"forest":forest,"train_rows":len(tr),"train_forests":tr.forest.nunique(),
                "train_species":tr.species.nunique(),"train_genera":tr.genus.nunique(),"test_rows":len(te),
                "test_species":te.species.nunique(),"test_novel":te.loc[te.novel,"species"].nunique()}
            sup["admitted"]=bool(sup["train_forests"]>=3 and sup["train_species"]>=8 and sup["train_genera"]>=3)
            support.append(sup)
            if not sup["admitted"]:continue
            good.append(sup)
            assert forest not in set(tr.forest)
            if split!="forest":assert set(tr[split]).isdisjoint(te[split])
            if shared_train:assert not tr.novel.any()
            donors=sorted(tr.species.unique())
            estimates={"Z":dict.fromkeys(spp,0.)};coef={}
            for model,cols in features.items():
                donor=a.loc[donors,cols]
                mu=donor.mean().to_numpy();sd=donor.std(ddof=0).to_numpy(copy=True);sd[sd<1e-12]=1.
                X=np.c_[L,(a[cols].to_numpy()-mu)/sd];xc=[];yc=[];ww=[]
                for ff,fr in tr.groupby("forest"):
                    for _,g in fr.groupby("condition"):
                        xx=X[[idx[s] for s in g.species]];yy=g.y.to_numpy()
                        xc.append(xx-xx.mean(0));yc.append(yy-yy.mean())
                        w=len(tr)/(tr.forest.nunique()*fr.condition.nunique()*len(g));ww.extend([w]*len(g))
                Q=np.vstack(xc);y=np.concatenate(yc);w=np.array(ww)
                assert abs(w.sum()-len(tr))<1e-9
                I=np.eye(Q.shape[1]);beta=np.linalg.solve(Q.T@(w[:,None]*Q)+I,Q.T@(w*y))
                beta2=np.linalg.lstsq(np.vstack([Q*np.sqrt(w)[:,None],I]),np.r_[y*np.sqrt(w),np.zeros(len(beta))],rcond=None)[0]
                audit["ridge_replay"]=max(audit["ridge_replay"],float(abs(beta-beta2).max()));audit["n_fits"]+=1
                estimates[model]=dict(zip(spp,X@beta))
                coef[model]={c:float(beta[len(spp)+i]/sd[i]) for i,c in enumerate(cols)}
            folds.append({**sup,"coefficients":coef})
            for cond,g in te.groupby("condition"):
                for u,v in itertools.combinations(g.sort_values("species").itertuples(),2):
                    y=float(v.y-u.y);kind="novel_both" if u.novel and v.novel else "mixed" if u.novel or v.novel else "shared"
                    for model,p in estimates.items():
                        yp=float(p[v.species]-p[u.species]);rank=.5 if abs(y)<1e-10 or abs(yp)<1e-10 else float(y*yp>0)
                        pp.append({"scenario":tag,"split":split,"forest":forest,"condition":cond,"a":u.species,"b":v.species,
                            "a_novel":bool(u.novel),"b_novel":bool(v.novel),"kind":kind,"model":model,"observed":y,
                            "predicted":yp,"ae":abs(y-yp),"rank":rank})
        result={"admitted_forests":len(good),"candidate_forests":f.forest.nunique()}
        if pp:
            P=pd.DataFrame(pp);preds.extend(pp)
            for subset in ["all","novel_any","shared","novel_both","mixed"]:
                result[subset]=summarize(P,split,tag,subset)
            result["ratio_slopes"]={v["forest"]:v["coefficients"]["T"]["ratio"] for v in folds if v["scenario"]==tag and v["split"]==split}
        else:
            for subset in ["all","novel_any","shared","novel_both","mixed"]:
                result[subset]={"forests":0,"novel_species":0,"pairs":0,"gate":False}
        rec["splits"][split]=result
    return rec
for tag,kw in [("primary",{}),("adults",{"adult":True}),("records10",{"cut":10}),("alternate_radius",{"alt":True}),
                ("non_pteropodid",{"nonptero":True}),("shared_donors",{"shared_train":True})]:
    R["scenarios"][tag]=run(tag,**kw)
    s=R["scenarios"][tag]["splits"]["genus"]
    print("MD4J",tag,json.dumps({k:{q:v for q,v in d.items() if q not in ["forest_mae","forest_rank","region"]} for k,d in s.items() if k in ["all","novel_any"]},allow_nan=False),flush=True)
p=R["scenarios"]["primary"]["splits"]["genus"]
R["primary_gate"]=p["novel_any"]["gate"]
R["strong_gate"]=all(R["scenarios"][tag]["splits"]["genus"]["novel_any"]["gate"] for tag in ["primary","adults","records10","alternate_radius"])
P=pd.DataFrame(preds)
assert not P.duplicated(["scenario","split","forest","condition","a","b","model"]).any()
audit["pair_replay"]=float(abs(abs(P.observed-P.predicted)-P.ae).max())
for (tag,split),g in P.groupby(["scenario","split"]):
    for sub in ["all","novel_any","shared","novel_both","mixed"]:
        a=summarize(g,split,tag,sub);b=R["scenarios"][tag]["splits"][split][sub]
        assert a["pairs"]==b["pairs"]
        for model,x in a.get("mae",{}).items():audit["aggregate_replay"]=max(audit["aggregate_replay"],abs(x-b["mae"][model]))
assert max(audit[k] for k in ["kernel_replay","ridge_replay","pair_replay","aggregate_replay"])<1e-9
R["status"]="CT_ONLY_TRANSFER_COMPLETE";R["audit"]=audit;R["support"]=support;R["folds"]=folds
P.to_csv(out/"held_pairs.csv",index=False);pd.DataFrame(support).to_csv(out/"fold_support.csv",index=False)
T[["Family","Genus","adult","D3","D5","R","Ralt","status","novel"]].reset_index().to_csv(out/"ct_traits.csv",index=False)
f0[["forest","condition","species","low","high","records","y","genus","novel"]].to_csv(out/"field_cohort.csv",index=False)
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4J_COMPLETE",json.dumps({"gate":R["primary_gate"],"strong_gate":R["strong_gate"],"audit":audit},allow_nan=False))
