"""MD4I: compare independently measured CT digit ratio at held target taxa.
Not a flight-height or occurrence calibration. All training uses original Castillo values.
"""
import sys,io,zipfile,hashlib,json,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ctzip,prevzip,md1zip,out=map(Path,sys.argv[1:5])
out.mkdir(parents=True,exist_ok=True)
base=Path(__file__).resolve().parent.parent/"all_pair_layer_transfer"
def sha(b):return hashlib.sha256(b).hexdigest()
def gitsha(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def pin(p,h):
    assert gitsha(p.read_bytes())==h,(str(p),gitsha(p.read_bytes()),h)
    return p
def archive(p,h):
    assert sha(p.read_bytes())==h,(p,h)
    z=zipfile.ZipFile(p);assert z.testzip() is None
    return z
with archive(ctzip,"65a79771c604491f18a251f7e6451ba0131c016bc57e354a9b67cc5984fff19f") as z:
    receipt=json.loads(z.read("receipt.json"))
    for f in receipt["files"]:
        b=z.read("source/"+f["name"]);assert sha(b)==f["sha256"] and gitsha(b)==f["git_blob"]
    with np.load(io.BytesIO(z.read("handwing.npz"))) as a:
        names=a["names"];hand=a["values"]
    ct=pd.read_csv(z.open("source/Bat_CT_process_list_Andrew_only_upload_copy.csv"))
    eco=pd.read_csv(z.open("source/Bat_eco_metadata.csv"))
assert hand.shape==(18,2,111) and len(set(names))==111
A=pd.DataFrame({"species":names,"ct_d3":hand[11,1],"ct_d5":hand[17,1]})
ct["species"]=ct.Genus+"_"+ct.Species;eco["species_eco"]=eco.Genus+"_"+eco.Species
m=ct.merge(eco[["Name","species_eco","Family"]].rename(columns={"Family":"family_eco"}),on="Name",how="left",validate="one_to_one")
a=A.merge(m,on="species",validate="one_to_one")
a=a.loc[a.species.eq(a.species_eco)&a.Family.eq(a.family_eco)].copy()
assert len(a)==98
a["species"]=a.species.str.lower();assert a.species.is_unique
a["ct_ratio"]=np.log(a.ct_d3/a.ct_d5);assert np.isfinite(a.ct_ratio).all()
C=pd.read_csv(pin(base/"wing_convergence/castillo2020_table1_means.csv","dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"))
assert len(C)==97 and C.species.is_unique
C=C.loc[C.flag.eq("ok")].copy();assert len(C)==88
C["FL_log"]=np.log(C.FL);C["D3_FL"]=np.log(C.LD3/C.FL);C["D5_FL"]=np.log(C.LD5/C.FL)
C["ratio"]=np.log(C.LD3/C.LD5);assert np.isfinite(C[["FL_log","D3_FL","D5_FL","ratio"]]).all().all()
cross=C.merge(a[["species","ct_d3","ct_d5","ct_ratio","Lifestage"]],on="species",validate="one_to_one")
assert len(cross)==17 and cross.Lifestage.str.lower().eq("adult").all()
with archive(prevzip,"540cbb07c3b3f84fa8476657343ed9add42427f7a1c7ffa515bc2466bcb5777a") as z:
    previous=pd.read_csv(z.open("cross_source_digits.csv"))
check=cross.merge(previous,left_on="species",right_on="match",validate="one_to_one")
assert len(check)==17
assert np.max(abs(check.ct_d3-check.D3))<1e-9 and np.max(abs(check.ct_d5-check.D5))<1e-9
ct_ratio=cross.set_index("species").ct_ratio
with archive(md1zip,"00bff88d72c8059ba55b59dacbf88b2a508163822a4f6856900e1a617bc1f516") as z:
    md1=pd.read_csv(z.open("training_observations.csv"))
mdcommon=md1.loc[md1.species.isin(ct_ratio.index)]
assert (len(md1),md1.species.nunique(),md1.forest.nunique())==(57,22,6)
assert (len(mdcommon),mdcommon.species.nunique())==(13,5)
F=pd.read_csv(pin(base/"field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"))
with np.load(pin(base/"node_ages.npz","f94a6f2547711512d8191e69861d331936bfc12a")) as z:
    names=list(z["names"]);ages=z["ages_ma"]
assert len(ages)==20
K=pd.DataFrame((1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0),index=names,columns=names)
R={"status":"START","protocol":"779fa74b871847668400a5b5c599916d6977b7cd",
   "source_hashes":{"ct":sha(ctzip.read_bytes()),"ct_bridge":sha(prevzip.read_bytes()),"md1":sha(md1zip.read_bytes())},
   "anatomy":{"common_species":len(cross),"rho":float(spearmanr(cross.ratio,cross.ct_ratio).statistic),
              "median_abs_log_ratio_difference":float(np.median(abs(cross.ratio-cross.ct_ratio)))},
   "md1_support":{"panels":len(md1),"species":md1.species.nunique(),"forests":md1.forest.nunique(),
       "common_panels":len(mdcommon),"common_species":mdcommon.species.nunique(),
       "common_forests":mdcommon.forest.nunique(),
       "per_forest":{f:{"panels":len(g),"species":g.species.nunique()} for f,g in mdcommon.groupby("forest")}},
   "scenarios":{},"multiheight_refit":False,"occupancy_gate":False}
audit={"n_fits":0,"ridge_replay":0.,"kernel_replay":0.,"prediction_replay":0.,"swap_algebra":0.}
pairs=[];folds=[];stops=[]
def genus(s):return s.split("_")[0]
def supported(f):return f.loc[f.groupby(["forest","condition"]).species.transform("size")>=2].copy()
features={"K":[],"B":["FL_log"],"R":["FL_log","ratio"],"F":["FL_log","D3_FL","D5_FL"]}
def run(tag,cutoff,vouchers):
    T=C.loc[C.n>=vouchers].set_index("species")
    f=F.loc[F.method.eq("capture")&F.forest.ne("PedrasGrandes")&F.tree_match&
        F.records.ge(cutoff)&F.species.eq(F.source_species)&F.species.isin(T.index)&F.species.isin(names)].copy()
    assert np.isfinite(f[["low","high","records"]]).all().all() and (f[["low","high"]]>=0).all().all()
    assert f.records.eq(f.low+f.high).all() and not f.duplicated(["forest","condition","species"]).any()
    f=supported(f);f["y"]=np.log((f.high+.5)/(f.low+.5));f["genus"]=f.species.map(genus)
    target=supported(f.loc[f.species.isin(ct_ratio.index)])
    spp=sorted(f.species.unique())
    k=K.loc[spp,spp].values+1e-8*np.eye(len(spp))
    L=np.linalg.cholesky(k);audit["kernel_replay"]=max(audit["kernel_replay"],float(abs(L@L.T-k).max()))
    traits=T.loc[spp];idx={s:i for i,s in enumerate(spp)}
    rec={"donor_pool_rows":len(f),"donor_pool_species":f.species.nunique(),"donor_pool_forests":f.forest.nunique(),
         "candidate_target_rows":len(target),"candidate_target_species":target.species.nunique(),"candidate_target_forests":target.forest.nunique(),
         "target_forests":{ff:sorted(g.species.unique()) for ff,g in target.groupby("forest")},"splits":{}}
    for split in ["forest","species","genus"]:
        good=[];scored=set()
        for forest,te in target.groupby("forest"):
            tr=f.loc[f.forest.ne(forest)].copy()
            if split!="forest":tr=tr.loc[~tr[split].isin(te[split])]
            tr=supported(tr)
            support={"scenario":tag,"split":split,"forest":forest,"train_rows":len(tr),"train_species":tr.species.nunique(),
                "train_forests":tr.forest.nunique(),"train_genera":tr.genus.nunique(),"test_rows":len(te),"test_species":te.species.nunique()}
            if tr.forest.nunique()<3 or tr.species.nunique()<8 or tr.genus.nunique()<3:
                stops.append(support);continue
            assert forest not in set(tr.forest)
            if split!="forest":assert set(tr[split]).isdisjoint(te[split])
            donors=sorted(tr.species.unique())
            predictions={"Z":dict.fromkeys(spp,0.)}
            coeff={}
            for model,cols in features.items():
                vals=traits[cols].to_numpy(float)
                donor=traits.loc[donors,cols]
                mu=donor.mean().to_numpy();sd=donor.std(ddof=0).to_numpy(copy=True);sd[sd<1e-12]=1.
                X=np.c_[L,(vals-mu)/sd]
                Xc=[];yc=[];weights=[]
                for ff,fr in tr.groupby("forest"):
                    for _,g in fr.groupby("condition"):
                        xx=X[[idx[s] for s in g.species]];yy=g.y.to_numpy()
                        w=len(tr)/(tr.forest.nunique()*fr.condition.nunique()*len(g))
                        Xc.append(xx-xx.mean(0));yc.append(yy-yy.mean());weights.extend([w]*len(g))
                Q=np.vstack(Xc);y=np.concatenate(yc);w=np.asarray(weights)
                assert abs(w.sum()-len(tr))<1e-8
                pen=np.eye(X.shape[1])
                beta=np.linalg.solve(Q.T@(w[:,None]*Q)+pen,Q.T@(w*y))
                beta2=np.linalg.lstsq(np.vstack([Q*np.sqrt(w)[:,None],pen]),np.r_[y*np.sqrt(w),np.zeros(len(beta))],rcond=None)[0]
                audit["ridge_replay"]=max(audit["ridge_replay"],float(abs(beta-beta2).max()))
                pred=X@beta;predictions[model]=dict(zip(spp,pred));audit["n_fits"]+=1
                coeff[model]={c:float(beta[len(spp)+i]/sd[i]) for i,c in enumerate(cols)}
                if model=="R":
                    xx=X.copy()
                    for s in te.species.unique():xx[idx[s],-1]=(ct_ratio.loc[s]-mu[-1])/sd[-1]
                    px=xx@beta
                    predictions["X"]=dict(zip(spp,px))
                    for s in te.species.unique():
                        err=px[idx[s]]-pred[idx[s]]-coeff["R"]["ratio"]*(ct_ratio.loc[s]-traits.loc[s,"ratio"])
                        audit["swap_algebra"]=max(audit["swap_algebra"],abs(float(err)))
            pp=[]
            for cond,g in te.groupby("condition"):
                for u,v in itertools.combinations(g.sort_values("species").itertuples(),2):
                    y=float(v.y-u.y)
                    for model,p in predictions.items():
                        yhat=float(p[v.species]-p[u.species])
                        rank=.5 if abs(y)<1e-10 or abs(yhat)<1e-10 else float(y*yhat>0)
                        q={"scenario":tag,"split":split,"forest":forest,"condition":cond,"a":u.species,"b":v.species,
                           "model":model,"observed":y,"predicted":yhat,"abs_error":abs(y-yhat),"rank":rank}
                        pp.append(q);pairs.append(q)
            P=pd.DataFrame(pp)
            loss=P.groupby(["model","condition"])[["abs_error","rank"]].mean().groupby("model").mean()
            row={**support,"pairs":int(len(P)/len(predictions)),"mae":loss.abs_error.to_dict(),"rank":loss["rank"].to_dict(),"coefficients":coeff}
            good.append(row);folds.append(row);scored.update(te.species)
        if not good:
            rec["splits"][split]={"forests":0,"scored_species":0,"support_stops":len([s for s in stops if s["scenario"]==tag and s["split"]==split]),"gate":False}
            continue
        D=pd.DataFrame([g["mae"] for g in good],index=[g["forest"] for g in good])
        rank=pd.DataFrame([g["rank"] for g in good]).mean()
        mean=D.mean()
        contrast={}
        for new,old in [("R","B"),("X","B"),("X","R"),("F","B")]:
            delta=D[old]-D[new]
            loo=[float(delta.drop(i).mean()) for i in delta.index] if len(delta)>1 else []
            contrast[new+"-"+old]={"mae_gain":float(delta.mean()),"gain_pct":float(100*delta.mean()/mean[old]),
                                   "wins":int((delta>1e-12).sum()),"leave_one_forest_gain_range":[min(loo),max(loo)] if loo else None,
                                   "per_forest_gain":delta.to_dict()}
        gate=len(good)>=5 and len(scored)>=8
        for k in ["R-B","X-B"]:
            c=contrast[k];gate=gate and c["mae_gain"]>0 and c["wins"]>len(good)/2 and c["leave_one_forest_gain_range"] is not None and c["leave_one_forest_gain_range"][0]>0
        rec["splits"][split]={"forests":len(good),"scored_species":len(scored),"species":sorted(scored),
            "pairs":sum(g["pairs"] for g in good),"mae":mean.to_dict(),"rank":rank.to_dict(),"contrasts":contrast,
            "gate":bool(gate),"per_forest":good,"support_stops":len([s for s in stops if s["scenario"]==tag and s["split"]==split])}
    return rec
for tag,n,v in [("primary",5,1),("records10",10,1),("vouchers2",5,2)]:
    R["scenarios"][tag]=run(tag,n,v)
    print("MD4I",tag,json.dumps({k:{q:v for q,v in s.items() if q!="per_forest"} for k,s in R["scenarios"][tag]["splits"].items()},allow_nan=False),flush=True)
P=pd.DataFrame(pairs);Q=pd.DataFrame(folds)
for row in folds:
    g=P[(P.scenario==row["scenario"])&(P.split==row["split"])&(P.forest==row["forest"])]
    assert len(g)==6*row["pairs"]
    err=abs(g.observed-g.predicted)
    audit["prediction_replay"]=max(audit["prediction_replay"],float(abs(err-g.abs_error).max()))
    s=g.groupby(["model","condition"]).abs_error.mean().groupby("model").mean()
    audit["prediction_replay"]=max(audit["prediction_replay"],max(abs(s[k]-v) for k,v in row["mae"].items()))
assert max(audit[k] for k in ["ridge_replay","kernel_replay","prediction_replay","swap_algebra"])<1e-9
R["status"]="MEASUREMENT_TRANSFER_COMPLETE";R["primary_gate"]=R["scenarios"]["primary"]["splits"]["genus"]["gate"]
R["audit"]=audit;R["support_stops"]=stops
P.to_csv(out/"held_pairs.csv",index=False)
pd.DataFrame(stops).to_csv(out/"support_stops.csv",index=False)
cross[["species","LD3","LD5","ct_d3","ct_d5","ratio","ct_ratio"]].to_csv(out/"measurement_crosswalk.csv",index=False)
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4I_COMPLETE",json.dumps({"primary_gate":R["primary_gate"],"audit":audit,"md1":R["md1_support"]}),flush=True)
