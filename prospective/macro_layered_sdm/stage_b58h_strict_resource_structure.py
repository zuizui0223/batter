"""B58H whole-level2 reference exclusion and conditional structural predictions.
Uses exact B58G inputs and fixed B58G cohort. No H1/H2 rescue or local-height inference."""
import hashlib,io,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

# Execute verified B58G source loader and helpers only, never its run() or scoring.
p=Path(__file__).with_name("stage_b58g_resource_geography.py")
raw=p.read_bytes()
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b"
prefix,sep,_=raw.decode().partition("\ndef run(")
assert sep and "out={\"stage\":\"B58G" not in prefix
exec(compile(prefix,str(p),"exec"),globals())
Zold=loadz("b58g.zip","c31f3db90301711f26aa380c14d6b4e22e313035c0fa8c2cc0218b13e864c30a",["result.json","frugivory_5_native_cells.csv","nectarivory_10_native_cells.csv"])
old=json.loads(Zold["result.json"])
require(all(a in l2 for v in refarea.values() for a in v),"all reference area level2")
refgroups={r:{l2[a] for a in aa} for r,aa in refarea.items()}
F=BASE.index("within_entropy")
C=[j for j in range(len(BASE)) if j!=F]
def same(a,b,msg,tol=1e-10):require(np.allclose(a,b,rtol=tol,atol=tol),msg)
def exactnull(X,Y,group):
    pools=[np.flatnonzero(group==g) for g in sorted(set(group))]
    pools=[p for p in pools if len(p)>1 and np.max(np.ptp(X[p],axis=0))>1e-12]
    obs=stat(X,Y);n=math.prod(math.factorial(len(p)) for p in pools)
    if obs is None:return {"status":"STOP","reason":"constant residual","assignments":n}
    if n<=100000:
        v=[]
        for pp in itertools.product(*(itertools.permutations(p) for p in pools)):
            ix=np.arange(len(X))
            for p,q in zip(pools,pp):ix[p]=q
            v.append(stat(X[ix],Y))
        method="exact";seen=n
    else:
        rng=np.random.default_rng(SEED);v=[];unique=set()
        for _ in range(DRAWS):
            ix=np.arange(len(X))
            for p in pools:ix[p]=rng.permutation(p)
            unique.add(sha(ix.tobytes()));v.append(stat(X[ix],Y))
        method="monte_carlo";seen=len(unique)
    a=np.array(v);mu=a.mean();sd=a.std();ok=sd>1e-12 and n>1
    p0=None
    if ok:
        hits=int((abs(a-mu)>=abs(obs-mu)-1e-12).sum())
        p0=hits/len(a) if method=="exact" else (1+hits)/(len(a)+1)
    return {"status":"PASS" if ok else "DEGENERATE","method":method,"assignments":n,"draws":len(a),
            "distinct_index_assignments":seen,"movable_species":sum(map(len,pools)),"groups":len(pools),
            "observed":obs,"null_mean":float(mu),"null_ci95":np.quantile(a,[.025,.975]).tolist(),"p":p0,
            "resolution_warning":n<20}
def summarize_cv(rows,modelkeys):
    out={}
    if not rows:return {"status":"EMPTY"}
    tab=pd.DataFrame(rows);fold=tab.groupby("level2")[modelkeys].mean();species=tab.groupby("bat")[modelkeys].mean()
    for k in modelkeys:out[k]=float(fold[k].mean())
    out["folds"]=len(fold);out["species"]=len(species);out["pairs"]=len(rows)
    out["gains"]={}
    for lo,hi in [("CF","CFR"),("CF","CF_oldR"),("CF","CF_background"),("C","CF"),("CR","CFR"),("C","CR"),("CF_background","CFR")]:
        if lo not in fold or hi not in fold:continue
        dd=fold[lo]-fold[hi];ss=species[lo]-species[hi]
        out["gains"][lo+"_minus_"+hi]={"mean":float(dd.mean()),"positive_folds":int((dd>0).sum()),"positive_species":int((ss>0).sum()),
            "fold_values":dd.to_dict(),"species_values":ss.to_dict()}
    return out
def partial_slopes(X,Y,E):
    # Per-species conditional partial standardized F slopes, on identical areas.
    rows=[]
    for i in range(len(Y)):
        y=Y[i];ys=y.std()
        z=E.copy();sd=z.std(0)
        if ys<=1e-12 or (sd<=1e-12).any():rows.append({"status":"CONSTANT"});continue
        z=(z-z.mean(0))/sd; y=(y-y.mean())/ys
        a=np.c_[np.ones(len(y)),z];rr=X[i]
        if rr.std()<=1e-12:rows.append({"status":"CONSTANT_RESOURCE"});continue
        full=np.c_[a,(rr-rr.mean())/rr.std()]
        if np.linalg.matrix_rank(a)!=a.shape[1] or np.linalg.matrix_rank(full)!=full.shape[1]:
            rows.append({"status":"RANK_STOP"});continue
        co=np.linalg.lstsq(a,y,rcond=None)[0];cf=np.linalg.lstsq(full,y,rcond=None)[0]
        rows.append({"status":"PASS","F_without_R":float(co[F+1]),"F_given_R":float(cf[F+1]),"R_given_F":float(cf[-1])})
    return rows

def run_h(typ,setting,filename):
    ref=old["arms"][typ][setting];require(ref["status"]=="COMPUTED","original scored cohort")
    table=csv(Zold[filename],dtype={"area":str,"level2":str},keep_default_na=False)
    ar=sorted(table.area.unique());sp=sorted(table.bat.unique())
    require(len(ar)==ref["areas"] and len(sp)==ref["bats"] and len(table)==len(ar)*len(sp),"fixed old balanced roster")
    def matrix(n):return table.pivot(index="bat",columns="area",values=n).loc[sp,ar].to_numpy(float)
    X0=matrix("food_fraction");Y=matrix("mapped_fraction")
    geo=D[D.area.isin(ar)].groupby("area")[BASE].mean().loc[ar].to_numpy()
    E,es=standard(geo);require(es["rank"]==es["columns"] and es["residual_df"]>=10,"original design")
    gg=np.array([l2[a] for a in ar]);tax=gen[[idx[s] for s in sp]]
    require(np.array_equal(gg,table.drop_duplicates("area").set_index("area").loc[ar,"level2"]),"area keys")
    for j,area in enumerate(ar):
        pi=D.loc[D.area==area,"parent_id"].to_numpy(int)
        same(Y[:,j],M[[idx[s] for s in sp]][:,pi].mean(1),"original mapped fractions")
    same(stat(project(X0,E),project(Y,E)),ref["residual_correlation"],"old correlation replay")
    cv0=crossval(X0,Y,geo,gg)
    same([cv0["baseline"],cv0["full"]],[ref["cv"]["baseline"],ref["cv"]["full"]],"old CV replay")
    folds=[str(x["level2"]) for x in ref["cv"]["folds"]]
    require(folds==[str(x["level2"]) for x in cv0["folds"]],"fixed folds")
    # Native lists are made from all safe external references, never the mapped response.
    lists=L[(L.Interaction==typ)&L.bat.isin(sp)&~L.RefCode.isin(unsafe)].copy()
    plant=areasets["native"]
    def list_info(q):
        good=q[(q.status=="matched")&q.accepted_id.isin(plant)]
        k=set(good.accepted_id);total=q.plant.nunique();cov=good.plant.nunique()/total if total else 0.
        return k,cov,int(total)
    full_degree=np.array([int(math.floor(math.log2(max(1,len(list_info(lists[lists.bat==s])[0]))))) for s in sp]).astype(str)
    base_null={"genus":exactnull(project(X0,E),project(Y,E),tax),"family_degree":exactnull(project(X0,E),project(Y,E),full_degree),
      "genus_degree":exactnull(project(X0,E),project(Y,E),np.array([f"{a}|{b}" for a,b in zip(tax,full_degree)]))}
    rows=[];pred=[];audit=[];Xstrict=np.full_like(X0,np.nan);Rlen=np.full_like(X0,np.nan)
    modelkeys=["C","CF","CR","CFR","CF_oldR","CF_background","CF_oldlength","CF_both_R_background"]
    for group in sorted(set(gg)):
        te=gg==group;tr=~te
        ban={r for r,v in refgroups.items() if group in v}|unsafe
        ext=lists[~lists.RefCode.isin(ban)]
        require(not ext.RefCode.isin(ban).any() and all(group not in refgroups[r] for r in set(ext.RefCode)),"whole group reference leakage")
        available={};foldaud=[]
        for i,s in enumerate(sp):
            q=ext[ext.bat==s];k,cov,nt=list_info(q)
            ok=len(k)>=3 and cov>=.8
            foldaud.append({"level2":group,"bat":s,"qualifies":bool(ok),"external_refs":q.RefCode.nunique(),
                            "native_ids":len(k),"original_plant_names":nt,"coverage":cov,
                            "excluded_refs_total":len(ban),"held_areas":int(te.sum())})
            if not ok:continue
            res=np.array([sum(a in plant[v] for v in k)/len(k) for a in ar])
            available[i]=(res,k);Xstrict[i,te]=res[te];Rlen[i,te]=len(k)
        audit.extend(foldaud)
        if group not in folds:continue
        require(te.sum()>=3 and tr.sum()>=15,"fixed CV support")
        if not available:continue
        union=set().union(*(k for _,k in available.values()))
        shared=np.array([sum(a in plant[v] for v in union)/len(union) for a in ar])
        oldlen=matrix("food_list_size")
        for i,(res,k) in available.items():
            y=Y[i];models={"C":geo[:,C],"CF":geo,"CR":np.c_[geo[:,C],res],
                "CFR":np.c_[geo,res],"CF_oldR":np.c_[geo,X0[i]],"CF_background":np.c_[geo,shared],
                "CF_oldlength":np.c_[geo,oldlen[i]],"CF_both_R_background":np.c_[geo,res,shared]}
            row={"bat":sp[i],"level2":group,"test_areas":int(te.sum()),"native_ids":len(k)}
            predictions={}
            for m,x in models.items():
                q=ridge(x[tr],y[tr],x[te]);row[m]=float(np.mean((y[te]-q)**2));predictions[m]=q
            rows.append(row)
            for j,a in enumerate(np.array(ar)[te]):
                pred.append({"bat":sp[i],"area":a,"level2":group,"mapped_fraction":float(y[te][j]),
                             "strict_food_fraction":float(res[te][j]),"shared_food_fraction":float(shared[te][j]),
                             **{m:float(q[j]) for m,q in predictions.items()}})
    fn=typ.lower()+"_"+setting
    pd.DataFrame(audit).to_csv(OUT/(fn+"_list_audit.csv"),index=False)
    pd.DataFrame(rows).to_csv(OUT/(fn+"_fold_losses.csv"),index=False)
    pd.DataFrame(pred).to_csv(OUT/(fn+"_predictions.csv"),index=False)
    counts={g:sum(x["level2"]==g for x in rows) for g in folds}
    good=[g for g in folds if counts[g]>=10]
    total_pairs=len(folds)*len(sp);held_area=sum(int((gg==g).sum()) for g in good)
    paired_coverage=len(rows)/total_pairs;area_coverage=held_area/ref["cv"]["held_areas"]
    supported=paired_coverage>=.8 and len(good)>=8 and area_coverage>=.8
    summary=summarize_cv(rows,modelkeys)
    strong=summarize_cv([r for r in rows if r["level2"] in good],modelkeys)
    complete=np.isfinite(Xstrict).all(1);ns=int(complete.sum());ng=len(set(tax[complete]))
    balanced={"status":"SUPPORT_STOP","complete_bats":ns,"genera":ng,"species":list(np.asarray(sp)[complete]),
              "valid_species_area_pairs":int(np.isfinite(Xstrict).sum()),"original_pairs":int(Xstrict.size)}
    if ns>=10 and ng>=5:
        X=Xstrict[complete];YY=Y[complete];T=tax[complete];degree=full_degree[complete]
        xx=project(X,E);yy=project(YY,E)
        slopes=partial_slopes(X,YY,geo)
        ss=[r for r in slopes if r["status"]=="PASS"]
        balanced.update(status="COMPUTED",resource_residual_correlation=stat(xx,yy),
            nulls={"genus":exactnull(xx,yy,T),"family_degree":exactnull(xx,yy,degree),
                   "genus_degree":exactnull(xx,yy,np.array([f"{a}|{b}" for a,b in zip(T,degree)]))},
            slopes=dict(zip(np.asarray(sp)[complete],slopes)),
            slope_mean={k:float(np.mean([v[k] for v in ss])) for k in ["F_without_R","F_given_R","R_given_F"]} if ss else None,
            slope_median={k:float(np.median([v[k] for v in ss])) for k in ["F_without_R","F_given_R","R_given_F"]} if ss else None)
    pd.DataFrame(Xstrict,index=sp,columns=ar).to_csv(OUT/(fn+"_strict_crossfit.csv"))
    out={"mode":typ,"setting":setting,"species":sp,"areas":ar,"original_folds":len(folds),"original_cv":cv0,
         "original_exact_nulls":base_null,"strict":{"status":"BROAD_SUPPORT_PASS" if supported else "BROAD_SUPPORT_STOP",
         "original_pairs":total_pairs,"eligible_pairs":len(rows),"pair_coverage":paired_coverage,"qualifying_folds":len(good),
         "qualifying_area_coverage":area_coverage,"species_by_fold":counts,"all_eligible_pairs":summary,"qualifying_folds_only":strong},
         "balanced":balanced,"limits":"Whole held level2 group excluded from resource list; fixed original cohort; area checklist presence, not local resource abundance."}
    return out
out={"stage":"B58H","original_H1_H2_supported":False,"fruit":run_h("Frugivory","primary","frugivory_5_native_cells.csv")}
(OUT/"fruit_only.json").write_text(report(out))
out["nectar_secondary"]=run_h("Nectarivory","min10","nectarivory_10_native_cells.csv")
common=set(out["fruit"]["balanced"]["species"])&set(out["nectar_secondary"]["balanced"]["species"])
common_area=set(out["fruit"]["areas"])&set(out["nectar_secondary"]["areas"])
out["fruit_nectar_common"]={"species":len(common),"areas":len(common_area),
    "status":"SUPPORT_STOP" if len(common)<10 or len(common_area)<24 else "REQUIRES_SAME_SUPPORT_SCORING"}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
for tag in ["fruit","nectar_secondary"]:
    q=out[tag];s=q["strict"];r=q["balanced"];v=s["all_eligible_pairs"]
    brief={"original_species":len(q["species"]),"original_areas":len(q["areas"]),
           "old_exact_nulls":q["original_exact_nulls"],"strict_support":{k:w for k,w in s.items() if k not in ["all_eligible_pairs","qualifying_folds_only"]},
           "strict_losses":{k:v.get(k) for k in modelkeys} if False else {k:v.get(k) for k in ["C","CF","CR","CFR","CF_oldR","CF_background","CF_oldlength","CF_both_R_background"]},
           "strict_gains":{k:{x:y for x,y in g.items() if x not in ["fold_values","species_values"]} for k,g in v.get("gains",{}).items()},
           "balanced":{k:w for k,w in r.items() if k not in ["slopes","species"]}}
    print("B58H_RESULT",tag,report(brief),flush=True)
print("B58H_COMMON",report(out["fruit_nectar_common"]),flush=True)
