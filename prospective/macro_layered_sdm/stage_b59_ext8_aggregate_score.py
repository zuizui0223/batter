"""EXT8 immutable acquisition replay, environmental database, and fixed held-block scores.
Usage: script ROOT OUT audit|score
ROOT: original source ZIPs, plan.json, shards/<artifact-name>.zip and inventory.json.
No biological outcomes loaded until the environmental receipt has been written.
"""
import io,json,math,hashlib,sys,zipfile,collections
from pathlib import Path
import numpy as np
import pandas as pd
import stage_b59_ext7_shot_aggregation as e
import stage_b58b_score as b
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
MODE=sys.argv[3]
PLAN_SHA="0a4fac21a77f48fd32735557e8b1624756126c8effe47afa5bb4fd4a4b09d579"
NAMES=["shot_FHD","shot_JSD","shot_lowband"]
KEYS=["relative_A","relative_B_minus_A","low_A"]
def req(x,msg):e.req(x,msg)
def readzip(p,pin,members):
    raw=p.read_bytes();req(e.sha(raw)==pin,p.name+" pin")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,p.name+" CRC")
        out={}
        for m in members:
            h=[x for x in z.namelist() if x.endswith(m)]
            req(len(h)==1,p.name+" "+m);out[m]=z.read(h[0])
    return out
def cmp(a,c,tag,tol=1e-9):
    req(set(a)==set(c),tag+" keys")
    for k in a:
        req(np.allclose(a[k],c[k],rtol=tol,atol=tol),tag+" "+k)
def nblocks(d):
    return len(set(b.blocks(d,10))) if len(d) else 0
def regional_gate(n,blocks,selected):
    return n>=20 and blocks>=6 and n>=.8*selected
def audit():
    planraw=(ROOT/"plan.json").read_bytes();req(e.sha(planraw)==PLAN_SHA,"frozen plan")
    plan=json.loads(planraw)
    req(len(plan["parents"])==180 and len(plan["excluded_EXT7"])==18,"fixed plan census")
    req(len(set(p["parent_id"] for p in plan["parents"]))==180,"plan parents")
    req(not set(p["parent_id"] for p in plan["parents"])&set(plan["excluded_EXT7"]),"EXT7 excluded")
    req(len({(w["row"],w["col"]) for p in plan["parents"] for w in p["windows"]})==360,"unique windows")
    inventory=json.loads((ROOT/"inventory.json").read_text())
    byname={a["name"]:a for a in inventory["artifacts"]}
    parent_rows=[];windows=[];ids=set();status=collections.Counter();shards={};err=0.
    for r in e.REGIONS:
        for shard in range(3):
            nm=f"ext8-{r}-{shard}";expected=[p for p in plan["parents"] if p["region"]==r and p["shard"]==shard]
            req(len(expected)==10,"shard size")
            if nm not in byname:
                shards[nm]={"status":"MISSING_ARTIFACT"}
                for p in expected:
                    for w in p["windows"]:
                        windows.append({"region":r,"parent_id":p["parent_id"],"half":w["half"],"status":"MISSING_ARTIFACT"})
                        status["MISSING_ARTIFACT"]+=1
                continue
            art=byname[nm];raw=(ROOT/"shards"/(nm+".zip")).read_bytes()
            dig=art.get("digest")
            if dig: req(e.sha(raw)==dig.split(":")[-1],nm+" registry digest")
            with zipfile.ZipFile(io.BytesIO(raw)) as z:
                req(z.testzip() is None,nm+" CRC")
                def one(m):
                    h=[x for x in z.namelist() if x.endswith(m)];req(len(h)==1,nm+" "+m);return z.read(h[0])
                rec=json.loads(one("receipt.json"))
                req(rec["region"]==r and int(rec["shard"])==shard and rec["plan_sha256"]==PLAN_SHA,nm+" receipt provenance")
                q={p["parent_id"]:p for p in rec["parents"]}
                req(len(q)==len(rec["parents"]) and set(q)<=set(p["parent_id"] for p in expected),nm+" receipt parents")
                shards[nm]={"artifact_id":art["id"],"zip_sha256":e.sha(raw),"status":rec["status"],"parents_reported":len(q)}
                for p in expected:
                    pid=p["parent_id"];pr=q.get(pid,{})
                    for k in ("region","row","col","shard","n_eligible_windows"):
                        if pr:req(pr[k]==p[k],nm+" parent "+k)
                    wr={v["selection"]["half"]:v for v in pr.get("windows",[])}
                    req(len(wr)==len(pr.get("windows",[])) and set(wr)<={1,2},"window key")
                    ok=[]
                    for w in p["windows"]:
                        h=w["half"];v=wr.get(h,{"status":"MISSING_RECEIPT"});st=v["status"]
                        row={"region":r,"parent_id":pid,"half":h,"native_row":w["row"],"native_col":w["col"],"cached_RH98":w["cached_RH98"],"status":st}
                        if h in wr:req(v["selection"]==w,"exact window plan")
                        for k in ("returned","inside","accepted","dates","accepted_fraction","occupied_1km","occupied_1km_ge5","error"):
                            if k in v:row[k]=v[k]
                        status[st]+=1
                        if st=="MEASURED":
                            rawshot=one(f"p{pid}_h{h}.npz");req(e.sha(rawshot)==v["raw_sha256"],"raw shot hash")
                            with np.load(io.BytesIO(rawshot),allow_pickle=False) as f:
                                P=f["profile"];height=f["height"];pai=f["pai"];cover=f["cover"];xx=f["x_offset"];yy=f["y_offset"];day=f["day"];sid=f["shot_id"]
                            n=len(height);req(P.shape==(n,16) and n==v["accepted"] and n>=25 and len(np.unique(day))==v["dates"]>=2,"raw dimensions and dates")
                            req(np.isfinite(P).all() and (P>=0).all() and (P.sum(1)>0).all() and np.isfinite(height).all() and ((height>=10)&(height<=80)).all(),"raw quality replay")
                            req(np.isfinite(pai).all() and (pai>=0).all() and np.isfinite(cover).all() and ((cover>=0)&(cover<=100)).all(),"raw PAI cover")
                            l,bb,rr,t=w["bounds"];req(((xx>=0)&(xx<rr-l)&(yy>=0)&(yy<t-bb)).all(),"raw offsets")
                            req(((day>=e.START)&(day<=e.END)).all(),"raw day bounds")
                            s=set(sid.tolist());req(len(s)==n and not ids.intersection(s),"globally unique shots");ids.update(s)
                            m=e.measurement(P,height);m.update(mean_PAI=float(pai.mean()),mean_cover_native=float(cover.mean()),cover_quantiles=np.quantile(cover,[0,.25,.5,.75,1]).tolist())
                            cmp(m,v["primary"],"primary replay")
                            sub=np.c_[np.floor(xx/1000).astype(int),np.floor(yy/1000).astype(int)];_,iv=np.unique(sub,axis=0,return_inverse=True);count=np.bincount(iv);kk=count[iv]>=5
                            req(len(count)==v["occupied_1km"] and (count>=5).sum()==v["occupied_1km_ge5"],"subcell support replay")
                            eq=e.measurement(P[kk],height[kk],1/count[iv[kk]]) if (count>=5).sum()>=4 and kk.sum()>=25 and len(np.unique(day[kk]))>=2 else None
                            req((eq is None)==(v["equal_subcell"] is None),"subcell status")
                            if eq is not None:cmp(eq,v["equal_subcell"],"subcell replay")
                            # Separate scalar arithmetic and direct independent integral for selected rows.
                            for j in np.linspace(0,n-1,min(n,8),dtype=int):
                                qrel,valid,_=e.relative(P[j],height[j]);edges=np.arange(17)*5;cum=np.r_[0,np.cumsum(5*P[j])]
                                a=np.diff(np.interp(np.linspace(0,height[j],6),edges,cum));err=max(err,float(np.max(abs(qrel[0]-a/a.sum()))));req(valid[0] and err<=1e-9,"independent integral")
                            row.update({k:float(m[k]) for k in m if k!="cover_quantiles"})
                            row["raw_sha256"]=v["raw_sha256"]
                            if eq:row.update({"eq_"+k:float(eq[k]) for k in KEYS})
                            ok.append((m,eq,n))
                        windows.append(row)
                    if len(ok)==2:
                        row={"region":r,"parent_id":pid,"row":p["row"],"col":p["col"],"n_shots":sum(x[2] for x in ok),"min50":all(x[2]>=50 for x in ok)}
                        for k,mkey in zip(NAMES,KEYS):
                            vals=[x[0][mkey] for x in ok];row[k]=float(np.mean(vals));row[k+"_window_absdiff"]=float(abs(vals[0]-vals[1]))
                            row["eq_"+k]=float(np.mean([x[1][mkey] for x in ok])) if all(x[1] is not None for x in ok) else np.nan
                        for k in ("relative_C","relative_C_minus_A","low_C","low_A_minus_C","absolute_A","absolute_B_minus_A","RH98_mean","mean_PAI","mean_cover_native","above_RH98_A","shot_relative_ge98_fraction","shot_zero_low_fraction"):
                            row[k]=float(np.mean([x[0][k] for x in ok]))
                        parent_rows.append(row)
    W=pd.DataFrame(windows);P=pd.DataFrame(parent_rows)
    req(len(W)==360 and W[["parent_id","half"]].duplicated().sum()==0,"all planned windows accounted")
    req(int(W.loc[W.status=="MEASURED","accepted"].sum())==len(ids),"shot census replay")
    W.to_csv(OUT/"windows.csv",index=False);P.to_csv(OUT/"parents.csv",index=False)
    regions={}
    for r in e.REGIONS:
        q=P[P.region==r];w=W[W.region==r];m=w[w.status=="MEASURED"]
        k={"selected_parents":30,"complete_parents":len(q),"blocks10":nblocks(q),"measured_windows":len(m),"returned_rows":int(w.returned.fillna(0).sum()),"accepted_rows":int(m.accepted.sum()),"min50_parents":int(q.min50.sum()),"equal_subcell_parents":int(q["eq_shot_FHD"].notna().sum()),"gate":regional_gate(len(q),nblocks(q),30)}
        if len(q):
            k["means"]={z:float(q[z].mean()) for z in NAMES+["relative_C_minus_A","low_A_minus_C","RH98_mean"]}
            k["window_absdiff_medians"]={z:float(q[z+"_window_absdiff"].median()) for z in NAMES}
            k["entropy_aggregate_greater_parents"]=int((q.relative_C_minus_A>0).sum());k["lowband_shot_greater_parents"]=int((q.low_A_minus_C>0).sum())
        regions[r]=k
    ans={"stage":"EXT8 source-only audit","plan_sha256":PLAN_SHA,"inventory":shards,"status_counts":dict(status),"unique_accepted_shots":len(ids),"complete_parents":len(P),"regions":regions,"admitted_regions":[r for r in e.REGIONS if regions[r]["gate"]],"independent_integral_max_error":err,"parent_csv_sha256":e.sha((OUT/"parents.csv").read_bytes()),"window_csv_sha256":e.sha((OUT/"windows.csv").read_bytes()),"effect_scoring":False}
    e.dump(OUT/"source_summary.json",ans);print("EXT8_SOURCE",json.dumps({k:v for k,v in ans.items() if k!="inventory"}),flush=True)
def source_data():
    S=readzip(ROOT/"scores.zip",e.PINS["scores.zip"][0],["h1_parent_results.csv"])
    D=pd.read_csv(io.BytesIO(S["h1_parent_results.csv"])).sort_values("parent_id").reset_index(drop=True)
    req(len(D)==3774 and D.parent_id.is_unique and np.array_equal(D.parent_id,D.row*360+D.col),"original parent table")
    R=e.load(ROOT,"b54.zip")
    names=R["names"];fam=R["family"];gen=R["genus"];M0=np.unpackbits(R["packed"],axis=1,count=51120)
    req(len(names)==1141 and M0.shape==(1141,51120) and M0.sum()==335117,"range census")
    M=M0[:,D.parent_id.to_numpy(int)].T.astype(float);N=M.sum(1)
    req(np.array_equal(N,D.richness),"mapped richness replay")
    req(np.isfinite(D[b.DES].to_numpy(float)).all(),"environment complete")
    T=readzip(ROOT/"b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","result.json"])
    a=pd.read_csv(io.BytesIO(T["fine_trait_mapping.csv"])).set_index("species").loc[names]
    req(np.array_equal(a.family,fam) and np.array_equal(a.genus,gen),"trait taxonomy")
    z=a[["AR","WL_N_m2"]].to_numpy(float);known=np.isfinite(z).all(1)&(z>0).all(1)
    req(known.sum()==264,"wing roster")
    z=np.log(z[known]);scale=json.loads(T["result.json"])["source"]["scales"]["physical"]
    req(np.allclose(z.mean(0),scale["mean_log"],atol=1e-9,rtol=1e-9) and np.allclose(z.std(0),scale["sd_log"],atol=1e-9,rtol=1e-9),"wing scales")
    z=(z-z.mean(0))/z.std(0);K=M[:,known];n=K.sum(1);P=K/np.maximum(n,1)[:,None];fa=fam[known];ge=gen[known]
    dis=((z[:,None,:]-z[None,:,:])**2).sum(2);sf=fa[:,None]==fa[None,:];sg=ge[:,None]==ge[None,:]
    req(not (sg&~sf).any(),"genus nested in family")
    masks=[~sf,sf&~sg,sg&~np.eye(len(ge),dtype=bool)]
    Q=np.column_stack([((P@(dis*m))*P).sum(1) for m in masks]);total=Q.sum(1)
    req(np.allclose(total,2*(P@(z*z).sum(1)-(P@z)**2@np.ones(2)),atol=1e-9),"Rao closure")
    D["wing_n"]=n;D["wing_cov"]=n/np.maximum(N,1);D["log_all_richness"]=np.log1p(N);D["log_wing_n"]=np.log(np.maximum(n,1));D["wing_Q"]=total
    for k,v in zip(("Q_between_family","Q_between_genus","Q_within_genus"),Q.T):D[k]=v
    return D,R,M,known
def excluded(d,bid):
    br,bc=int(bid)//1000,int(bid)%1000;r5=d.row.to_numpy()//5;c5=d.col.to_numpy()//5
    rlo,rhi=2*br,2*br+1;clo,chi=2*bc,2*bc+1
    buffer=(((r5==rlo-1)|(r5==rhi+1))&(c5>=clo)&(c5<=chi))|(((c5==clo-1)|(c5==chi+1))&(r5>=rlo)&(r5<=rhi))
    return (b.blocks(d,10)==bid)|buffer
def ridge(X,Y,T,w,pen):
    mu=w@X;sd=np.sqrt(np.maximum(w@((X-mu)**2),0));keep=sd>1e-12
    A=np.c_[np.ones(len(Y)),(X[:,keep]-mu[keep])/sd[keep]]
    B=np.c_[np.ones(len(T)),(T[:,keep]-mu[keep])/sd[keep]]
    reg=np.r_[0.,np.full(keep.sum(),pen)]
    coef=np.linalg.solve(A.T@(w[:,None]*A)+np.diag(reg),A.T@(w*Y))
    cc=np.zeros(X.shape[1]);cc[keep]=coef[1:]
    # Direct least squares check of regularized normal-equation solution.
    direct=np.linalg.lstsq(np.vstack([np.sqrt(w)[:,None]*A,np.diag(np.sqrt(reg))]),np.r_[np.sqrt(w)*Y,np.zeros(len(reg))],rcond=None)[0]
    req(np.allclose(coef,direct,atol=1e-8,rtol=1e-8),"ridge replay")
    return B@coef,cc
def fit_region(base,sample,cols,new,ycol):
    # Sample is a strict subset of eligible baseline. All held and buffer rows excluded.
    folds=[];preds=[];stops=[]
    for bid in sorted(set(b.blocks(sample,10))):
        te=sample[b.blocks(sample,10)==bid].copy();tr=base[~excluded(base,bid)].copy();s=sample[~excluded(sample,bid)].copy()
        if len(tr)<100 or nblocks(tr)<5 or len(s)<12 or nblocks(s)<4:
            stops.append({"block":int(bid),"n_test":len(te),"n_train":len(tr),"n_sample_train":len(s),"reason":"train support"});continue
        req(not set(te.parent_id)&(set(tr.parent_id)|set(s.parent_id)) and set(s.parent_id)<=set(tr.parent_id),"holdout")
        w=b.weight(tr,5);ys=tr[ycol].to_numpy(float);ym=float(w@ys);sd=float(np.sqrt(w@((ys-ym)**2)))
        if sd<=1e-12:
            stops.append({"block":int(bid),"n_test":len(te),"reason":"constant response"});continue
        p,_=ridge(tr[cols].to_numpy(float),(ys-ym)/sd,pd.concat([s,te])[cols].to_numpy(float),w,.05)
        res=(s[ycol].to_numpy(float)-ym)/sd-p[:len(s)];y=(te[ycol].to_numpy(float)-ym)/sd;pred=p[len(s):]
        ws=b.weight(s,5);wi=b.weight(te,5);ic=float(ws@res)
        add,coef=ridge(s[new].to_numpy(float),res,te[new].to_numpy(float),ws,.10)
        q={"block":int(bid),"test":len(te),"train":len(tr),"sample_train":len(s),"baseline":float(wi@((y-pred)**2)),"intercept":float(wi@((y-pred-ic)**2)),"full":float(wi@((y-pred-add)**2)),"coefficients":dict(zip(NAMES,coef.tolist()))}
        q["gain"]=q["intercept"]-q["full"];folds.append(q)
        for j,(_,row) in enumerate(te.iterrows()):
            preds.append({"region":row.region,"parent_id":int(row.parent_id),"block":int(bid),"observed_standardized":float(y[j]),"baseline":float(pred[j]),"intercept":float(pred[j]+ic),"full":float(pred[j]+add[j]),"residual":float(y[j]-pred[j]),**{k:float(row[v]) for k,v in zip(NAMES,new)}})
    covered=sum(v["test"] for v in folds);out={"sample_parents":len(sample),"blocks10":nblocks(sample),"covered":covered,"retention":covered/max(len(sample),1),"folds":folds,"stops":stops}
    if folds:
        out["loss"]={k:float(np.mean([f[k] for f in folds])) for k in ("baseline","intercept","full")};out["gain"]=out["loss"]["intercept"]-out["loss"]["full"]
        out["mean_coefficients"]={k:float(np.mean([f["coefficients"][k] for f in folds])) for k in NAMES}
        # Out-of-block residual association (descriptive, no p-value).
        d=pd.DataFrame(preds);w=np.array([1/(len(folds)*sum(d.block==v)) for v in d.block])
        X=d[NAMES].to_numpy(float);Y=d.residual.to_numpy(float);X-=w@X;Y-=w@Y
        den=np.sqrt((w@(X*X))*(w@(Y*Y)));out["held_residual_correlation"]={k:float(x) if np.isfinite(x) else None for k,x in zip(NAMES,np.divide(w@(X*Y[:,None]),den,out=np.full(3,np.nan),where=den>1e-12))}
    else:out["gain"]=None
    out["status"]="SCORED" if out["retention"]>=.8 and out["gain"] is not None else "CV_SUPPORT_STOP"
    return out,preds
def evaluate(D,P,cols,new,ycol,tag,min_regions=4):
    regs={};preds=[];prepared={}
    for r in e.REGIONS:
        d=D[D.region==r].copy();s=d.merge(P[P.region==r][["parent_id"]+new],on="parent_id",validate="one_to_one").dropna(subset=new)
        if not len(d) or not regional_gate(len(s),nblocks(s),30):
            regs[r]={"status":"SUPPORT_STOP","sample_parents":len(s),"blocks10":nblocks(s),"eligible_baseline":len(d)};continue
        prepared[r]=(d,s)
    if len(prepared)<min_regions:
        for r,(d,s) in prepared.items():regs[r]={"status":"MULTIREGION_SUPPORT_STOP","sample_parents":len(s),"blocks10":nblocks(s),"eligible_baseline":len(d)}
        return {"status":"SUPPORT_STOP","regions":regs,"eligible_regions":list(prepared),"decision":False},preds
    for r,(d,s) in prepared.items():
        regs[r],q=fit_region(d,s,cols,new,ycol);preds.extend(q)
    scored={r:v for r,v in regs.items() if v["status"]=="SCORED"};gains=[v["gain"] for v in scored.values()]
    n=len(gains);avg=float(np.mean(gains)) if n else None;positive=sum(x>0 for x in gains)
    out={"status":"SCORED" if n>=min_regions else "CV_SUPPORT_STOP","regions":regs,"eligible_regions":list(prepared),"scored_regions":list(scored),"mean_gain":avg,"positive_regions":positive,"decision":bool(n>=min_regions and avg>0 and positive>=math.ceil(2*n/3))}
    if n:out["loss"]={k:float(np.mean([v["loss"][k] for v in scored.values()])) for k in ("baseline","intercept","full")}
    if n>1:out["omit_region"]={r:float(np.mean([v["gain"] for k,v in scored.items() if k!=r])) for r in scored}
    print("EXT8_ARM",tag,json.dumps({k:v for k,v in out.items() if k!="regions"},allow_nan=False),flush=True)
    return out,preds
def african(D,R,M,P):
    # Explicitly secondary contrast; same original diet and AfroBaT taxonomic quarantine as EXT6.
    names=R["names"];fam=R["family"];gen=R["genus"]
    T=json.loads(readzip(ROOT/"b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])["strategy_source_mapping.json"])
    loc={n:i for i,n in enumerate(names)};diet=np.full((len(names),3),np.nan)
    for v in T:
        j=loc[v["species"]];req(v["family"]==fam[j] and v["genus"]==gen[j] and np.isnan(diet[j]).all(),"exact diet");diet[j]=v["diet"]
    known=np.isfinite(diet).all(1);req(known.sum()==1035,"diet census")
    pure=known&(np.abs(diet[:,2]-1)<1e-10)
    f=Path(__file__).with_name("stage_b54_afrobat_full_macro.py");raw=f.read_bytes()
    req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="b105de586a20d079b7c0c518f53518ecab067fd6","AfroBaT parser pin")
    prefix=raw.decode().split("# Original AfroBaT archive and complete cross-table audit.",1)[1].split("# Source range and observed vegetation-profile alignment.",1)[0]
    def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
    env={"root":ROOT,"Path":Path,"hashlib":hashlib,"io":io,"zipfile":zipfile,"pd":pd,"np":np,"sha":e.sha,"norm":norm,"names":names}
    exec(compile(prefix,str(f),"exec"),env)
    ix=np.maximum(env["ai"],0);hab,hk=env["labels"]["habitat"];method,mk=env["labels"]["method"]
    elig=pure&env["validname"]["primary"]&hk[ix]&mk[ix]
    av=method[ix,2][elig]*hab[ix,2][elig];gv=method[ix,1][elig];z=av-gv
    k=M[:,elig];n=k.sum(1);nall=M[:,pure].sum(1);cov=n/np.maximum(nall,1)
    ok=(D.region=="Africa").to_numpy()&(n>=5)&(cov>=.25)
    d=D.loc[ok].copy();k=k[ok];W=k/n[ok,None];active=k.sum(0)>0
    d["log_insect_richness"]=np.log(nall[ok]);d["log_matched"]=np.log(n[ok]);d["insect_coverage"]=cov[ok]
    d["contrast"]=W@z;d["open_hawking"]=W@av;d["gleaning"]=W@gv
    for name,groups in (("family",fam[elig]),("genus",gen[elig])):
        ref=np.zeros(len(z))
        for q in sorted(set(groups[active])):
            j=(groups==q)&active;ref[j]=z[j].mean()
        d[name+"_reference"]=W@ref;d[name+"_residual"]=W@(z-ref)
        req(np.allclose(d.contrast,d[name+"_reference"]+d[name+"_residual"],atol=1e-9),"lineage closure")
    s=d.merge(P[P.region=="Africa"][["parent_id"]+NAMES],on="parent_id",validate="one_to_one").dropna(subset=NAMES)
    if len(s)<20 or nblocks(s)<6:return {"status":"SUPPORT_STOP","sample_parents":len(s),"blocks10":nblocks(s),"baseline_parents":len(d)},[]
    cols=b.DES+["log_insect_richness","log_matched","insect_coverage"]
    total,pr=fit_region(d,s,cols,NAMES,"contrast")
    # Descriptive regional residual components on same eligible geographic support.
    components={}
    for name in ("family_reference","family_residual","genus_reference","genus_residual","open_hawking","gleaning"):
        components[name],_=fit_region(d,s,cols,NAMES,name)
    return {"status":total["status"],"total":total,"components":components,"source_taxa":int(elig.sum()),"active_taxa":int(active.sum()),"interpretation":"mapped ordinal contrast, not actual flight or feeding behavior"},pr
def score():
    receipt=json.loads((OUT/"source_summary.json").read_text())
    req(receipt["effect_scoring"] is False and receipt["plan_sha256"]==PLAN_SHA,"source audit before score")
    req(e.sha((OUT/"parents.csv").read_bytes())==receipt["parent_csv_sha256"],"parent pin")
    P=pd.read_csv(OUT/"parents.csv")
    D,R,M,known=source_data()
    req(set(P.parent_id)<=set(D.parent_id),"environment intersection")
    req(np.array_equal(P.region,D.set_index("parent_id").loc[P.parent_id,"region"]),"region join")
    cols=b.DES+["log_all_richness","log_wing_n","wing_cov"]
    arms={};allpreds=[]
    for tag,cov,mode in (("primary",.25,"primary"),("min50",.25,"min50"),("equal_subcell",.25,"equal_subcell"),("coverage50",.5,"primary")):
        dd=D[(D.wing_n>=5)&(D.wing_cov>=cov)].copy()
        pp=P.copy()
        if mode=="min50":pp=pp[pp.min50]
        new=["eq_"+k for k in NAMES] if mode=="equal_subcell" else NAMES
        arms[tag],pred=evaluate(dd,pp,cols,new,"wing_Q",tag)
        allpreds.extend([{"arm":tag,**x} for x in pred])
    # Record pair partitions at sampled eligible cells without an extra endpoint test.
    W=D[(D.wing_n>=5)&(D.wing_cov>=.25)].merge(P,on=["parent_id","region","row","col"],validate="one_to_one")
    W.to_csv(OUT/"wing_fd_database.csv",index=False)
    pairs={}
    for r,q in W.groupby("region"):
        w=b.weight(q,10);pairs[r]={"parents":len(q),"mean_Q":float(w@q.wing_Q),"pair_components":{k:float(w@q[k]) for k in ("Q_between_family","Q_between_genus","Q_within_genus")},"wing_coverage":float(w@q.wing_cov)}
    af,pr=african(D,R,M,P)
    allpreds.extend([{"arm":"Africa_secondary",**x} for x in pr])
    pd.DataFrame(allpreds).to_csv(OUT/"held_predictions.csv",index=False)
    out={"stage":"EXT8","source_summary_sha256":e.sha((OUT/"source_summary.json").read_bytes()),"new_biological_observations":False,"arms":arms,"wing_pair_partitions":pairs,"Africa_secondary":af,"primary_supported":arms["primary"]["decision"]}
    e.dump(OUT/"result.json",out)
    # Compact output, with all region summaries retained in the artifact.
    print("EXT8_RESULT",json.dumps({"arms":{k:{**{a:v for a,v in x.items() if a!="regions"},"regions":{r:{a:v for a,v in q.items() if a not in ("folds","stops")} for r,q in x["regions"].items()}} for k,x in arms.items()},"pair_partitions":pairs,"Africa_secondary":{k:v for k,v in af.items() if k not in ("total","components")},"Africa_total":{k:v for k,v in af.get("total",{}).items() if k not in ("folds","stops")},"primary_supported":out["primary_supported"]},allow_nan=False),flush=True)
if __name__=="__main__":
    if MODE=="audit":audit()
    elif MODE=="score":score()
    else:raise ValueError("mode")
