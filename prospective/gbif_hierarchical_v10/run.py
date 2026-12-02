"""V10 original macro conditional label sorting. Shared ridge slopes, not occupancy."""
import collections,hashlib,io,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"gbif_overlap_v9"))
import run as v9
OUT=Path("hierarchical_v10_results");OUT.mkdir(exist_ok=True)
v9.OUT=OUT/"source";v9.OUT.mkdir(exist_ok=True)
R={"status":"START","design":"8a4e01a888de04fb6377fd575744fd963698464a","input_code":"a1c33720301c6677405fd6a20ef21f696aa94636","scope":"fixed-record, common-mapped-range multi-taxon conditional swaps","limits":["No occupancy, detection-corrected absence, causal filtering, or actual vertical flight inference.","Partial pooling through fixed ridge penalties, not estimated random-effect variances.","Known source map construction may overlap record data.","Shared taxa, cells and source groups are not independent comparisons."]}
MODELS=["N","B","H","V","BT","HT","VT"]
CONTRASTS={"VT_HT":("VT","HT"),"VT_BT":("VT","BT"),"VT_N":("VT","N"),"VT_V":("VT","V"),"BT_B":("BT","B"),"V_H":("V","H"),"H_B":("H","B"),"HT_H":("HT","H"),"HT_BT":("HT","BT")}
def sha(x):return hashlib.sha256(x.encode() if isinstance(x,str) else x).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V10_STAGE",R["status"],flush=True)
def traits(names):
    with v9.archive("inputs/traits.zip","f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b") as z:
        b=v9.member(z,"macro_fd_v55b_predictions.csv","f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf")
    d=pd.read_csv(io.BytesIO(b));d=d[(d.design=="primary24")&(d.cohort=="full")]
    cols=["family","log_BM","log_AR","log_WL","log_PF","log_duration","log_band"]
    need((d.groupby("species")[cols].nunique()==1).all().all(),"trait invariance")
    d=d.drop_duplicates("species").set_index("species").loc[names]
    x=d[cols[1:]].to_numpy(float);need(np.isfinite(x).all() and np.all(x.std(0)>0),"trait values")
    z=(x-x.mean(0))/x.std(0);z[:,1:3]/=np.sqrt(2);z[:,3:]/=np.sqrt(3)
    fam=pd.get_dummies(d.family,dtype=float).to_numpy()
    base=np.c_[np.eye(len(names)),fam,z[:,0]]
    full=np.c_[base,z[:,1:]]
    R["traits"]={"species":len(names),"families":fam.shape[1],"columns":cols,"base_descriptor_count":base.shape[1],"full_descriptor_count":full.shape[1]}
    return base,full
def construct(D,names,M,A,guard,allowed=None):
    q=D[D.strict&~D.context_flag].copy()
    rc=np.c_[A["row"],A["col"]]
    q["region"]=A["regions"][A["region"][q.cell]]
    q["block"]=[f"{x}:{y}" for x,y in rc[q.cell]//16]
    ni={s:i for i,s in enumerate(names)};m=M[guard][[list(M["names"]).index(s) for s in names]]
    q["sid"]=q.species.map(ni).astype(int)
    q=q[m[q.sid.to_numpy(),q.cell.to_numpy()]==1].drop_duplicates(["region","block","source","year","sid","cell"])
    gs=[]
    for (region,block,source,year),d in q.groupby(["region","block","source","year"],sort=True):
        cells={int(s):np.array(sorted(g.cell.unique()),int) for s,g in d.groupby("sid")}
        dy=sha(f"{region}|{block}|{source}|{year}")[:24]
        for i,j in itertools.combinations(sorted(cells),2):
            if allowed is not None and (i,j) not in allowed:continue
            a0=cells[i];b0=cells[j]
            a=a0[m[j,a0]==1];b=b0[m[i,b0]==1]
            a,b=np.setdiff1d(a,b),np.setdiff1d(b,a)
            n=len(a)*len(b)
            if not n:continue
            k=f"{dy}|{names[i]}|{names[j]}"
            rng=np.random.default_rng(20261202+int(sha(k)[:8],16))
            ij=np.arange(n) if n<=128 else np.sort(rng.choice(n,128,replace=False))
            aa=a[ij//len(b)];bb=b[ij%len(b)]
            need(np.all(aa!=bb) and np.all(m[i,aa]==1) and np.all(m[j,aa]==1) and np.all(m[i,bb]==1) and np.all(m[j,bb]==1),"common support")
            gs.append({"region":str(region),"block":str(block),"source":str(source),"year":int(year),"dy":dy,"group":sha(k)[:24],"i":i,"j":j,"a":aa,"b":bb,"uncapped":n})
    need(len({g["group"] for g in gs})==len(gs),"group unique")
    return gs
def gdf(gs):
    return pd.DataFrame([{k:v for k,v in g.items() if k not in ["a","b"]}|{"comparisons":len(g["a"])} for g in gs],columns=["region","block","source","year","dy","group","i","j","uncapped","comparisons"])
def support(gs):
    d=gdf(gs)
    sp=set(d.i)|set(d.j)
    return {"groups":len(d),"dataset_year_blocks":int(d.dy.nunique()),"blocks":int(d[["region","block"]].drop_duplicates().shape[0]),"providers":int(d.source.nunique()),"regions":int(d.region.nunique()),"species":len(sp),"pairs":int(d[["i","j"]].drop_duplicates().shape[0]),"comparisons":int(d.comparisons.sum()),"uncapped":int(d.uncapped.sum())}
def regiongate(z):return z["comparisons"]>=100 and z["blocks"]>=6 and z["providers"]>=2 and z["species"]>=8
def pooledgate(z):return z["regions"]>=2 and z["blocks"]>=12 and z["providers"]>=4 and z["species"]>=12
def broadgate(z):return z["regions"]>=3 and z["providers"]>=6 and z["species"]>=20
def weights(d):
    nb=d.groupby("region").block.transform("nunique").to_numpy(float)
    nd=d.groupby(["region","block"]).dy.transform("nunique").to_numpy(float)
    ng=d.groupby(["region","block","dy"]).group.transform("size").to_numpy(float)
    w=1/(d.region.nunique()*nb*nd*ng)
    need(abs(w.sum()-1)<1e-10,"weights")
    return w
def flatten(gs,rc,V,base,full):
    d=gdf(gs);count=d.comparisons.to_numpy(int)
    i=np.repeat(d.i.to_numpy(int),count);j=np.repeat(d.j.to_numpy(int),count)
    a=np.concatenate([g["a"] for g in gs]);b=np.concatenate([g["b"] for g in gs])
    delta=V[a]-V[b]
    x=np.c_[delta[:,2:],(rc[a]-rc[b])/40,delta[:,:2]]
    need(x.shape[1]==13 and np.isfinite(x).all(),"design values")
    need(np.allclose(x[:,-2:],delta[:,:2]),"environment ordering")
    return d,x,sparse.csr_matrix(base[i]-base[j]),sparse.csr_matrix(full[i]-full[j])
def design(d,x,desc,w,scale=None):
    if scale is None:scale=np.sqrt(w@(x*x))
    keep=scale>1e-12
    if not keep.any():return sparse.csr_matrix((len(x),0)),scale
    arr=x[:,keep]/scale[keep]
    X=sparse.hstack([desc.multiply(arr[:,i,None]) for i in range(arr.shape[1])],format="csr")
    return X,scale
def fit(X,Z,w):
    if X.shape[1]==0:return np.full(Z.shape[0],-math.log(2)),0.
    def obj(b):
        z=X@b
        return np.dot(w,np.logaddexp(0,-z))+.05*np.dot(b,b),np.asarray(-X.T@(w*expit(-z))+.1*b).ravel()
    opt=minimize(obj,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-9,"maxiter":2000})
    err=float(np.max(np.abs(obj(opt.x)[1])));need(err<1e-5,"optimizer gradient")
    return -np.logaddexp(0,-Z@opt.x),err
def contrast(g):
    return {k:float(g[a]-g[b]) for k,(a,b) in CONTRASTS.items()}
def summary(df,boot=True):
    if not len(df):return None
    b=df.groupby(["region","block","dy"])[MODELS].mean().groupby(level=[0,1]).mean()
    reg=b.groupby(level=0).mean();z=reg.mean()
    out={"scores":z.to_dict(),"gains":contrast(z),"region_scores":{k:v.to_dict() for k,v in reg.iterrows()},"region_gains":{k:contrast(v) for k,v in reg.iterrows()},"regions":len(reg),"blocks":len(b),"groups":len(df),"providers":int(df.source.nunique()),"species":len(set(df.i)|set(df.j))}
    if boot:
        rng=np.random.default_rng(20261202);a=[]
        for r,g in b.groupby(level=0):
            v=g.to_numpy();dr=rng.integers(0,len(v),size=(9999,len(v)));a.append(v[dr].mean(1))
        q=np.mean(a,axis=0)
        out["conditional_block_reference_95"]={k:np.quantile(q[:,MODELS.index(m)]-q[:,MODELS.index(n)],[.025,.975]).tolist() for k,(m,n) in CONTRASTS.items()}
    return out
def evaluate(gs,A,E,base,full,tag):
    d=gdf(gs);bmap={};smap={}
    for r,q in d.groupby("region"):
        bmap.update({(r,b):k%3 for k,b in enumerate(sorted(q.block.unique(),key=sha))})
    smap={s:k%3 for k,s in enumerate(sorted(d.source.unique(),key=sha))}
    bf=np.array([bmap[(g["region"],g["block"])] for g in gs]);sf=np.array([smap[g["source"]] for g in gs])
    rc=np.c_[A["row"],A["col"]];V=E["values"];res={};audit={}
    for kind in ["block","strict"]:
        out=[];aud=[]
        for b,s in (itertools.product(range(3),range(3)) if kind=="strict" else [(k,None) for k in range(3)]):
            tr=(bf!=b)&((sf!=s) if s is not None else True);te=(bf==b)&((sf==s) if s is not None else True)
            gtr=[gs[i] for i in np.flatnonzero(tr)];gte=[gs[i] for i in np.flatnonzero(te)]
            t=support(gtr);u=support(gte)
            valid=bool(gte and t["regions"]>=2 and t["blocks"]>=8 and t["providers"]>=3 and t["species"]>=8)
            ar={"block_fold":b,"source_fold":s,"training":t,"test":u,"scored":valid};aud.append(ar)
            if not valid:continue
            need(not ({(g["region"],g["block"]) for g in gtr}&{(g["region"],g["block"]) for g in gte}),"block leakage")
            if s is not None:need(not ({g["source"] for g in gtr}&{g["source"] for g in gte}),"provider leakage")
            x,X,Db,Dt=flatten(gtr,rc,V,base,full);y,Y,Eb,Et=flatten(gte,rc,V,base,full)
            w=np.repeat(weights(x)/x.comparisons.to_numpy(),x.comparisons.to_numpy(int))
            need(abs(w.sum()-1)<1e-10,"train weights")
            pred={"N":np.full(len(Y),-math.log(2))};maxerr=0.
            for model,desc,tdesc,k in [("B",Db,Eb,11),("H",Db,Eb,12),("V",Db,Eb,13),("BT",Dt,Et,11),("HT",Dt,Et,12),("VT",Dt,Et,13)]:
                K,scale=design(x,X[:,:k],desc,w);L,_=design(y,Y[:,:k],tdesc,None,scale)
                pred[model],err=fit(K,L,w);maxerr=max(maxerr,err)
            seen=set(x.i)|set(x.j);y["both_species_trained"]=y.i.isin(seen)&y.j.isin(seen)
            end=y.comparisons.cumsum().to_numpy();start=np.r_[0,end[:-1]]
            for model,z in pred.items():y[model]=np.add.reduceat(z,start)/y.comparisons.to_numpy()
            y["block_fold"]=b;y["provider_fold"]=-1 if s is None else s;y["validation"]=kind
            ar["max_gradient"]=maxerr;out.append(y)
        audit[kind]=aud
        res[kind]=pd.concat(out,ignore_index=True) if out else pd.DataFrame(columns=list(d.columns)+MODELS)
        need(not res[kind].group.duplicated().any(),"duplicate held score")
    common=set(res["block"].group)&set(res["strict"].group)
    orig=d.copy();orig["w"]=weights(orig)
    coverage=float(orig.loc[orig.group.isin(common),"w"].sum())
    cv={r:float(q.loc[q.group.isin(common),"w"].sum()/q.w.sum()) for r,q in orig.groupby("region")}
    gcommon=[g for g in gs if g["group"] in common]
    rec={"folds":audit,"common_coverage":coverage,"regional_coverage":cv,"common_support":support(gcommon)}
    if coverage<.7 or any(v<.7 for v in cv.values()) or not pooledgate(rec["common_support"]):
        rec["status"]="STRICT_SUPPORT_STOP";return rec,None
    rec["status"]="SCORED";rec["scores"]={};outs=[]
    for kind,z in res.items():
        q=z[z.group.isin(common)].copy();rec["scores"][kind]=summary(q)
        rec["scores"][kind]["trained_species_weight"]=float(weights(q)@q.both_species_trained.to_numpy(float))
        rec["scores"][kind]["deletion_species"]=[{"species_index":int(i),"remaining":summary(q[(q.i!=i)&(q.j!=i)],False)} for i in sorted(set(q.i)|set(q.j))]
        rec["scores"][kind]["deletion_provider"]=[{"source_hash":sha(s)[:16],"remaining":summary(q[q.source!=s],False)} for s in sorted(q.source.unique())]
        q["design"]=tag;outs.append(q)
    broad=broadgate(rec["common_support"])
    rec["broad_support"]=broad
    rec["primary_pass"]=bool(broad and all(all(a["gains"][k]>0 for k in ["VT_HT","VT_BT","VT_N"]) and sum(x["VT_HT"]>0 for x in a["region_gains"].values())>=math.ceil(2*a["regions"]/3) and a["conditional_block_reference_95"]["VT_HT"][0]>0 for a in rec["scores"].values()))
    return rec,pd.concat(outs,ignore_index=True)
def main():
    R["status"]="REPLAY_SOURCE";save()
    graph,names,obj,M,A,E=v9.intake();D=v9.acquire(names,obj,A)
    e=v9.R["extraction"]
    need((e["raw_records"],e["native_grid_records"],e["strict_native_grid_records"],e["observed_names"],len(e["conflicting_names"]))==(194988,33894,23649,103,0),"V9 source counts")
    R["source_replay"]=e;R["inputs"]=v9.R["inputs"];R["species_names"]=names
    base,full=traits(names);ni={s:i for i,s in enumerate(names)}
    allowed={(ni[a],ni[b]) for a,b in zip(graph.species1,graph.species2)}
    R["analyses"]={};reports=[];pred=[]
    for tag,guard,edges in [("primary","guard24",None),("guard12","guard12",None),("graph","guard24",allowed)]:
        R["status"]="SUPPORT_"+tag;save()
        gs=construct(D,names,M,A,guard,edges)
        z=support(gs);regs={str(r):support([g for g in gs if g["region"]==r]) for r in A["regions"]}
        if tag=="graph":need(z["comparisons"]==897 and z["groups"]==242,"V9 graph support replay")
        admit=[r for r,s in regs.items() if regiongate(s)]
        sub=[g for g in gs if g["region"] in admit]
        rec={"status":"SUPPORT_STOP","all_support":z,"regional_support":regs,"admitted_regions":admit,"admitted_support":support(sub)}
        R["analyses"][tag]=rec
        for r,s in regs.items():reports.append({"design":tag,"region":r,"admitted":r in admit,**s})
        pd.DataFrame(reports).to_csv(OUT/"support.csv",index=False);save()
        if not pooledgate(rec["admitted_support"]):continue
        R["status"]="FIT_"+tag;save()
        fitrec,q=evaluate(sub,A,E,base,full,tag);rec.update(fitrec)
        if q is not None:
            q["species1"]=[names[i] for i in q.i];q["species2"]=[names[i] for i in q.j]
            q["block"]=q.block.map(lambda b:sha(b)[:16]);q["source"]=q.source.map(lambda s:sha(s)[:16])
            pred.append(q.drop(columns=["i","j"]))
            pd.concat(pred,ignore_index=True).to_csv(OUT/"group_scores.csv",index=False)
        save()
    R["status"]=R["analyses"]["primary"]["status"];save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
