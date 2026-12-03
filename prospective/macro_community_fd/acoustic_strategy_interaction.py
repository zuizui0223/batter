"""Source-defined strategy interaction; preserves all previous failed gates."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import io,json,zipfile
import numpy as np,pandas as pd
import acoustic_congeneric_overlap as v
import acoustic_matched_source as m
import acoustic_expansion_audit as e
from combine_v6b_coverage import acquire,norm
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges
from macro_fd_v10_phylo import tree_source
OUT=Path("acoustic_strategy_interaction.json")
B=1999;SEED=20261204
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("STRATEGY_STAGE",o["status"],flush=True)
def kotila_labels(rec):
    b=v.supplement(20965045,"10.3389/fevo.2022.934876.s001","1ff9ebfdf6d017f6e7f74377fc72638a5ad277b93ecaa54f00f639a717a35d40",rec)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        h=[x for x in z.namelist() if Path(x).name=="Supplementary Data.xlsx"];assert len(h)==1
        raw=z.read(h[0])
    d=pd.read_excel(io.BytesIO(raw),sheet_name="Data",dtype=str,keep_default_na=False)
    defs=pd.read_excel(io.BytesIO(raw),sheet_name="Column information",dtype=str,keep_default_na=False)
    rec["definition"]=[list(map(str,r)) for r in defs.itertuples(index=False,name=None) if any("aerial.hawking" in str(x).casefold() for x in r)]
    label=d["aerial.hawking"].str.strip().str.casefold()
    rec["raw_labels"]=label.value_counts().to_dict()
    mp={"1":1,"1.0":1,"yes":1,"true":1,"aerial hawking":1,"aerial-hawking":1,
        "0":0,"0.0":0,"no":0,"false":0,"non-aerial hawking":0,"non aerial hawking":0,"not aerial hawking":0}
    n=e.names(d["phylo.sp"]);n2=e.names(d["iucn.sp"])
    ok=n.eq(n2)&label.isin(mp)
    z=pd.Series(label[ok].map(mp).to_numpy(int),index=n[ok]);assert z.index.is_unique
    return z
def combine_labels(rec,mapped):
    a,b,_=acquire(rec);n=a["phylacine_binomial"].map(norm)
    good=a["order"].str.strip().str.casefold().eq("chiroptera")&n.isin(mapped)
    unique=n[good].value_counts();good&=n.isin(unique[unique==1].index)
    lab=a["foraging_stratum"].str.strip()
    rec["source_codes"]=lab[good].value_counts().to_dict()
    ok=good&lab.isin(["A","Ar","G","S"])&b["foraging_stratum"].str.strip().eq("EltonTraits")
    out=pd.Series(lab[ok].eq("A").to_numpy(int),index=n[ok])
    rec["admitted_labels"]=lab[ok].value_counts().to_dict();assert out.index.is_unique
    return out
def assign(t,l):
    z=t.loc[sorted(set(t.index)&set(l.index))].copy()
    z["strategy"]=l.loc[z.index].astype(int);return z
def make_pairs(t,ix,X):
    import acoustic_sister_census as s
    pairs=[];mixed=0
    for g,sub in t.groupby(lambda n:v.genus(n),sort=True):
        if len(sub)<3 or sub.Family.nunique()!=1:continue
        pp=[]
        for a,b in combinations(sorted(sub.index),2):
            if sub.loc[a,"strategy"]==sub.loc[b,"strategy"]:pp.append((a,b))
            else:mixed+=1
        if len(pp)>=2 and np.ptp([s.geography(X[ix[a]],X[ix[b]])[1] for a,b in pp])>1e-12:pairs+=pp
    return pairs,mixed
def raw_y(t,pp):
    a,b=np.asarray(pp).T
    return (np.log(t.loc[a,"PF"].to_numpy(float))-np.log(t.loc[b,"PF"].to_numpy(float)))**2
def info(g,f,ov,h):
    details={}
    for k in (0,1):
        mask=h==k
        informative={x for x in set(g[mask]) if np.ptp(ov[mask&(g==x)])>1e-12}
        fams=set(f[mask&np.isin(g,list(informative))])
        details[str(k)]={"pairs":int(mask.sum()),"genera":len(set(g[mask])),"families":len(set(f[mask])),
                          "varying_genera":len(informative),"varying_families":len(fams),"varying_family_names":sorted(fams)}
    shared=sorted(set(details["0"]["varying_family_names"])&set(details["1"]["varying_family_names"]))
    gate=(len(g)>=100 and len(set(g))>=15 and len(set(f))>=8 and all(x["pairs"]>=30 and x["varying_genera"]>=5 and x["varying_families"]>=4 for x in details.values()))
    return {"pairs":len(g),"genera":len(set(g)),"families":len(set(f)),"groups":details,"shared_varying_families":shared,"gate":bool(gate)}
def fit(g,f,w,D,y,h,boot=False,full_interaction=False):
    if len(g)==0:return {"status":"NO_PAIRS"}
    # Strategy main effect is absorbed when all pairs in a genus share strategy.
    O=D[:,0];nuis=D[:,1:].copy()
    sd=nuis.std(0)
    if (sd<=1e-12).any():return {"status":"CONSTANT_NUISANCE"}
    nuis=(nuis-nuis.mean(0))/sd
    parts=[O[:,None],(O*h)[:,None],nuis]
    if np.linalg.norm(v.demean(g,h.astype(float)[:,None]))>1e-10:parts.append(h[:,None].astype(float))
    if full_interaction:parts.append(nuis*h[:,None])
    A=np.column_stack(parts)
    x=v.demean(g,A)*np.sqrt(w[:,None]);q=v.demean(g,y[:,None])[:,0]*np.sqrt(w)
    p=x.shape[1];rank=np.linalg.matrix_rank(x)
    if rank<p:return {"status":"RANK_DEFICIENT","rank":int(rank),"columns":p}
    b=np.linalg.lstsq(x,q,rcond=None)[0]
    fs=sorted(set(f));G=np.array([x[f==k].T@x[f==k] for k in fs]);R=np.array([x[f==k].T@q[f==k] for k in fs])
    def sol(A,b):
        if np.linalg.matrix_rank(A)<p:return None
        try:
            u=np.linalg.solve(A,b)
            return [float(u[0]),float(u[0]+u[1]),float(u[1])] if np.isfinite(u).all() else None
        except np.linalg.LinAlgError:return None
    out={"status":"ESTIMATED","slope_0":float(b[0]),"slope_1":float(b[0]+b[1]),"interaction":float(b[1]),"rank":int(rank),"columns":p,
         "leave_one_family_interaction":{}}
    for i,k in enumerate(fs):
        z=sol(G.sum(0)-G[i],R.sum(0)-R[i])
        out["leave_one_family_interaction"][k]=z[2] if z else None
    if boot:
        rng=np.random.default_rng(SEED);res=[]
        for ww in rng.multinomial(len(fs),np.full(len(fs),1/len(fs)),size=B):
            z=sol(np.tensordot(ww,G,axes=1),ww@R)
            if z is not None:res.append(z)
        out["bootstrap_valid"]=len(res)/B
        out["ci95"]=dict(zip(["slope_0","slope_1","interaction"],np.quantile(res,[.025,.975],axis=0).T.tolist())) if len(res)>=int(.8*B) else None
    return out
def assess(t,pp,ix,X,ages,centers,scale=None):
    if not pp:return {"status":"NO_INFORMATIVE_PAIRS"}
    g,f,w,ov,_,D=v.feature(t,pp,ix,X,ages,centers)
    a,b=np.asarray(pp).T
    h=t.loc[a,"strategy"].to_numpy(int);assert np.array_equal(h,t.loc[b,"strategy"].to_numpy(int))
    raw=raw_y(t,pp);scale=float(np.average(raw,weights=w)) if scale is None else scale
    assert scale>0;y=raw/scale
    o=info(g,f,ov,h);o["scale"]=scale
    if len(set(h))!=2:o["status"]="ONLY_ONE_STRATEGY";return o
    o["models"]={k:fit(g,f,w,D[k],y,h,o["gate"]) for k in ["primary","geographic"]}
    o["nuisance_interaction_sensitivity"]=fit(g,f,w,D["geographic"],y,h,False,True)
    shared=o["shared_varying_families"];mask=np.isin(f,shared)
    if len(shared)>=3:
        o["shared_family_sensitivity"]=fit(g[mask],f[mask],w[mask],D["geographic"][mask],y[mask],h[mask],False)
    else:o["shared_family_sensitivity"]={"status":"INSUFFICIENT_SHARED_FAMILIES"}
    def signpass(model,sign):
        ci=(model.get("ci95") or {}).get("interaction")
        loo=model.get("leave_one_family_interaction",{})
        return bool(ci and sign*ci[0]>0 and sign*ci[1]>0 and loo and all(z is not None and sign*z>0 for z in loo.values()))
    b=o["models"]["primary"].get("interaction",0.);sign=np.sign(b)
    o["pass"]=bool(o["gate"] and sign and all(signpass(z,sign) for z in o["models"].values()) and sign*o["shared_family_sensitivity"].get("interaction",0.)>0)
    o["status"]="ESTIMATED" if o["gate"] else "DESCRIPTIVE_INSUFFICIENT_CLUSTER_SUPPORT"
    return o
def main():
    o={"status":"START","stage":"source defined strategy interaction","limits":["exploratory after general hypothesis failure","not local coexistence","not independent cohorts","A vs non-A not actual clutter or hawking"]}
    try:
        a=source(o);ns,X,shape,crs,T=read_ranges(o);mapped=set(ns);ix={n:i for i,n in enumerate(ns)}
        meta=pd.read_csv("phylacine/Data/Ranges/Spatial_metadata.csv")
        meta=meta.loc[meta["Order.1.2"].eq("Chiroptera")].copy();meta["name"]=meta["Binomial.1.2"].str.strip().str.casefold()
        fam=meta.set_index("name")["Family.1.2"];assert fam.index.is_unique
        C=a.loc[sorted(set(a.index)&mapped),["PF","BM","Family"]].copy();C.PF=v.num(C.PF);C.BM=v.num(C.BM)
        assert len(C)==301 and v.pvalid(C.PF).all() and v.pvalid(C.BM).all()
        o["kotila_source"]={};K=v.kotila(o["kotila_source"],mapped);assert len(K)==224
        C,_=m.canonical(C,fam);K,_=m.canonical(K,fam)
        o["hawking_labels"]={};h=kotila_labels(o["hawking_labels"])
        o["combine_labels"]={};st=combine_labels(o["combine_labels"],mapped)
        em=a["Ech.T"].astype(str).str.strip().str.casefold().map({"oral":1,"nasal":0}).dropna().astype(int)
        common=sorted(set(C.index)&set(K.index)&set(h.index))
        kc=assign(K.loc[common],h);cc=assign(m.swap(C.loc[common],K.loc[common]),h)
        tabs={"kotila_hawking":assign(K,h),"common_C_frequency":cc,"common_K_frequency":kc,"castro_stratum_A":assign(C,st),"castro_oral":assign(C,em)}
        pp={};o["label_support"]={}
        for z,t in tabs.items():
            p,mix=make_pairs(t,ix,X);pp[z]=p;o["label_support"][z]={"species":len(t),"strategy_species":{str(k):int(n) for k,n in t.strategy.value_counts().items()},"pairs":len(p),"excluded_mixed_pairs":mix}
        assert pp["common_C_frequency"]==pp["common_K_frequency"]
        o["status"]="LABEL_SUPPORT";save(o)
        print("STRATEGY_SUPPORT",json.dumps(o["label_support"]),flush=True)
        union=sorted(set(p for ps in pp.values() for p in ps));assert union
        trees=tree_source(o);assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        dist=np.array([v.depth_dist(t,union) for t in trees]);qs=np.quantile(dist,[.25,.5,.75],axis=0)
        ages={p:qs[:,i] for i,p in enumerate(union)}
        centers=v.centroids(X,ix,shape,crs,T,sorted({n for p in union for n in p}))
        commonp=pp["common_C_frequency"];common_scale=.5*sum(np.average(raw_y(t,commonp),weights=m.weight(commonp)) for t in [cc,kc]) if commonp else None
        o["cohorts"]={}
        for z,t in tabs.items():
            o["cohorts"][z]=assess(t,pp[z],ix,X,ages,centers,common_scale if z.startswith("common_") else None)
            o["status"]="FITTED_"+z;save(o)
        o["status"]="COMPLETE_EXPLORATORY";save(o)
        print("STRATEGY_RESULT",json.dumps(o["cohorts"],allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:180];save(o);raise
if __name__=="__main__":main()
