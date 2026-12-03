"""Frozen congeneric overlap contrast and explicit publisher header support."""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import io,json,hashlib,zipfile,re
import numpy as np,pandas as pd
from docx import Document
from pyproj import Transformer
import acoustic_expansion_audit as e
import acoustic_sister_census as s
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing
from macro_fd_v10_phylo import tree_source
OUT=Path("acoustic_congeneric_overlap.json")
SEED=20261204
B=1999
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("CONGENERIC_STAGE",o["status"],flush=True)
def supplement(id,doi,sha,rec):
    j=json.loads(e.get(f"https://api.figshare.com/v2/articles/{id}",2*1024**2,rec,"metadata"))
    assert j["doi"]==doi and len(j["files"])==1
    v=j["files"][0]
    b=e.get(v.get("downloadUrl") or v.get("download_url"),30*1024**2,rec,"download")
    assert len(b)==v["size"] and hashlib.md5(b).hexdigest()==v["computed_md5"]
    assert hashlib.sha256(b).hexdigest()==sha
    return b
def num(v):
    return pd.to_numeric(v,errors="coerce")
def pvalid(v):
    v=num(v);return np.isfinite(v)&(v>0)
def kotila(rec,mapped):
    b=supplement(20965045,"10.3389/fevo.2022.934876.s001","1ff9ebfdf6d017f6e7f74377fc72638a5ad277b93ecaa54f00f639a717a35d40",rec)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(v.file_size for v in z.infolist())<100*1024**2
        hits=[v for v in z.namelist() if Path(v).name=="Supplementary Data.xlsx"];assert len(hits)==1
        d=pd.read_excel(io.BytesIO(z.read(hits[0])),sheet_name="Data",engine="openpyxl",dtype=str,keep_default_na=False)
    assert len(d)==226 and {"phylo.sp","iucn.sp","family","mass","pf","source.mass","source.pf"}<=set(d)
    n=e.names(d["phylo.sp"]);n2=e.names(d["iucn.sp"])
    good=n.isin(mapped)&pvalid(d.pf)&pvalid(d.mass)
    rec["candidate_species"]=int(n[good].nunique())
    rec["discordant_rows"]=int((good&(n!=n2)).sum())
    ok=good&(n==n2)
    rec["mass_reference_counts"]=d.loc[ok,"source.mass"].value_counts().head(20).to_dict()
    tab=pd.DataFrame({"PF":num(d.pf),"BM":num(d.mass),"Family":d.family,"name":n}).loc[ok].set_index("name")
    assert tab.index.is_unique
    rec["inference_species"]=len(tab)
    return tab
def zou(rec,mapped,pairs,geo,ac,wn,kot):
    b=supplement(21699782,"10.3389/fevo.2022.1031548.s001","26b91f750fe8f1c37701cb08ecac56918664d28b5be3b7369cc95a54cf49c233",rec)
    doc=Document(io.BytesIO(b))
    rows=[[c.text.strip() for c in r.cells] for r in doc.tables[0].rows]
    headers=[" ".join(v.split()) for v in rows[0]]
    d=pd.DataFrame(rows[1:],columns=headers)
    cols={"PF":"FPeak (kHz)","BM":"Mass (kg)","DUR":"Dura (ms)","AR":"Aspect ratio","WL":"Wing loading (N/m2)"}
    assert set(cols.values())|{"Species","Context"}<=set(d.columns)
    n=e.names(d.Species);good=n.isin(mapped)
    rec["rows"]=len(d);rec["mapped_names"]=int(n[good].nunique())
    rec["duplicate_rows_over_unique_names"]=int(good.sum()-n[good].nunique())
    rec["contexts"]=d.loc[good,"Context"].value_counts().to_dict()
    rosters={}
    for k,req in {"PF":["PF"],"PF_mass":["PF","BM"],"wing":["AR","WL"],"joint":["PF","BM","AR","WL"],"acoustic_2":["PF","DUR"]}.items():
        ok=good.copy()
        for x in req:ok&=pvalid(d[cols[x]])
        r=set(n[ok]);rosters[k]=r
        rec.setdefault("same_row_candidates",{})[k]={"species":len(r),"stable_pairs":e.counts(pairs,r,geo)}
    rec["combined_candidate_upper_bound"]={
        "PF":e.counts(pairs,ac|kot|rosters["PF"],geo),
        "PF_mass":e.counts(pairs,ac|kot|rosters["PF_mass"],geo),
        "joint":e.counts(pairs,(ac|kot|rosters["PF_mass"])&(wn|rosters["wing"]),geo)}
def genus(n):return n.split("_")[0]
def pair_list(tab,ix,X):
    pairs=[]
    for g,ss in tab.groupby(lambda n:genus(n),sort=True):
        if len(ss)<3 or ss.Family.nunique()!=1:continue
        pp=list(combinations(sorted(ss.index),2))
        O=[s.geography(X[ix[a]],X[ix[b]])[1] for a,b in pp]
        if np.ptp(O)>1e-12:pairs.extend(pp)
    return pairs
def depth_dist(t,pairs):
    depth={t.root:0.};parent={t.root:None};tips={};todo=[t.root]
    while todo:
        c=todo.pop()
        if c.is_terminal():
            n=s.tip_name(c);assert n not in tips;tips[n]=c
        for k in c.clades:
            l=k.branch_length;assert l is not None and np.isfinite(l) and l>=0
            depth[k]=depth[c]+l;parent[k]=c;todo.append(k)
    assert len(tips)==5831
    names={n for p in pairs for n in p}
    anc={}
    for n in names:
        c=tips[n];z=set()
        while c is not None:z.add(c);c=parent[c]
        anc[n]=z
    out=[]
    for a,b in pairs:
        c=tips[b]
        while c not in anc[a]:c=parent[c]
        dist=depth[tips[a]]+depth[tips[b]]-2*depth[c]
        assert np.isfinite(dist) and dist>=-1e-8
        out.append(max(0.,dist))
    return out
def centroids(X,ix,shape,crs,T,names):
    rr,cc=np.unravel_index(np.flatnonzero(X[[ix[n] for n in names]].any(0)),shape)
    idx=rr*shape[1]+cc
    x=T.c+(cc+.5)*T.a;y=T.f+(rr+.5)*T.e
    lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(x,y)
    assert np.isfinite(lon).all() and np.isfinite(lat).all()
    lon=np.deg2rad(lon);lat=np.deg2rad(lat)
    xyz=np.c_[np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]
    out={}
    for n in names:
        u=xyz[X[ix[n],idx]].mean(0);l=np.linalg.norm(u);assert l>0
        out[n]=u/l
    return out
def feature(tab,pairs,ix,X,ages,centers):
    n=np.asarray(pairs)
    a,b=tab.loc[n[:,0]],tab.loc[n[:,1]]
    g=np.array([genus(x) for x in n[:,0]])
    f=a.Family.to_numpy();assert np.all(f==b.Family.to_numpy())
    grp=Counter(g);wt=np.array([1/grp[x] for x in g])
    areas=np.array([[X[ix[x]].sum() for x in p] for p in pairs],float)
    lm=np.c_[np.log(a.BM.to_numpy(float)),np.log(b.BM.to_numpy(float))]
    la=np.log(areas)
    ov=np.array([s.geography(X[ix[x]],X[ix[y]])[1] for x,y in pairs])
    geo=np.array([np.arccos(np.clip(centers[x]@centers[y],-1,1)) for x,y in pairs])
    pfd=(np.log(a.PF.to_numpy(float))-np.log(b.PF.to_numpy(float)))**2
    def normal(v):
        m=np.average(v,weights=wt);assert m>0;return v/m
    yy={"acoustic":normal(pfd)}
    if {"AR","WL"}<=set(tab):
        w=[]
        for col in ["AR","WL"]:
            v=tab[col].to_numpy(float)
            u=a[col].to_numpy(float);r=b[col].to_numpy(float)
            if col=="WL":v=np.log(v);u=np.log(u);r=np.log(r)
            sd=v.std();assert sd>0
            w.append(((u-r)/sd)**2)
        yy["wing"]=normal(np.mean(w,axis=0));yy["contrast"]=yy["acoustic"]-yy["wing"]
    designs={}
    for age_idx,tag in [(1,"primary"),(0,"age25"),(2,"age75")]:
        age=np.log1p(np.array([ages[p][age_idx] for p in pairs]))
        designs[tag]=np.c_[ov,age,np.abs(lm[:,0]-lm[:,1]),lm.mean(1),np.abs(la[:,0]-la[:,1]),la.mean(1)]
    designs["geographic"]=np.c_[designs["primary"],geo]
    return g,f,wt,ov,yy,designs
def demean(g,m):
    x=m.copy()
    for k in set(g):
        mask=g==k;x[mask]-=x[mask].mean(0)
    return x
def estimate(g,f,w,D,y,bootstrap):
    D=D.copy()
    # Keep overlap in natural [0,1] units; scale nuisance columns.
    sd=D[:,1:].std(0)
    if np.any(sd<=1e-12):return {"status":"CONSTANT_COVARIATE"}
    D[:,1:]=(D[:,1:]-D[:,1:].mean(0))/sd
    x=demean(g,D)*np.sqrt(w[:,None]);v=demean(g,y[:,None])[:,0]*np.sqrt(w)
    p=x.shape[1];fam=sorted(set(f))
    if np.linalg.matrix_rank(x)<p:return {"status":"RANK_DEFICIENT"}
    b=np.linalg.lstsq(x,v,rcond=None)[0]
    G=np.array([x[f==k].T@x[f==k] for k in fam])
    R=np.array([x[f==k].T@v[f==k] for k in fam])
    def solve(gram,rhs):
        if np.linalg.matrix_rank(gram)<p:return None
        return float(np.linalg.solve(gram,rhs)[0])
    loo={k:solve(G.sum(0)-G[i],R.sum(0)-R[i]) for i,k in enumerate(fam)}
    result={"status":"ESTIMATED","overlap_slope":float(b[0]),"nuisance_slopes":b[1:].tolist(),"rank":p,"leave_one_family":loo}
    if bootstrap:
        rng=np.random.default_rng(SEED);vals=[]
        for weights in rng.multinomial(len(fam),np.full(len(fam),1/len(fam)),size=B):
            z=solve(np.tensordot(weights,G,axes=1),weights@R)
            if z is not None and np.isfinite(z):vals.append(z)
        result["bootstrap_valid"]=len(vals)/B
        result["ci95"]=[float(z) for z in np.quantile(vals,[.025,.975])] if len(vals)>=int(.8*B) else None
    return result
def fit(tab,pairs,ix,X,ages,centers):
    if not pairs:return {"status":"NO_INFORMATIVE_GENERA"}
    g,f,w,ov,yy,designs=feature(tab,pairs,ix,X,ages,centers)
    o={"species":len({n for p in pairs for n in p}),"pairs":len(pairs),"genera":len(set(g)),"families":len(set(f)),
       "zero_overlap":int((ov==0).sum()),"partial":int(((ov>0)&(ov<.2)).sum()),"sympatric":int((ov>=.2).sum()),
       "pairs_by_family":dict(Counter(f))}
    if len(pairs)<100 or len(set(g))<15 or len(set(f))<8:
        o["status"]="INSUFFICIENT_CLUSTER_SUPPORT";return o
    o["models"]={k:{a:estimate(g,f,w,D,y,k=="primary") for a,y in yy.items()} for k,D in designs.items()}
    o["status"]="COMPLETE"
    def passed(label):
        p=o["models"]["primary"][label];ci=p.get("ci95")
        return bool(ci and ci[0]>0 and p["overlap_slope"]>0 and all(v is not None and v>0 for v in p["leave_one_family"].values()) and all(o["models"][k][label].get("overlap_slope",-1)>0 for k in ("age25","age75","geographic")))
    o["acoustic_direction_pass"]=passed("acoustic")
    if "contrast" in yy:o["joint_pass"]=passed("acoustic") and passed("contrast")
    return o
def main():
    o={"status":"START","stage":"within-genus overlap and divergence","limits":["not strict sister pairs","not observed coexistence","same literature source overlap","no causal interpretation"]}
    try:
        a=source(o);ns,X,shape,crs,T=read_ranges(o);w=wing(o)
        mapped=set(ns);ac=mapped&set(a.index);wn=mapped&set(w.index);ix={n:i for i,n in enumerate(ns)}
        assert len(ac)==301 and len(ac&wn)==161
        trees=tree_source(o);assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        c=Counter()
        for t in trees:
            tips,ch=s.full_cherries(t);assert mapped<=tips
            c.update(p for p in ch if set(p)<=mapped)
        stable={p for p,n in c.items() if n>=s.MIN_STABILITY}
        geo={p:s.geography(X[ix[p[0]]],X[ix[p[1]]])[0] for p in stable}
        assert len(stable)==158 and e.counts(stable,ac,geo)["pairs"]==14 and e.counts(stable,ac&wn,geo)["pairs"]==3
        o["kotila"]={};k=kotila(o["kotila"],mapped)
        o["zou"]={};zou(o["zou"],mapped,stable,geo,ac,wn,set(k.index))
        o["source_overlap_species"]=len(set(k.index)&ac)
        o["status"]="PUBLISHER_EXPLICIT_SUPPORT";save(o)
        print("CONGENERIC_SUPPORT",json.dumps({"kotila":o["kotila"],"zou":o["zou"],"source_overlap_species":o["source_overlap_species"]},allow_nan=False),flush=True)
        ca=a.loc[sorted(ac),["PF","BM","Family"]].copy()
        ca.PF=num(ca.PF);ca.BM=num(ca.BM)
        assert pvalid(ca.PF).all() and pvalid(ca.BM).all()
        j=ca.loc[sorted(ac&wn)].join(w[["AR","WL_N_m2"]].rename(columns={"WL_N_m2":"WL"}))
        assert j[["AR","WL"]].apply(pvalid).all().all()
        tabs={"castro_broad":ca,"castro_joint":j,"kotila":k}
        pp={name:pair_list(t,ix,X) for name,t in tabs.items()}
        union=sorted(set(p for v in pp.values() for p in v))
        o["pair_support"]={name:len(v) for name,v in pp.items()}
        o["status"]="PAIR_SUPPORT";save(o)
        if not union:raise ValueError("no informative pairs")
        distance=np.array([depth_dist(t,union) for t in trees])
        q=np.quantile(distance,[.25,.5,.75],axis=0)
        ages={p:q[:,i] for i,p in enumerate(union)}
        centers=centroids(X,ix,shape,crs,T,sorted({n for p in union for n in p}))
        o["cohorts"]={}
        for name,tab in tabs.items():
            o["cohorts"][name]=fit(tab,pp[name],ix,X,ages,centers)
            o["status"]="FITTED_"+name;save(o)
        o["status"]="COMPLETE";save(o)
        print("CONGENERIC_RESULT",json.dumps(o["cohorts"],allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:220];save(o);raise
if __name__=="__main__":main()
