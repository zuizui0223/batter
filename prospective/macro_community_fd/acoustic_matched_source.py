"""Diagnostic source-gap decomposition with canonical family taxonomy and fixed pair scale."""
from collections import Counter
from pathlib import Path
import json
import numpy as np
import pandas as pd
import acoustic_congeneric_overlap as v
import acoustic_sister_census as s
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges
from macro_fd_v10_phylo import tree_source
OUT=Path("acoustic_matched_source.json")

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MATCHED_SOURCE_STAGE",o["status"],flush=True)

def canonical(tab, fam):
    assert tab.index.is_unique and set(tab.index)<=set(fam.index)
    x=tab.copy();old=x.Family.astype(str)
    x.Family=fam.loc[x.index].to_numpy()
    c=Counter(str(a)+" -> "+str(b) for a,b in zip(old,x.Family))
    return x,dict(sorted(c.items()))

def agreement(c,k,col):
    a=np.log(c[col].to_numpy(float));b=np.log(k[col].to_numpy(float));d=b-a
    return {"species":len(a),"log_pearson":float(np.corrcoef(a,b)[0,1]),
            "median_abs_log_ratio":float(np.median(np.abs(d))),
            "median_signed_log_ratio_K_over_C":float(np.median(d)),
            "absolute_log_ratio_q90":float(np.quantile(np.abs(d),.9))}

def raw_y(tab,pairs):
    a,b=np.asarray(pairs).T
    return (np.log(tab.loc[a,"PF"].to_numpy(float))-np.log(tab.loc[b,"PF"].to_numpy(float)))**2

def weight(pairs):
    g=[v.genus(a) for a,b in pairs];n=Counter(g)
    return np.array([1/n[x] for x in g])

def make_data(tab,pairs,ix,X,ages,centers,scale):
    g,f,w,ov,_,D=v.feature(tab,pairs,ix,X,ages,centers)
    y=raw_y(tab,pairs)/scale
    return g,f,w,ov,D,y

def support(g,f,ov):
    n=len(g);ng=len(set(g));nf=len(set(f))
    return {"pairs":n,"genera":ng,"families":nf,
            "family_pairs":dict(Counter(f)),
            "zero_overlap":int((ov==0).sum()),"partial":int(((ov>0)&(ov<.2)).sum()),
            "sympatric":int((ov>=.2).sum()),"inference_support":bool(n>=100 and ng>=15 and nf>=8)}

def model(data):
    g,f,w,ov,D,y=data;sup=support(g,f,ov)
    out={"support":sup,"models":{}}
    for tag in ("primary","geographic"):
        a=v.estimate(g,f,w,D[tag],y,sup["inference_support"])
        a["interpretation"]="cluster_bootstrap_diagnostic" if sup["inference_support"] and a.get("ci95") is not None else "descriptive_only"
        out["models"][tag]=a
    return out

def swap(a,b):
    # Frequency from a, mass from b, canonical family and species identical.
    assert a.index.equals(b.index) and np.all(a.Family==b.Family)
    t=a.copy();t.BM=b.BM
    return t

def difference(a,b):
    g,f,w,ov,D,y=a;gg,ff,ww,oo,DD,yy=b
    assert np.array_equal(g,gg) and np.array_equal(f,ff) and np.array_equal(w,ww) and np.array_equal(ov,oo)
    assert all(np.allclose(D[k],DD[k],atol=1e-12) for k in D)
    return g,f,w,ov,D,y-yy

def decomposition(m,tag):
    def beta(k):
        return m[k]["models"][tag].get("overlap_slope")
    a={k:beta(k) for k in ("Cfull","Kfull","CC","CK","KC","KK")}
    if any(x is None for x in a.values()):return {"status":"RANK_OR_SUPPORT_STOP"}
    total=a["Kfull"]-a["Cfull"]
    roster=(a["Kfull"]-a["KK"])+(a["CC"]-a["Cfull"])
    frequency=.5*((a["KC"]-a["CC"])+(a["KK"]-a["CK"]))
    mass=.5*((a["CK"]-a["CC"])+(a["KK"]-a["KC"]))
    assert abs(total-roster-frequency-mass)<1e-9
    return {"status":"ALGEBRAIC_DIAGNOSTIC","total":total,"roster_component":roster,
            "frequency_component":frequency,"mass_component":mass,"slopes":a}

def main():
    o={"status":"START","stage":"matched-source overlap slope diagnosis",
       "limits":["diagnostic not confirmation","roster term includes weights and covariates","common-source publications overlap","no coexistence or causation inference"]}
    try:
        a=source(o);ns,X,shape,crs,T=read_ranges(o);mapped=set(ns);ix={n:i for i,n in enumerate(ns)}
        meta=pd.read_csv("phylacine/Data/Ranges/Spatial_metadata.csv")
        meta=meta.loc[meta["Order.1.2"].eq("Chiroptera"),["Binomial.1.2","Family.1.2"]].copy()
        meta["name"]=meta["Binomial.1.2"].str.strip().str.casefold()
        assert meta.name.is_unique
        fam=meta.set_index("name")["Family.1.2"]
        assert set(ns)<=set(fam.index) and fam.loc[ns].notna().all()
        ac=set(a.index)&mapped
        c=a.loc[sorted(ac),["PF","BM","Family"]].copy()
        c.PF=v.num(c.PF);c.BM=v.num(c.BM)
        assert v.pvalid(c.PF).all() and v.pvalid(c.BM).all() and len(c)==301
        o["kotila_source"]={};k=v.kotila(o["kotila_source"],mapped);assert len(k)==224
        common=sorted(set(c.index)&set(k.index));assert len(common)==134
        c,cc=canonical(c,fam);k,kk=canonical(k,fam)
        o["taxonomy_crosswalk"]={"Castro":cc,"Kotila":kk}
        C=c.loc[common];K=k.loc[common]
        o["rosters"]={"Castro":len(c),"Kotila":len(k),"common":len(common)}
        o["agreement"]={col:agreement(C,K,col) for col in ("PF","BM")}
        o["call_type_census"]={"Castro":a.loc[c.index,"Ech.T"].astype(str).value_counts().to_dict(),
                               "common":a.loc[common,"Ech.T"].astype(str).value_counts().to_dict()}
        pp={"Cfull":v.pair_list(c,ix,X),"Kfull":v.pair_list(k,ix,X),"common":v.pair_list(C,ix,X)}
        assert pp["common"]==v.pair_list(K,ix,X)
        o["pair_counts"]={z:len(p) for z,p in pp.items()}
        assert all(len(p)>0 for p in pp.values())
        scale=.5*sum(np.average(raw_y(tab,pp[z]),weights=weight(pp[z])) for z,tab in (("Cfull",c),("Kfull",k)))
        assert np.isfinite(scale) and scale>0
        o["response_scale"]=float(scale)
        o["status"]="MATCHED_ROSTER";save(o)
        trees=tree_source(o);assert o["tree_source"]["release_sha256"]=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
        allp=sorted(set(p for z in pp.values() for p in z))
        dist=np.array([v.depth_dist(t,allp) for t in trees]);q=np.quantile(dist,[.25,.5,.75],axis=0)
        ages={p:q[:,i] for i,p in enumerate(allp)}
        centers=v.centroids(X,ix,shape,crs,T,sorted({n for p in allp for n in p}))
        tabs={"Cfull":c,"Kfull":k,"CC":C,"CK":swap(C,K),"KC":swap(K,C),"KK":K}
        dat={z:make_data(t,pp[z if z in ("Cfull","Kfull") else "common"],ix,X,ages,centers,scale) for z,t in tabs.items()}
        o["models"]={z:model(d) for z,d in dat.items()}
        o["matched_frequency_difference"]={"Castro_mass":model(difference(dat["KC"],dat["CC"])),
                                          "Kotila_mass":model(difference(dat["KK"],dat["CK"]))}
        o["decomposition"]={tag:decomposition(o["models"],tag) for tag in ("primary","geographic")}
        o["status"]="COMPLETE_DIAGNOSTIC";save(o)
        print("MATCHED_SOURCE_SUMMARY",json.dumps({z:o[z] for z in ("taxonomy_crosswalk","rosters","agreement","call_type_census","pair_counts","response_scale","models","matched_frequency_difference","decomposition")},allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:180];save(o);raise

if __name__=="__main__":main()
