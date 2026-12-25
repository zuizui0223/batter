#!/usr/bin/env python3
"""All-species hierarchical geographic turnover. No trait selection or local-height inference."""
import argparse,io,json,sys
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"functional_beta_geography"))
import functional_beta as fb

BASE=["terrain","amount","local_climate","richness_ratio","log_richness","shot_diff","shot_mean","step","row_step","col_step"]
AXES=["climate","vertical"]
COMP=["species_T","family_T","extra_genus","extra_species"]
def need(x,m):
    if not x:raise ValueError(m)
def tv(D,lab):
    n=len(lab);A=csr_matrix((np.ones(n),(np.arange(n),lab)),shape=(n,int(lab.max()+1)))
    X=D@A
    return .5*np.asarray(abs(X).sum(1)).ravel()
def labels(names,fam,root):
    meta=pd.read_csv(root/"Data/Ranges/Spatial_metadata.csv")
    meta["name"]=meta["Binomial.1.2"].str.lower()
    q=meta.set_index("name").loc[names]
    genera=q["Genus.1.2"].str.lower().tolist()
    need(genera==[n.split("_")[0] for n in names],"genus metadata")
    need(q["Family.1.2"].str.lower().tolist()==fam,"family metadata")
    need(q.groupby("Genus.1.2")["Family.1.2"].nunique().max()==1,"genus nested in family")
    return np.unique(fam,return_inverse=True)[1],np.unique(genera,return_inverse=True)[1],genera

def edges(env,sc,M,flab,glab,setting):
    cell=env.cell.to_numpy();cnt=M[:,cell].sum(0)
    threshold=10 if setting=="richer" else 5
    ok=cnt>=threshold
    P=M[:,cell].T.astype(float)/np.maximum(cnt,1)[:,None]
    lookup={(r,int(a),int(b)):i for i,(r,a,b) in enumerate(zip(env.region,env.row,env.col))}
    offs=[(0,1),(1,0)]+([(1,1),(1,-1)] if setting=="queen" else [])
    rows=[];ends=[]
    for i,r in env.iterrows():
        if not ok[i]:continue
        for dr,dc in offs:
            j=lookup.get((r.region,int(r.row)+dr,int(r.col)+dc))
            if j is None or not ok[j]:continue
            delta=sc.iloc[i]-sc.iloc[j]
            rms=lambda cols:float(np.sqrt(np.mean(delta[cols].to_numpy()**2)))
            bi,bj=sorted((r.block,env.iloc[j].block))
            rows.append({"region":r.region,"blockpair":bi+"|"+bj,"testblock":bi,
                "cell_a":int(cell[i]),"cell_b":int(cell[j]),"block_a":r.block,"block_b":env.iloc[j].block,
                "richness_a":int(cnt[i]),"richness_b":int(cnt[j]),
                "climate":rms(fb.CLIM),"vertical":rms(fb.VERT),"terrain":rms(["mean10","log_sd10"]),
                "amount":rms(fb.AMOUNT),"local_climate":rms(["log_"+x for x in fb.LOCAL]),
                "richness_ratio":abs(np.log(cnt[i]/cnt[j])),"log_richness":.5*(np.log(cnt[i])+np.log(cnt[j])),
                "shot_diff":rms(fb.SHOT),"shot_mean":float(.5*(sc.iloc[i][fb.SHOT].mean()+sc.iloc[j][fb.SHOT].mean())),
                "step":float(np.hypot(dr,dc)),"row_step":dr,"col_step":abs(dc)})
            ends.append((i,j))
    d=pd.DataFrame(rows);ends=np.array(ends,int)
    D=csr_matrix(P[ends[:,0]]-P[ends[:,1]])
    s=.5*np.asarray(abs(D).sum(1)).ravel();g=tv(D,glab);f=tv(D,flab)
    need(np.max(abs(np.asarray(D.sum(1)).ravel()))<1e-12,"mass conservation")
    need(np.min(s-g)>-1e-12 and np.min(g-f)>-1e-12 and np.min(f)>=0,"nested contraction")
    d["species_T"]=s;d["genus_T"]=g;d["family_T"]=f
    d["extra_genus"]=g-f;d["extra_species"]=s-g
    # Independent closed form: uniform assemblage overlap.
    a=M[:,cell[ends[:,0]]];b=M[:,cell[ends[:,1]]]
    expected=1-(a&b).sum(0)/np.maximum(cnt[ends[:,0]],cnt[ends[:,1]])
    err=float(np.max(abs(expected-s)));need(err<1e-12,"species closed form replay")
    need(not d.duplicated(["cell_a","cell_b"]).any(),"unique edges")
    # Independently aggregate a deterministic representative edge directly by family/genus.
    for i in np.linspace(0,len(d)-1,min(100,len(d)),dtype=int):
        aa,bb=ends[i]
        for lab,t in ((flab,f),(glab,g)):
            pa=np.bincount(lab,weights=P[aa]);pb=np.bincount(lab,weights=P[bb])
            need(abs(.5*abs(pa-pb).sum()-t[i])<1e-12,"direct label aggregation")
    support=[]
    for r in sorted(env.region.unique()):
        ix=(d.region==r).to_numpy();ec=np.unique(ends[ix]);sp=int((M[:,cell[ec]].sum(1)>0).sum())
        nb=d.loc[ix,"blockpair"].nunique();n=int(ix.sum())
        support.append({"region":r,"eligible_cells":int((ok&(env.region==r)).sum()),"edges":n,
            "zero_species_edges":int((s[ix]<1e-12).sum()),"blockpairs":int(nb),"species":sp,
            "admit":bool(n>=100 and nb>=20 and sp>=20)})
    use=d.region.isin([r["region"] for r in support if r["admit"]]).to_numpy()
    return d.loc[use].reset_index(drop=True),D[use],ends[use],support,err

def fit(d,columns,conditional=False):
    w=fb.wts(d);base=BASE+(["species_T"] if conditional else [])
    X=fb.matrix(d,base+AXES,w);Y=d[columns].to_numpy()
    WX=X*np.sqrt(w[:,None]);rank=np.linalg.matrix_rank(WX,tol=1e-10)
    meta={"rank":int(rank),"blockpairs":int(d.blockpair.nunique())}
    if rank>=d.blockpair.nunique():return {"status":"SUPPORT_STOP",**meta},None
    forms=[]
    for j,k in enumerate(AXES):
        ix=X.shape[1]-2+j
        Z=np.delete(X,ix,axis=1);v=X[:,ix]-Z@np.linalg.lstsq(Z*np.sqrt(w[:,None]),X[:,ix]*np.sqrt(w),rcond=1e-10)[0]
        den=float(w@(v*v));meta[k+"_residual_sd"]=float(np.sqrt(max(den,0)))
        if den<.01:return {"status":"SUPPORT_STOP",**meta},None
        forms.append(w*v/den)
    A=np.stack(forms);B=A@Y
    check=np.linalg.lstsq(WX,Y*np.sqrt(w[:,None]),rcond=1e-10)[0][-2:]
    err=float(np.max(abs(B-check)));need(err<1e-10,"direct regression replay")
    if not conditional:need(np.max(abs(B[:,0]-B[:,1:].sum(1)))<1e-10,"hierarchy coefficients")
    return {"status":"EVALUATED",**meta,"effects":{k:dict(zip(columns,B[j].tolist())) for j,k in enumerate(AXES)},
            "vertical_minus_climate":dict(zip(columns,(B[1]-B[0]).tolist())),"regression_replay_error":err},A

def summarize(d):
    w=fb.wts(d);means=w@d[COMP].to_numpy()
    need(abs(means[0]-means[1:].sum())<1e-12,"mean identity")
    return {"means":dict(zip(COMP,means.tolist())),"shares":dict(zip(COMP[1:],(means[1:]/means[0]).tolist()))}

def strata(M,env):
    sig=np.zeros(M.shape[0],int)
    for j,r in enumerate(sorted(env.region.unique())):
        c=env.loc[env.region==r,"cell"].to_numpy()
        sig|=(M[:,c].any(1).astype(int)<<j)
    size=M.sum(1);groups=[]
    for s in np.unique(sig):
        ix=np.flatnonzero(sig==s)
        # average ranks ensure tied range sizes never split.
        pct=pd.Series(size[ix]).rank(method="average",pct=True).to_numpy()
        quart=np.clip(np.ceil(pct*4).astype(int)-1,0,3)
        for q in np.unique(quart):groups.append(ix[quart==q])
    need(sum(map(len,groups))==len(size),"stratum partition")
    return groups,{"strata":len(groups),"movable_species":sum(len(g) for g in groups if len(g)>1),
        "movable_label_species":None,"min_stratum":min(map(len,groups)),"max_stratum":max(map(len,groups))}

def null(D,A,flab,glab,groups,observed):
    rng=np.random.default_rng(20261203);contrast=A[1]-A[0];draws=[]
    for j in range(999):
        p=np.arange(len(flab))
        for ix in groups:
            if len(ix)>1:p[ix]=rng.permutation(ix)
        if j in (0,998):
            need(np.array_equal(np.bincount(flab[p]),np.bincount(flab)) and np.array_equal(np.bincount(glab[p]),np.bincount(glab)),"label counts")
            for ix in groups:
                need(np.array_equal(np.sort(p[ix]),np.sort(ix)),"stratum permutation")
        f=tv(D,flab[p]);g=tv(D,glab[p])
        need(np.min(g-f)>-1e-12,"null nested")
        draws.append([contrast@f,contrast@g])
    draws=np.asarray(draws)
    out=[]
    for j,k in enumerate(["family_T","genus_T"]):
        a=draws[:,j];obs=observed[k]
        lo=(1+int((a<=obs).sum()))/1000;hi=(1+int((a>=obs).sum()))/1000
        out.append({"endpoint":k,"observed":obs,"null_mean":float(a.mean()),"null_interval":np.quantile(a,[.025,.975]).tolist(),"p":min(1,2*min(lo,hi))})
    order=np.argsort([r["p"] for r in out]);prev=0.
    for j,i in enumerate(order):
        prev=max(prev,min(1.,(2-j)*out[i]["p"]));out[i]["p_holm"]=prev
    return out,draws
def main():
    p=argparse.ArgumentParser();p.add_argument("--phylacine",type=Path,required=True);p.add_argument("--v78",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    raw,=fb.archived(a.v78,fb.ENVZIP,[("full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")])
    env=pd.read_csv(io.BytesIO(raw));need(len(env)==2487 and env.block.nunique()==232 and not env.duplicated(["row","col"]).any(),"environment roster")
    env["cell"]=env.row*360+env.col;env,sc=fb.env_features(env)
    names,fam,M,audit=fb.ranges(a.phylacine);need(audit["range_count_sum"]==335117,"range total")
    flab,glab,genera=labels(names,fam,a.phylacine)
    groups,meta=strata(M,env);meta["movable_label_species"]=sum(len(ix) for ix in groups if len(set(glab[ix]))>1)
    result={"status":"COMPLETE","range_audit":audit,"families":len(set(flab)),"genera":len(set(glab)),"environment_cells":len(env),"environment_blocks":int(env.block.nunique()),"null_support":meta,"settings":[]}
    for setting in ("rook","queen","richer"):
        d,D,ends,support,replay=edges(env,sc,M,flab,glab,setting)
        r={"setting":setting,"support":support,"edges":len(d),"unique_cells":int(len(np.unique(ends))),"species":int((M[:,env.cell.to_numpy()[np.unique(ends)]].sum(1)>0).sum()),"closed_form_replay":replay,"status":"SUPPORT_STOP"}
        if len(d) and d.region.nunique()==4:
            r.update(status="EVALUATED",pooled=summarize(d),regional={},omission={})
            r["raw_effects"],_=fit(d,COMP)
            r["conditional"],A=fit(d,["family_T","genus_T"],True)
            for reg in sorted(d.region.unique()):
                ix=(d.region==reg).to_numpy();rr=d.loc[ix].reset_index(drop=True);oo=d.loc[~ix].reset_index(drop=True)
                r["regional"][reg]={"summary":summarize(rr),"raw":fit(rr,COMP)[0],"conditional":fit(rr,["family_T","genus_T"],True)[0]}
                r["omission"][reg]={"raw":fit(oo,COMP)[0],"conditional":fit(oo,["family_T","genus_T"],True)[0]}
            if setting=="rook":
                if A is not None:
                    r["null"],draws=null(D,A,flab,glab,groups,r["conditional"]["vertical_minus_climate"])
                    pd.DataFrame(draws,columns=["family_T","genus_T"]).to_csv(a.out/"null_draws.csv",index=False)
                r["prediction_total"]=fb.cv(d,d[["species_T"]].to_numpy(),ends,env,BASE)
                r["prediction_hierarchy"]=fb.cv(d,d[["family_T","genus_T"]].to_numpy(),ends,env,BASE+["species_T"])
                d.to_csv(a.out/"edges.csv",index=False)
        result["settings"].append(r)
    first=result["settings"][0]
    for row in first.get("null",[]):
        k=row["endpoint"];sg=np.sign(row["observed"])
        vals=[x["conditional"] for x in first["regional"].values()]+[x["conditional"] for x in first["omission"].values()]+[x.get("conditional",{}) for x in result["settings"][1:]]
        row["admission_pass"]=bool(row["p_holm"]<.05 and sg!=0 and all(x.get("status")=="EVALUATED" and np.sign(x["vertical_minus_climate"][k])==sg for x in vals))
    (a.out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("TAXONOMIC_BETA_RESULT "+json.dumps(result,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
