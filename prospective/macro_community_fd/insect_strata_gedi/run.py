"""Frozen structure increment for strictly invertebrate-feeding mapped assemblages."""
import json,sys,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import blob,META
from latitude_control import balanced_weights,native_block_folds,source_analog,calibrated_loss,project_simplex,compare
OUT=Path("insect_gedi_results.json")
CACHE=Path("v32_archive/prospective/macro_community_fd/v32_strategy_components")
GRAINS=(5,10)
def save(o):OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
def load(tag,h):
    p=CACHE/(tag+"_cells.npz");assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    with np.load(p,allow_pickle=False) as a:return {k:a[k] for k in a.files}
def blockids(rc,g):return np.unique(rc//g,axis=0,return_inverse=True)[1]
def get_support(rc,reg,g):
    b=blockids(rc,g);info={}
    for r in sorted(set(reg)):
        q=reg==r;f=native_block_folds(rc[q],g)
        folds=[dict(cells=int((f==k).sum()),blocks=len(set(b[q][f==k]))) for k in range(5)]
        info[r]=dict(cells=int(q.sum()),blocks=len(set(b[q])),folds=folds,
                     admitted=bool(q.sum()>=100 and len(set(b[q]))>=10 and all(t["cells"]>=30 and t["blocks"]>=2 for t in folds)))
    return info
def ridge(X,Y,tr,te,w,pen,project):
    x=X[tr];xt=X[te];mu=w@x;sd=np.sqrt(w@((x-mu)**2))
    valid=sd>1e-12;sd[~valid]=1
    z=(x-mu)/sd;zt=(xt-mu)/sd
    z[:,~valid]=0;zt[:,~valid]=0
    z=np.c_[z,z*z];zt=np.c_[zt,zt*zt]
    mm=w@z;ss=np.sqrt(w@((z-mm)**2));valid=ss>1e-12;ss[~valid]=1
    z=(z-mm)/ss;zt=(zt-mm)/ss;z[:,~valid]=0;zt[:,~valid]=0
    ym=w@Y[tr];lhs=z.T@(w[:,None]*z)+pen*np.eye(z.shape[1])
    rhs=z.T@(w[:,None]*(Y[tr]-ym))
    coef=np.linalg.solve(lhs,rhs)
    assert np.max(abs(lhs@coef-rhs))<1e-8
    pred=ym+zt@coef
    return project_simplex(pred) if project else pred
def score(d,features,Y,pen,project,expected_regions,primary=False):
    rc,reg=d["rc"],d["reg"];out={}
    for g in GRAINS:
        b=blockids(rc,g);support=get_support(rc,reg,g)
        admitted=[r for r,s in support.items() if s["admitted"]]
        if len(admitted)<(6 if primary else 4):
            out[str(g)]={"status":"support_stop","support":support};continue
        if primary:assert set(admitted)==set(expected_regions)
        by={};cat={}
        for r in admitted:
            q=reg==r;X=features[q];y=Y[q];bb=b[q];f=native_block_folds(rc[q],g);sc=np.full((len(y),4,4),np.nan)
            for k in range(5):
                te=f==k;tr=~te;assert not set(bb[te])&set(bb[tr])
                w=balanced_weights(reg[q][tr],bb[tr]);ym=w@y[tr];pred=[np.broadcast_to(ym,y[te].shape)]
                for n in [10,14,15]:pred.append(ridge(X[:,:n],y,tr,te,w,pen,project))
                for i,p in enumerate(pred):sc[te,i]=(y[te]-p)**2
            assert np.isfinite(sc).all()
            a=np.einsum("i,imc->mc",balanced_weights(reg[q],bb),sc)
            by[r]=dict(zip(("N","B","H","V"),a.sum(1).tolist()))
            cat[r]=dict(zip(("N","B","H","V"),a.tolist()))
        a={k:np.array([row[k] for row in by.values()]) for k in ("N","B","H","V")}
        cs={f"{k}_vs_{j}":compare(a[j],a[k]) for k,j in [("B","N"),("H","B"),("V","H"),("V","N")]}
        out[str(g)]={"status":"scored","support":support,"MSE":{k:float(x.mean()) for k,x in a.items()},"regions":by,"category_mse":cat,"comparisons":cs}
    return out
def gate(scores,minimum=4):
    if not all(x["status"]=="scored" for x in scores.values()):return False
    return all(x["comparisons"]["V_vs_H"]["percent_lower_mse"]>0 and x["comparisons"]["V_vs_N"]["percent_lower_mse"]>0 and x["comparisons"]["V_vs_H"]["regions_improved"]>=minimum and x["comparisons"]["V_vs_H"]["min_omit_one_mean_gain"]>0 for x in scores.values())
def transfer(d,features,Y):
    rc,reg=d["rc"],d["reg"];out={}
    for g in GRAINS:
        b=blockids(rc,g);support=get_support(rc,reg,g)
        admitted=[r for r,s in support.items() if s["admitted"]]
        if len(admitted)!=6:
            out[str(g)]={"status":"support_stop","support":support};continue
        by={}
        for r in admitted:
            tar=reg==r;tr=~tar&~np.isin(b,b[tar]);f=native_block_folds(rc[tar],g)
            if any((tr&(reg==rr)).sum()<64 for rr in admitted if rr!=r):
                out[str(g)]={"status":"donor_stop","support":support};break
            scores={"T":calibrated_loss(None,Y[tar],b[tar],f,1)}
            for name,X in [("H",features[:,np.r_[1,4:14]]),("V",features[:,np.r_[1,4:15]])]:
                pred=source_analog(X,Y,reg,b,tr,tar,False)
                scores[name]=calibrated_loss(pred,Y[tar],b[tar],f,1)
            by[r]=scores
        if len(by)!=6:continue
        a={k:np.array([row[k] for row in by.values()]) for k in ("T","H","V")}
        out[str(g)]={"status":"scored","regions":by,"MSE":{k:float(x.mean()) for k,x in a.items()},"comparisons":{f"{k}_vs_{j}":compare(a[j],a[k]) for k,j in [("H","T"),("V","H"),("V","T")]}}
    return out
def make_cohort(d,tab,names,R,shape,family,veg,vc,threshold,onlyfamily=None):
    ids=[names.index(n) for n in tab.index]
    c=np.ravel_multi_index(d["rc"].T,shape);M=R[np.ix_(ids,c)].T.astype(float)
    diet=tab[v.COARSE].to_numpy(float);S=np.eye(4)[[v.STRATA.index(s) for s in tab.stratum]]
    J=(diet[:,:,None]*S[:,None,:]).reshape(len(tab),12)
    assert np.max(abs(M/M.sum(1)[:,None]@J-d["Y_raw"]))<1e-12
    fam=np.array([family[n] for n in tab.index])
    keep=(tab["dphy_invertebrate"].to_numpy()>=threshold)
    if onlyfamily:keep&=fam==onlyfamily
    m=M[:,keep];s=S[keep];fam=fam[keep]
    valid=(m.sum(1)>=5)&(vc[c]>=.5)&np.isfinite(veg[c]).all(1)
    y=np.zeros((len(M),4));f=np.zeros_like(y)
    p=m[valid]/m[valid].sum(1)[:,None];y[valid]=p@s
    _,g=np.unique(fam,return_inverse=True);means=np.zeros((g.max()+1,4));np.add.at(means,g,s);means/=np.bincount(g)[:,None]
    f[valid]=p@means[g];res=y-f
    assert np.allclose(y[valid].sum(1),1) and np.allclose(res[valid].sum(1),0,atol=1e-12)
    x=np.c_[d["lat"],abs(d["lat"]),np.sin(np.radians(d["lon"])),np.cos(np.radians(d["lon"])),d["X"],
          np.log1p(veg[c,0]),veg[c,1],np.log1p(veg[c,2]),vc[c],veg[c,3]]
    assert x.shape[1]==15 and np.isfinite(x[valid]).all()
    return dict(d=d,X=x,Y=y,res=res,valid=valid,woody=(veg[c,0]>5)&(veg[c,1]>=.3),n=int(keep.sum()),families=len(set(fam)))
def evaluate(co,mask,primary=False,include_transfer=False,pen_sensitivity=False):
    d={k:co["d"][k][mask] for k in ("rc","reg","lat","lon","X")}
    x=co["X"][mask];out={"cells":int(mask.sum()),"species_roster":co["n"],"families":co["families"],"region_cells":{r:int((d["reg"]==r).sum()) for r in sorted(set(d["reg"]))}}
    for domain,project in [("Y",True),("res",False)]:
        y=co[domain][mask]
        out[domain]=score(d,x,y,.1,project,sorted(set(co["d"]["reg"])),primary)
        out[domain+"_gate"]=gate(out[domain])
        if pen_sensitivity:out[domain+"_pen001"]=score(d,x,y,.01,project,sorted(set(co["d"]["reg"])),primary)
    if include_transfer:out["transfer"]=transfer(d,x,co["Y"][mask])
    return out
def main():
    out={"status":"START","scope":"potential range composition; nominal strata not measured flight height","category_order":v.STRATA};save(out)
    h=json.loads((ROOT/"v32_latitude/latitude_results.json").read_text())["inputs_sha256"]
    ds={k:load(k,h[k]) for k in ("primary","broad")}
    rec={};names,R,shape,crs,T=v.read_ranges(rec);assert len(names)==1141
    w=v.wing(rec);a,b,_=v.acquire(rec);tab=v.mapping(a,b,names,w,rec).sort_index()
    tabs={"broad":tab,"primary":tab.loc[tab.index.intersection(w.index)].sort_index()}
    assert len(tab)==1034 and len(tabs["primary"])==234
    raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
    m=pd.read_csv(Path("phylacine")/META);fam=dict(zip(m["Binomial.1.2"].str.strip().str.casefold(),m["Family.1.2"].str.strip().str.casefold()))
    tx,ty=v.edges(T,shape);veg,vc=v.gedi(rec,tx,ty)
    assert {k:v0["sha256"] for k,v0 in rec["GEDI"]["metrics"].items()}==v.ENV_HASH
    assert rec["GEDI"]["common_native_pixels"]==749456
    # Original broad map support already enforces GEDI latitude and coverage.
    c=np.ravel_multi_index(ds["broad"]["rc"].T,shape)
    assert (vc[c]>=.5).all() and np.isfinite(veg[c]).all()
    cc={k:make_cohort(ds[k],tabs[k],names,R,shape,fam,veg,vc,1.) for k in ds}
    assert cc["broad"]["valid"].sum()==7087
    out["source_receipt"]=rec;out["cohorts"]={}
    co=cc["broad"]
    out["cohorts"]["broad_strict"]=evaluate(co,co["valid"],primary=True,include_transfer=True,pen_sensitivity=True);save(out)
    out["cohorts"]["broad_strict_woody"]=evaluate(co,co["valid"]&co["woody"]);save(out)
    co80=make_cohort(ds["broad"],tabs["broad"],names,R,shape,fam,veg,vc,.8)
    assert co80["valid"].sum()==7115
    out["cohorts"]["broad_ge80"]=evaluate(co80,co80["valid"]);save(out)
    keys={k:{tuple(c):i for i,c in enumerate(ds[k]["rc"])} for k in ds}
    shared=sorted(set(keys["primary"])&set(keys["broad"]))
    rows=[q for q in shared if all(cc[k]["valid"][keys[k][q]] for k in ds)]
    assert len(rows)==5860
    for k in ds:
        mask=np.zeros(len(ds[k]["rc"]),bool);mask[[keys[k][q] for q in rows]]=True
        out["cohorts"]["common_strict_"+k]=evaluate(cc[k],mask);save(out)
    fv=make_cohort(ds["broad"],tabs["broad"],names,R,shape,fam,veg,vc,1.,"vespertilionidae")
    out["cohorts"]["broad_vespertilionidae"]=evaluate(fv,fv["valid"]);save(out)
    out["status"]="COMPLETE";save(out)
    summary={}
    for k,q in out["cohorts"].items():
        summary[k]={x:q[x] for x in ("cells","species_roster","families","region_cells","Y_gate","res_gate")}
        for domain in ("Y","res","Y_pen001","res_pen001","transfer"):
            if domain not in q:continue
            summary[k][domain]={g:{"status":d["status"],"MSE":d.get("MSE"),"regions":d.get("regions"),"comparisons":d.get("comparisons"),"admitted":list(d.get("regions",{}))} for g,d in q[domain].items()}
    print("GEDI_INSECT_RESULT="+json.dumps(summary,allow_nan=False),flush=True)
if __name__=="__main__":main()
