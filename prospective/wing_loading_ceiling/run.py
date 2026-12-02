"""Frozen mapped wing-loading upper-tail analysis; see PROTOCOL_V1.md."""
import hashlib, io, json, sys, zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

sys.path.insert(0,str(Path("prior/prospective/macro_community_fd").resolve()))
import macro_fd_v55b_regional_exposure_prediction as prior

OUT=Path("wing_ceiling_output")
OUT.mkdir(exist_ok=True)
R={"status":"START","primary_pass":False,"scope":"expert mapped potential assemblages; not physical exclusion or actual flight","analyses":{}}
SEED=20261202
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("WING_CEILING_STAGE="+R["status"],flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def match_group(ix,rc,pavd,X):
    p=pavd[ix];med=np.median(p)
    low=ix[p<med];high=ix[p>med]
    if not len(low) or not len(high):return []
    dd=X[high,None,:]-X[None,low,:]
    rms=np.sqrt(np.mean(dd**2,axis=2));mx=np.max(np.abs(dd),axis=2)
    dist=np.linalg.norm(rc[high,None,:]-rc[None,low,:],axis=2)
    ok=(pavd[high,None]-pavd[None,low]>=.05-1e-12)&(dist<=8)&(rms<=.35)&(mx<=.75)
    if not ok.any():return []
    cost=np.where(ok,rms+.25*dist/8,1e6)
    h,l=linear_sum_assignment(cost)
    return [(int(high[i]),int(low[j]),float(rms[i,j]),float(mx[i,j]),float(dist[i,j])) for i,j in zip(h,l) if ok[i,j]]

def trait_metrics(m,traits,idx):
    # All pairs have at least ten species; quantile interpolation exactly matches numpy's linear method.
    pres=m[:,idx]==1
    n=pres.sum(0)
    need((n>=10).all(),"richness")
    out={}
    for key,t in traits.items():
        order=np.argsort(t,kind="stable");s=t[order];b=pres[order]
        cs=np.cumsum(b,axis=0,dtype=np.int16)
        for q in (.1,.5,.9,1.):
            pos=(n-1)*q;lo=np.floor(pos).astype(int);hi=np.ceil(pos).astype(int)
            a=s[np.argmax(cs>lo[None,:],axis=0)];z=s[np.argmax(cs>hi[None,:],axis=0)]
            out[key+"_q"+str(int(q*100))]=a+(pos-lo)*(z-a)
        out[key+"_mean"]=(t[:,None]*pres).sum(0)/n
        out[key+"_upper_spread"]=out[key+"_q90"]-out[key+"_q50"]
    return pd.DataFrame(out,index=idx)

def pairing(m,rc,rid,regs,vals,amb_max,match_family,family):
    richness=(m==1).sum(0);amb=(m==0).sum(0)
    present=(m==1);fmat=np.stack([present[family==f].sum(0) for f in sorted(set(family))],axis=1) if match_family else None
    eligible=(richness>=10)&(amb<=amb_max)
    rows=[];support={}
    for i,reg in enumerate(regs):
        ri=np.flatnonzero(rid==i);base=vals[:,[0,2,3,4,5,6,7,8,9,10]]
        sd=base[ri].std(0);sd[sd<=1e-12]=1
        X=(base-base[ri].mean(0))/sd
        ix=ri[eligible[ri]]
        keys=defaultdict(list)
        for j in ix:
            k=(*tuple(rc[j]//8),int(richness[j]),int(amb[j]))
            if fmat is not None:k+=tuple(fmat[j])
            keys[k].append(j)
        pairs=[]
        for k in sorted(keys):
            a=np.asarray(keys[k],dtype=int)
            if len(a)>1:pairs.extend(match_group(a,rc,vals[:,1],X))
        seen=set()
        for h,l,rms,mx,dist in pairs:
            need(h not in seen and l not in seen,"reuse");seen.update([h,l])
            need(richness[h]==richness[l] and amb[h]==amb[l],"exact match")
            need(np.array_equal(rc[h]//8,rc[l]//8) and np.array_equal(rc[h]//40,rc[l]//40),"tile/block match")
            if fmat is not None:need(np.array_equal(fmat[h],fmat[l]),"family match")
            rows.append({"region":str(reg),"high":h,"low":l,"block":str(tuple(rc[h]//40)),"richness":int(richness[h]),"ambiguity":int(amb[h]),"rms":rms,"max_std_diff":mx,"distance_km":12*dist})
        blocks=len(set(str(tuple(rc[h]//40)) for h,l,*_ in pairs))
        support[str(reg)]={"available_cells":len(ri),"eligible_cells":len(ix),"strata":len(keys),"pairs":len(pairs),"blocks":blocks,"admitted":len(pairs)>=50 and blocks>=10}
    return pd.DataFrame(rows),support

def summarize(p,metrics,admitted):
    cols=list(metrics)
    q=p[p.region.isin(admitted)]
    rg=[];boot=[];rng=np.random.default_rng(SEED)
    per={}
    for r,d in q.groupby("region",sort=True):
        b=d.groupby("block")[cols].mean().to_numpy()
        a=b.mean(0);rg.append(a)
        draws=rng.integers(len(b),size=(9999,len(b)))
        boot.append(b[draws].mean(1))
        per[r]=dict(zip(cols,a.tolist()))
    overall=np.mean(rg,axis=0);ci=np.quantile(np.mean(boot,axis=0),[.025,.975],axis=0)
    leave={r:dict(zip(cols,np.mean([a for k,a in zip(per,rg) if k!=r],axis=0).tolist())) for r in per}
    signs=(np.array(rg)<0).mean(0)
    primary=["WL_q90","WL_upper_spread"]
    ok=all(ci[1,cols.index(k)]<0 and signs[cols.index(k)]>=.8 for k in primary)
    return {"pass":bool(ok),"effect":dict(zip(cols,overall.tolist())),"block_bootstrap_95":dict(zip(cols,ci.T.tolist())),"fraction_negative_regions":dict(zip(cols,signs.tolist())),"regional_effects":per,"leave_one_region_out":leave}

def selftest():
    a=np.arange(10,dtype=float);m=np.ones((10,2),dtype=np.int8)
    z=trait_metrics(m,{"WL":a},np.array([0,1]))
    need(np.allclose(z.WL_q90,np.quantile(a,.9)) and np.allclose(z.WL_upper_spread,np.quantile(a,.9)-np.median(a)),"quantile")
    rc=np.array([[0,0],[0,1],[0,2],[0,3]])
    z=match_group(np.arange(4),rc,np.array([.1,.12,.2,.25]),np.zeros((4,10)))
    need(len(z)==2 and len({k for v in z for k in v[:2]})==4,"matching")
    z=match_group(np.arange(4),rc,np.array([.1,.12,.2,.25]),np.arange(40).reshape(4,10))
    need(not z,"caliper")

def main():
    selftest();o={};R["status"]="SUPPORT_REPLAY";save()
    names,m24,m12,areas,row,col,rid,regions,fam,excluded,keys=prior.acquire_support(o)
    prior.fetch_artifact(15438654466,"f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b",2*1024**2,"v55_old_predictions.zip")
    with zipfile.ZipFile("v55_old_predictions.zip") as z:
        need(z.testzip() is None,"archive CRC")
        b=z.read("macro_fd_v55b_predictions.csv")
        need(sha(b)=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","traits hash")
        d=pd.read_csv(io.BytesIO(b)).query("design=='primary24' and cohort=='full'").copy()
    need(len(d)==145 and d.species.nunique()==122,"roster")
    need(set(zip(d.region,d.species))==set(map(tuple,keys)),"support replay")
    R["support"]=o["support"];R["status"]="ENVIRONMENT_REPLAY";save()
    vals=prior.acquire_environment(o,row,col,rid,regions)
    ni={str(v):i for i,v in enumerate(names)};ri={str(v):i for i,v in enumerate(regions)}
    err=0.
    for x in d.itertuples():
        ix=(rid==ri[x.region])&(m24[ni[x.species]]==1)
        need(ix.sum()==x.inside_cells,"inside count")
        err=max(err,float(np.max(np.abs(vals[ix,:2].mean(0)-[x.raw_focal_log1p_RH98,x.raw_focal_bottom_half_PAVD]))))
    need(err<1e-9,"focal mean replay");R["max_replay_error"]=err;R["environment"]=o["environment"]
    need(len(row)==167361,"grid size")
    tcols=["log_WL","log_AR","log_BM"]
    need(d.groupby("species")[tcols+["family"]].nunique().max().max()==1,"trait consistency")
    t=d.drop_duplicates("species").sort_values("species").set_index("species")
    select=np.array([ni[s] for s in t.index])
    m24=m24[select];m12=m12[select];rc=np.c_[row,col]
    need(np.isin(m24,[-1,0,1]).all() and np.isin(m12,[-1,0,1]).all(),"membership coding")
    wl=t.log_WL.to_numpy();bm=t.log_BM.to_numpy();a=np.c_[np.ones(len(t)),bm]
    resid=wl-a@np.linalg.lstsq(a,wl,rcond=None)[0]
    traits={"WL":wl,"AR":t.log_AR.to_numpy(),"mass":bm,"WL_mass_residual":resid}
    family=t.family.to_numpy()
    lower_proxy=vals[:,1]*np.expm1(vals[:,9])
    for tag,m,amb_max,match_family in [("primary24",m24,0,False),("guard12",m12,0,False),("ambiguity24",m24,2,False),("family24",m24,0,True)]:
        R["status"]="MATCHING_"+tag;save()
        pairs,support=pairing(m,rc,rid,regions,vals,amb_max,match_family,family)
        admitted=[r for r,z in support.items() if z["admitted"]]
        result={"support":support,"admitted_regions":admitted,"status":"SUPPORT_STOP","pass":False}
        R["analyses"][tag]=result
        if pairs.empty:save();continue
        high=pairs.high.to_numpy();low=pairs.low.to_numpy()
        pairs["pavd_difference"]=vals[high,1]-vals[low,1]
        pairs["lower_pai_proxy_difference"]=lower_proxy[high]-lower_proxy[low]
        for k,v in [("high_row",row[high]),("high_col",col[high]),("low_row",row[low]),("low_col",col[low])]:pairs[k]=v
        pairs.to_csv(OUT/(tag+"_pairs.csv.gz"),index=False,compression="gzip")
        if len(admitted)<4:save();continue
        R["status"]="SCORING_"+tag;save()
        ids=np.unique(np.r_[high,low]);metrics=trait_metrics(m,traits,ids)
        delta=metrics.loc[high].to_numpy()-metrics.loc[low].to_numpy()
        pairs[metrics.columns]=delta
        pairs.to_csv(OUT/(tag+"_pairs.csv.gz"),index=False,compression="gzip")
        subset=pairs[pairs.region.isin(admitted)]
        result.update(summarize(pairs,metrics.columns,admitted))
        result.update(status="SCORED",median_richness=float(subset.richness.median()),median_distance_km=float(subset.distance_km.median()),median_rms=float(subset.rms.median()),median_pavd_difference=float(subset.pavd_difference.median()),positive_lower_pai_proxy_fraction=float((subset.lower_pai_proxy_difference>0).mean()))
        save()
    a=R["analyses"];R["primary_pass"]=bool(a["primary24"]["pass"])
    R["guard_robust"]=bool(R["primary_pass"] and a["guard12"]["status"]=="SCORED" and all(a["guard12"]["effect"][k]<0 for k in ["WL_q90","WL_upper_spread"]))
    R["family_direction_robust"]=bool(R["primary_pass"] and a["family24"]["status"]=="SCORED" and all(a["family24"]["effect"][k]<0 for k in ["WL_q90","WL_upper_spread"]))
    R["status"]="COMPLETE";save()

if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R["last_status"]=R["status"];R["status"]="STOP";R["error_type"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):R["validation"]=str(e)[:200]
        save();raise
