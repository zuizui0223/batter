"""V36: balanced functional transport between climate analogues across distinct genera."""
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
import hashlib,json,math
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment,linprog
from scipy.sparse import csr_matrix
from pyproj import Transformer
import macro_fd_v34_global_sensory_geography as q
import macro_fd_v35_paired_sensory_disparity as old35
import macro_fd_v32_regional_pool_transfer as v
OUT=Path("macro_fd_v36_result.json")
PAIRS=Path("macro_fd_v36_pairs.csv")
ROOT=Path(__file__).resolve().parent
DOMAINS=["wing","acoustic","size","strategy","joint","marginal_lower_bound","coupling_penalty"]
SEED=20261129
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=q.numpy_scalar)+"\n")
    print("V36_STAGE",o["status"],flush=True)
def centered_representatives(rc,reg,grain):
    groups=defaultdict(list)
    for i,(r,c) in enumerate(rc):groups[(str(reg[i]),int(r//grain),int(c//grain))].append(i)
    reps=[]
    for (_,i,j),cells in sorted(groups.items()):
        center=np.array([i*grain+(grain-1)/2,j*grain+(grain-1)/2])
        best=min(cells,key=lambda k:(float(np.sum((rc[k]-center)**2)),int(rc[k,0]),int(rc[k,1])))
        reps.append(best)
    return np.array(reps,int)
def pairs(M,rc,reg,cov,X,g,grain):
    reps=centered_representatives(rc,reg,grain);blocks=rc//grain
    P=M[:,reps].T
    keys=np.floor(5*cov[reps]).astype(int).clip(0,4)
    regions=sorted(set(reg));by={r:np.flatnonzero(reg[reps]==r) for r in regions}
    rows=[];reasons=Counter();attempts=0
    for k,target in enumerate(reps):
        own=P[k];forbid=np.isin(g,g[own]);ids=np.flatnonzero(own)
        for r in regions:
            if r==reg[target]:continue
            attempts+=1
            cand=by[r];cand=cand[np.any(blocks[reps[cand]]!=blocks[target],axis=1)]
            nd=P[cand][:,~forbid].sum(1);cand=cand[nd>=5];nd=nd[nd>=5]
            if len(cand)<4:reasons["insufficient_different_genus_donors"]+=1;continue
            groups=defaultdict(list)
            for i,n in zip(cand,nd):groups[(int(n),int(keys[i]))].append(int(i))
            admitted=[(int(i),key) for key,js in groups.items() if len(js)>=4 for i in js]
            if not admitted:reasons["no_matched_donor_stratum"]+=1;continue
            def dist(i):return float(np.sqrt(np.mean((X[reps[i]]-X[target])**2)))
            near,key=min(admitted,key=lambda x:(dist(x[0]),int(reps[x[0]])))
            d0=dist(near)
            if d0>1.:reasons["climate_outside_support"]+=1;continue
            def h(i):return hashlib.sha256(repr((SEED,grain,int(rc[target,0]),int(rc[target,1]),str(r),int(rc[reps[i],0]),int(rc[reps[i],1]))).encode()).hexdigest()
            controls=sorted((i for i in groups[key] if i!=near),key=h)[:3]
            candids=[near,*controls];assert len(set(candids))==4
            donor=[np.flatnonzero(P[i]&~forbid) for i in candids]
            assert all(len(j)==key[0] and not np.intersect1d(g[ids],g[j]).size for j in donor)
            ds=[dist(i) for i in candids];assert d0<=min(ds[1:])+1e-12
            rows.append({"target_region":str(reg[target]),"source_region":str(r),"target":int(k),"near":int(near),"controls":list(map(int,controls)),"target_ids":tuple(ids.tolist()),"donor_ids":[tuple(x.tolist()) for x in donor],"target_species":len(ids),"donor_species":key[0],"donor_coverage_bin":key[1],"climate_distances":ds,"original_donor_species":[int(P[i].sum()) for i in candids]})
    count=Counter((x["target_region"],x["source_region"]) for x in rows)
    selected=[x for x in rows if count[x["target_region"],x["source_region"]]>=10]
    sup=Counter((x["target_region"],x["source_region"]) for x in selected)
    tar=set(x[0] for x in sup);src=set(x[1] for x in sup)
    info={"representative_blocks":{str(r):len(js) for r,js in by.items()},"attempts":attempts,"exclusions":dict(reasons),"eligible_before_region_pair_gate":len(rows),"excluded_small_region_pairs":len(rows)-len(selected),"admitted_comparisons":len(selected),"directed_region_pairs":len(sup),"pair_support":{f"{a}->{b}":n for (a,b),n in sorted(sup.items())},"target_regions":sorted(tar),"source_regions":sorted(src),"supported":bool(len(sup)>=12 and len(tar)>=4 and len(src)>=4 and len(selected)>=100)}
    assert len(rows)+sum(reasons.values())==attempts
    return selected,info
@lru_cache(maxsize=512)
def constraints(n,m):
    # Rows and columns with one redundant final column equality omitted.
    i=np.repeat(np.arange(n),m);j=np.tile(np.arange(m),n);v=np.arange(n*m)
    keep=j<m-1
    A=csr_matrix((np.ones(n*m+int(keep.sum())),(np.r_[i,n+j[keep]],np.r_[v,v[keep]])),shape=(n+m-1,n*m))
    b=np.r_[np.full(n,1/n),np.full(m-1,1/m)]
    return A,b
def ot(C):
    n,m=C.shape;assert np.isfinite(C).all() and C.min()>=-1e-12
    L=math.lcm(n,m)
    if L<=256:
        ii=np.repeat(np.arange(n),L//n);jj=np.repeat(np.arange(m),L//m)
        rr,cc=linear_sum_assignment(C[np.ix_(ii,jj)])
        assert len(rr)==L and np.array_equal(np.bincount(ii[rr],minlength=n),np.full(n,L//n)) and np.array_equal(np.bincount(jj[cc],minlength=m),np.full(m,L//m))
        return float(C[ii[rr],jj[cc]].mean())
    A,b=constraints(n,m);sol=linprog(C.ravel(),A_eq=A,b_eq=b,bounds=(0,None),method="highs")
    assert sol.success,sol.message
    P=sol.x.reshape(n,m)
    assert P.min()>=-1e-10 and np.max(abs(P.sum(1)-1/n))<1e-8 and np.max(abs(P.sum(0)-1/m))<1e-8
    return float((P*C).sum())
def transport(D,ids,donor):
    C=D[:,ids,:][:,:,donor]
    a=np.array([ot(x) for x in C]);J=ot(C.mean(0));L=a.mean();gap=J-L
    assert gap>=-1e-8 and J<=C.mean()+1e-8
    assert np.all(a<=C.mean((1,2))+1e-8)
    return np.r_[a,J,L,max(0.,gap)]
def test():
    a=np.array([[0.,2.],[2.,0.]])
    b=np.array([[2.,0.],[0.,2.]])
    assert ot(a)==0 and ot(b)==0 and ot((a+b)/2)==1
    c=np.abs(np.arange(17)[:,None]-np.arange(19)[None,:]).astype(float)
    ref=linear_sum_assignment(c[np.ix_(np.repeat(np.arange(17),19),np.repeat(np.arange(19),17))])
    ii=np.repeat(np.arange(17),19);jj=np.repeat(np.arange(19),17)
    assert abs(ot(c)-c[ii[ref[0]],jj[ref[1]]].mean())<1e-9
def summarize(rows,fit,tag,grain):
    groups=defaultdict(list);pairrows=[]
    for row in rows:
        a=np.array([fit(row["target_ids"],d) for d in row["donor_ids"]])
        c=a[1:].mean(0);near=a[0];ds=row["climate_distances"]
        group=(row["target_region"],row["source_region"]);groups[group].append((near,c,ds[0],float(np.mean(ds[1:]))))
        pairrows.append({k:row[k] for k in ("target_region","source_region","target","near","target_species","donor_species","donor_coverage_bin")}|{"cohort":tag,"grain":grain,"controls":";".join(map(str,row["controls"])),"climate_near":ds[0],"climate_control":float(np.mean(ds[1:]))}|{f"near_{d}":float(x) for d,x in zip(DOMAINS,near)}|{f"control_{d}":float(x) for d,x in zip(DOMAINS,c)})
    rec={}
    for k,vals in sorted(groups.items()):
        a,c,dn,dc=zip(*vals);a=np.mean(a,axis=0);c=np.mean(c,axis=0)
        rec[k]=(a,c,float(np.mean(dn)),float(np.mean(dc)))
    def summary(keys):
        a=np.mean([rec[k][0] for k in keys],axis=0);c=np.mean([rec[k][1] for k in keys],axis=0)
        return {"near":a.tolist(),"control":c.tolist(),"absolute_gain":(c-a).tolist(),"relative_gain":[float(1-x/y) if y>1e-12 else None for x,y in zip(a,c)],"climate_near":float(np.mean([rec[k][2] for k in keys])),"climate_control":float(np.mean([rec[k][3] for k in keys]))}
    allkeys=list(rec);overall=summary(allkeys)
    target=sorted(set(k[0] for k in rec));regions=sorted(set(x for k in rec for x in k))
    bytarget={r:summary([k for k in allkeys if k[0]==r]) for r in target}
    bypair={f"{k[0]}->{k[1]}":summary([k]) for k in allkeys}
    loo={r:summary([k for k in allkeys if r not in k])["absolute_gain"][4] for r in regions}
    tbal=float(np.mean([x["absolute_gain"][4] for x in bytarget.values()]))
    pairpos=sum(x["absolute_gain"][4]>0 for x in bypair.values());tarpos=sum(x["absolute_gain"][4]>0 for x in bytarget.values())
    overall["target_balanced_absolute_joint_gain"]=tbal
    overall["positive_directed_pairs"]=pairpos;overall["positive_target_regions"]=tarpos
    overall["delete_region_joint_gain"]=loo;overall["by_target"]=bytarget;overall["by_pair"]=bypair
    overall["pass"]=bool(overall["absolute_gain"][4]>0 and pairpos>=math.ceil(.75*len(rec)) and tarpos>=math.ceil(.75*len(target)) and min(loo.values())>0 and tbal>0 and overall["climate_near"]<overall["climate_control"])
    reuse=Counter(i for r in rows for i in [r["near"],*r["controls"]])
    overall["donor_reuse"]={"unique_representatives":len(reuse),"max_uses":max(reuse.values()),"quantiles":np.quantile(list(reuse.values()),[0,.25,.5,.75,1]).tolist()}
    overall["richness_quantiles"]={k:np.quantile([r[k] for r in rows],[0,.25,.5,.75,1]).tolist() for k in ("target_species","donor_species")}
    return overall,pairrows
def main():
    o={"status":"START","stage":"cross-region functional transport","domains":DOMAINS,"cohorts":{}}
    try:
        test();prior=old35.prior_result()
        a=q.source(o);names,R,shape,crs,T=q.read_ranges(o);w=q.wing(o)
        assert all(o[k]==prior[k] for k in ["range_source","trait_source","acoustic_source"])
        aa,bb,_=v.acquire(o);tab=v.mapping(aa,bb,names,w,o).sort_index()
        ref=json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
        assert o["sources"]==ref["sources"] and o["trait_mapping"]==ref["trait_mapping"]
        nm=sorted(set(prior["roster"]["joint_names"])&set(tab.index));g=q.group_ids([n.split("_")[0] for n in nm])
        o["roster"]={"species":len(nm),"genera":int(len(set(g))),"names":nm,"without_split_annotations":int(tab.loc[nm,"no_transfer"].sum()),"excluded_from_v34":sorted(set(prior["roster"]["joint_names"])-set(nm))}
        o["status"]="ROSTER";save(o)
        if len(nm)<100 or len(set(g))<40:o["status"]="ROSTER_STOP";save(o);return
        M=R[[names.index(n) for n in nm]];raw=w.loc[nm,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float);raw[:,1:]=np.log(raw[:,1:]);Z=q.zscore(raw)
        Ac=q.zscore(np.log(a.loc[nm,["PF","Call  Dur"]].to_numpy(float)))
        S=np.eye(4)[[v.STRATA.index(x) for x in tab.loc[nm,"stratum"]]]
        J=(tab.loc[nm,v.COARSE].to_numpy(float)[:,:,None]*S[:,None,:]).reshape(len(nm),12);assert np.allclose(J.sum(1),1)
        D=np.stack([q.distance(x) for x in (Z[:,:2],Ac,Z[:,2:3],J)])
        assert np.allclose(D.sum((1,2))/(len(nm)*(len(nm)-1)),1)
        @lru_cache(maxsize=100000)
        def fit(ids,donor):return transport(D,np.array(ids),np.array(donor))
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for name,(l,h,b,t) in q.REGIONS.items():
            mask=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[mask]=="other");reg[mask]=name
        q.check_overlap();tx,ty=q.edges(T,shape);o["status"]="CLIMATE";save(o)
        clim,cc=q.climate(o,tx,ty)
        assert o["climate"]["sha256"]==q.CLIM_HASH and o["climate"]["members"]==ref["climate"]["members"]
        env=(cc>=.5)&np.isfinite(clim).all(1);allrows=[];X=None
        for tag,cut in [("primary",.2),("high",.5)]:
            keep,cov,rec=q.cohort(M,R.sum(0),reg,rc,cut,env);o["cohorts"][tag]=rec
            if not rec["supported"]:continue
            if X is None:
                r=reg[keep];wgt=v.weights(r,q.block(rc[keep],5),np.ones(keep.sum(),bool))
                mu=wgt@clim[keep];sd=np.sqrt(wgt@((clim[keep]-mu)**2));assert (sd>0).all()
                X=(clim-mu)/sd;o["climate_scale"]={"mean":mu.tolist(),"sd":sd.tolist()}
            rec["tests"]={}
            for grain in (5,10):
                rows,sup=pairs(M[:,keep],rc[keep],reg[keep],cov[keep],X[keep],g,grain)
                rec["tests"][str(grain)]=sup;o["status"]=f"PAIRS_{tag}_{grain}";save(o)
                if not sup["supported"]:continue
                val,rr=summarize(rows,fit,tag,grain);sup["result"]=val;allrows+=rr
                pd.DataFrame(allrows).to_csv(PAIRS,index=False)
                print("V36_SCORE",tag,grain,json.dumps({k:val[k] for k in ("near","control","relative_gain","positive_directed_pairs","positive_target_regions","climate_near","climate_control","pass")}),flush=True)
                o["status"]=f"SCORED_{tag}_{grain}";save(o)
        o["transport_cache"]=fit.cache_info()._asdict()
        for tag in ["primary","high"]:
            tests=o["cohorts"][tag].get("tests",{})
            o[tag+"_pass"]=bool(len(tests)==2 and all(x.get("result",{}).get("pass",False) for x in tests.values()))
        o["robust_scope_pass"]=o["primary_pass"] and o["high_pass"]
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,AssertionError):o["validation"]=str(e)[:200]
        save(o);raise
if __name__=="__main__":main()
