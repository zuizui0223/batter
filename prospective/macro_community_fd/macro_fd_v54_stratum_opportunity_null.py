"""V54 opportunity-preserving references for V53 variance components."""
import json,sys,itertools,math
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
import macro_fd_v53_stratum_trait_compression as prev
from macro_fd_v53_stratum_trait_compression import (ROOT,v,REGIONS,META,blob,archive,sensor_archive,support,score,compact,opportunity,balanced_weights,GRAINS,MODELS,np,pd,Transformer)
from macro_fd_v11_wing_phylogeography import geography
OUT=Path("v54_stratum_opportunity_null.json")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V54_STAGE="+o["status"],flush=True)
def main():
    o={"status":"START","scope":"opportunity-preserving null; no new structure prediction","series":{},"original_sdm_admitted":False};save(o)
    try:
        sources=sensor_archive(o);a=archive()
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for d in [a,*sources.values()]:
            assert np.array_equal(rc,d["rc"]) and np.allclose(lon,d["lon"],equal_nan=True) and np.allclose(lat,d["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(cov>=.8)&(cnt>=5)
        assert len(sub)==682 and base.sum()==7464
        S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
        F=np.array([fam[n] for n in sub.index]);_,g=np.unique(F,return_inverse=True)
        fm=np.zeros((g.max()+1,4));np.add.at(fm,g,S);fm/=np.bincount(g)[:,None]
        p=M[:,base].T.astype(float);p/=p.sum(1)[:,None]
        Y=p@S;res=Y-p@fm[g]
        assert np.allclose(Y.sum(1),1) and np.allclose(res.sum(1),0,atol=1e-12)
        o["replay"]={"species":682,"cells":7464,"families":int(g.max()+1),"stratum_order":list(v.STRATA)}
        o["status"]="REPLAY_V37";save(o)
        assert list(v.STRATA)==["A","Ar","G","S"]
        d=sources["gedi"];h=d["rh98"];m=d["rh50"];f=d["valid_fraction"]
        ratio=np.divide(m,h,out=np.full_like(h,np.nan),where=np.isfinite(h)&(h>=5))
        env=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),clim,a["tree_cover_pct"],np.log1p(h),f,ratio]
        assert env.shape[1]==14
        q=base&whole&np.isin(reg,list(REGIONS))&(f>=.5)&np.isfinite(env).all(1)
        rr=rc[q];rg=reg[q];X=env[q];yy=Y[q[base]]
        sup=support(rr,rg,list(REGIONS));admitted=[r for r in REGIONS if sup[r]["admitted"]]
        ref=json.loads((ROOT/"V37_SENSOR_STRATUM_RESULT.json").read_text())["series"]["gedi_50"]
        assert int(q.sum())==ref["cells"]==3773
        assert admitted==ref["admitted"] and len(admitted)==5
        o["support"]={"candidate_cells":int(q.sum()),"admitted":admitted,"regions":sup}
        err=[]
        for g in GRAINS:
            a0=score(X,yy,rr,rg,admitted,g,True)
            b0=ref["Y"][str(g)]
            assert a0["pass"]==b0["pass"]
            for k in MODELS:err.append(abs(a0["MSE"][k]-b0["MSE"][k]))
            for r in admitted:
                for k in MODELS:err.append(abs(a0["regions"][r][k]-b0["regions"][r][k]))
            o["series"].setdefault("original",{})[str(g)]=compact(a0)
        assert max(err)<1e-10,max(err)
        o["max_original_replay_error"]=max(err)
        keep=np.isin(rg,admitted)
        # Opportunity is evaluated on the exact same observed compositions.
        scored=q.copy();scored[q]=keep
        assert int(scored.sum())==3649
        codes=np.asarray(sub.stratum);assert len(codes)==682
        o["category_roster"]={c:{"species":int((codes==c).sum()),"families":int(len(set(F[codes==c])))} for c in v.STRATA}
        o["status"]="OPPORTUNITY";save(o)
        o["opportunity"]={}
        for tag,k in (("broad",base),("V52_scored",scored)):
            P=M[:,k].T.astype(float);P/=P.sum(1)[:,None]
            Q=P@S;R0=rc[k];region=reg[k];rich=M[:,k].T.astype(int)@S
            o["opportunity"][tag]={"cells":int(k.sum()),"active_species_by_code":{c:int((M[:,k].any(1)&(codes==c)).sum()) for c in v.STRATA},"grains":{}}
            for gr in GRAINS:
                blocks=np.unique(R0//gr,axis=0,return_inverse=True)[1]
                tab0={"all":opportunity(Q,rich,balanced_weights(region,blocks))}
                for r in sorted(set(region)):
                    j=region==r
                    tab0[r]=opportunity(Q[j],rich[j],balanced_weights(region[j],blocks[j]))
                o["opportunity"][tag]["grains"][str(gr)]=tab0
        ref52=json.loads((ROOT/"V52_STRUCTURE_SIGNAL_INJECTION_RESULT.json").read_text())
        for gr in GRAINS:
            z=o["opportunity"]["V52_scored"]["grains"][str(gr)]["all"]["pair_both_positive"]
            for key,label in (("A_S","A_vs_S_positive"),("Ar_G","Ar_vs_G_positive")):
                a0=ref52["series"][label]["0.125"]["grains"][str(gr)]["both_categories_weight_fraction"]
                assert abs(z[key]-a0)<1e-12,(gr,key,z[key],a0)
        # Replay V33a matched strict coverage definition exactly.
        matched=tab.loc[tab.index.intersection(w.index)]
        assert len(matched)==234
        mm=R[[names.index(n) for n in matched.index]]
        mcov=np.divide(mm.sum(0),full,out=np.zeros(len(full)),where=full>0)
        strict=matched.dphy_invertebrate.to_numpy(float)>=1.
        mt=matched[strict];MR=mm[strict];assert len(mt)==168
        mb=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(mcov>=.2)&(MR.sum(0)>=5)
        assert int(mb.sum())==6573,(int(mb.sum()),6573)
        physical=w.loc[mt.index,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
        physical[:,1:]=np.log(physical[:,1:])
        assert np.isfinite(physical).all() and (physical.std(0)>0).all()
        Z=(physical-physical.mean(0))/physical.std(0)
        Z[:,:2]/=np.sqrt(2)
        cf=np.array([fam[n] for n in mt.index]);cs=mt.stratum.to_numpy()
        o["physical_roster"]={"species":len(mt),"cells":int(mb.sum()),"families":len(set(cf)),"code_counts":{c:int((cs==c).sum()) for c in v.STRATA}}
        o["status"]="REPLAY_V53";save(o)
        ref53=json.loads((ROOT/"V53_STRATUM_TRAIT_COMPRESSION_RESULT.json").read_text())
        masks={"all_land":mb,"V52_common":mb&scored}
        assert int((mb&scored).sum())==3341
        errors=[];o["replay"]={"V37_max_error":max(err),"V53_cells":{}}
        for tag,k in masks.items():
            s=prev.decompose_cohort(MR[:,k],Z,cs,cf,rc[k],reg[k])
            old=ref53["decomposition"][tag]
            assert s["admitted_regions"]==old["admitted_regions"] and s["cells"]==old["cells"]
            for gr in GRAINS:
                sg=s["grains"][str(gr)];og=old["grains"][str(gr)]
                for region in sg["regions"]:
                    for m,a0 in sg["regions"][region]["means"].items():
                        errors.extend(abs(np.asarray(a0)-og["regions"][region]["means"][m]).tolist())
                for m,a0 in sg["aggregate_means"].items():
                    errors.extend(abs(np.asarray(a0)-og["aggregate_means"][m]).tolist())
            o["replay"]["V53_cells"][tag]=s["cells"]
        assert max(errors)<1e-10
        o["replay"]["V53_max_error"]=max(errors)
        # Remove large redundant opportunity output from final artifact.
        o.pop("opportunity",None)
        o.pop("series",None)
        rmat=MR[:,mb].T.astype(float)
        P=csr_matrix(rmat/rmat.sum(1,keepdims=True))
        z=Z
        family,fi=np.unique(cf,return_inverse=True)
        code=np.array([v.STRATA.index(x) for x in cs])
        assert np.bincount(code,minlength=4).tolist()==[157,0,1,10]
        geobin,geo_receipt=geography(MR,reg)
        o["geography_bins"]=geo_receipt
        o["status"]="BUILD_REFERENCES";save(o)
        design=build_design(rc[mb],reg[mb],scored[mb],ref53)
        W=design["weights"];labels=design["labels"]
        raw=prev.decomposition(P.toarray(),z,cs,cf)
        base=W@raw["total"]
        obs=statistic(P,z,code,fi)
        expected=local_expected(P,z,code,fi)
        assert np.max(abs(obs[:,0,:]-raw["between_code"]))<1e-10
        assert np.max(abs(obs[:,1,:]-raw["incremental_code_within_family"]))<1e-10
        self_test()
        observed=weighted(obs,W);local=weighted(expected,W)
        o["designs"]=[{"cohort":t,"grain":g,"region":r,"total_variance":base[i].tolist(),
            "observed_fraction":(observed[i]/base[i,None,:]).tolist(),"local_null_fraction":(local[i]/base[i,None,:]).tolist()}
            for i,(t,g,r) in enumerate(labels)]
        o["statistic_order"]=["raw_between_code","incremental_code_within_family"]
        o["domain_order"]=["wing_AR_logWL","log_mass"]
        o["status"]="PERMUTATIONS";save(o)
        o["nulls"]={}
        for name,key,seed in (("family",fi,20261202),("family_geography",np.unique(np.c_[fi,geobin],axis=0,return_inverse=True)[1],20261203)):
            group=[np.flatnonzero(key==k) for k in np.unique(key)]
            mutable=[a for a in group if len(np.unique(code[a]))>1]
            movable=sum(len(a) for a in mutable)
            nonA=sum(int((code[a]!=0).sum()) for a in mutable)
            rec={"groups":len(group),"mixed_groups":len(mutable),"movable_species":movable,"movable_non_A":nonA,"sufficient_mobility":bool(movable>=10 and nonA>=6)}
            rng=np.random.default_rng(seed);values=[];changed=[]
            for i in range(999):
                p=code.copy()
                for a in mutable:
                    p[a]=rng.permutation(p[a])
                    assert np.array_equal(np.sort(p[a]),np.sort(code[a]))
                assert np.array_equal(np.bincount(p,minlength=4),np.bincount(code,minlength=4))
                changed.append(int((p!=code).sum()))
                values.append(weighted(statistic(P,z,p,fi),W))
            arr=np.stack(values)
            assert arr.shape==(999,len(labels),2,2) and np.isfinite(arr).all()
            rec["changed_labels_quantiles"]=np.quantile(changed,[0,.25,.5,.75,1]).tolist()
            rec["designs"]={}
            mean=arr.mean(0);quant=np.quantile(arr,[.025,.5,.975],axis=0)
            for i,(t,g,r) in enumerate(labels):
                rec["designs"][f"{t}_{g}_{r}"]={"null_mean_fraction":(mean[i]/base[i,None,:]).tolist(),
                    "null_quantiles_fraction":(quant[:,i]/base[i,None,:]).tolist(),
                    "observed_minus_null_mean_fraction":((observed[i]-mean[i])/base[i,None,:]).tolist(),
                    "rank_le":((arr[:,i]<=observed[i]+1e-12).mean(0)).tolist(),
                    "upper_tail_reference":((1+(arr[:,i]>=observed[i]-1e-12).sum(0))/1000).tolist()}
            rec["screens"]={}
            for tag in masks:
                for gr in GRAINS:
                    j=labels.index((tag,gr,"all"))
                    ix=[i for i,(t,g,r) in enumerate(labels) if t==tag and g==gr and r!="all"]
                    assert len(ix)>=4
                    gain=observed[ix,1,0]-mean[ix,1,0]
                    loo=(gain.sum()-gain)/(len(ix)-1)
                    passed=bool(rec["sufficient_mobility"] and observed[j,1,0]>quant[2,j,1,0]+1e-12 and (gain>1e-12).sum()>=math.ceil(2*len(ix)/3) and loo.min()>1e-12)
                    rec["screens"][f"{tag}_{gr}"]={"pass":passed,"regions_above_null_mean":int((gain>1e-12).sum()),"regions":len(ix),"omit_region_min_numerator_gain":float(loo.min()),"observed_increment_fraction":float(observed[j,1,0]/base[j,0]),"null_mean_increment_fraction":float(mean[j,1,0]/base[j,0]),"null_975_increment_fraction":float(quant[2,j,1,0]/base[j,0])}
            o["nulls"][name]=rec;save(o)
        o["primary_pass"]=all(o["nulls"]["family_geography"]["screens"][f"all_land_{g}"]["pass"] for g in GRAINS)
        o["sensitivity_pass"]=all(o["nulls"]["family_geography"]["screens"][f"V52_common_{g}"]["pass"] for g in GRAINS)
        o["status"]="COMPLETE";save(o)
        print("V54_RESULT="+json.dumps({k:o[k] for k in ("status","scope","replay","physical_roster","geography_bins","statistic_order","domain_order","designs","nulls","primary_pass","sensitivity_pass","original_sdm_admitted")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise

def build_design(rc,reg,common,ref):
    W=[];labels=[]
    for tag,k in (("all_land",np.ones(len(reg),bool)),("V52_common",common)):
        admitted=ref["decomposition"][tag]["admitted_regions"]
        assert set(reg[k])==set(admitted)
        for g in GRAINS:
            b=np.unique(rc//g,axis=0,return_inverse=True)[1]
            for r in ["all",*admitted]:
                q=k if r=="all" else k&(reg==r)
                a=np.zeros(len(reg));a[q]=balanced_weights(reg[q],b[q])
                assert np.isclose(a.sum(),1)
                labels.append((tag,g,r));W.append(a)
    return {"weights":np.stack(W),"labels":labels}

def domain(a):
    return np.c_[a[:,:2].sum(1),a[:,2]]

def between(P,Z,labels):
    # Group masses times squared differences from the local centroid.
    m=np.asarray(P.sum(axis=1)).ravel()
    center=np.divide(P@Z,m[:,None],out=np.zeros((P.shape[0],Z.shape[1])),where=m[:,None]>0)
    out=np.zeros_like(center)
    for g in np.unique(labels):
        k=labels==g
        p=P[:,k];n=np.asarray(p.sum(axis=1)).ravel()
        c=np.divide(p@Z[k],n[:,None],out=np.zeros_like(center),where=n[:,None]>0)
        out+=n[:,None]*(c-center)**2
    return out

def statistic(P,Z,code,fi):
    raw=between(P,Z,code)
    inc=np.zeros_like(raw)
    for f in np.unique(fi):
        k=fi==f
        if len(np.unique(code[k]))>1:inc+=between(P[:,k],Z[k],code[k])
    return np.stack([domain(raw),domain(inc)],axis=1)

def expected_between(P,Z,labels):
    n=np.asarray((P>0).sum(axis=1)).ravel()
    m=np.asarray(P.sum(axis=1)).ravel()
    center=np.divide(P@Z,m[:,None],out=np.zeros((P.shape[0],Z.shape[1])),where=m[:,None]>0)
    total=P@(Z*Z)-m[:,None]*center**2
    assert np.min(total)>-1e-10
    k=np.zeros(len(n),int)
    for g in np.unique(labels):
        q=labels==g
        k+=np.asarray(P[:,q].sum(axis=1)).ravel()>0
    factor=np.divide(k-1,n-1,out=np.zeros(len(n)),where=n>1)
    assert np.all((factor>=0)&(factor<=1))
    return np.maximum(total,0)*factor[:,None]

def local_expected(P,Z,code,fi):
    raw=expected_between(P,Z,code)
    inc=np.zeros_like(raw)
    for f in np.unique(fi):
        k=fi==f
        if len(np.unique(code[k]))>1:inc+=expected_between(P[:,k],Z[k],code[k])
    return np.stack([domain(raw),domain(inc)],axis=1)

def weighted(a,W):
    return np.einsum("ic,csd->isd",W,a,optimize=True)

def self_test():
    Z=np.array([[0.,2.,1.],[1.,-1.,2.],[3.,4.,0.],[5.,3.,3.]])
    P=csr_matrix(np.array([[.25,.25,.25,.25],[1/3,1/3,1/3,0.]]))
    c=np.array([0,0,1,1]);f=np.array([0,0,0,1])
    a=statistic(P,Z,c,f)
    assert np.allclose(a,statistic(P,Z,3-c,f))
    e=local_expected(P,Z,c,f)
    # Enumerate local allocations independently in each cell.
    for i in range(2):
        ix=np.flatnonzero(P[i].toarray().ravel());x=P[i,ix]
        raw=np.stack([statistic(x,Z[ix],np.array(k),np.zeros(len(ix),int))[0,0] for k in set(itertools.permutations(c[ix]))]).mean(0)
        groups=[np.flatnonzero(f[ix]==j) for j in np.unique(f[ix])]
        vv=[]
        for pp in itertools.product(*[list(set(itertools.permutations(c[ix][q]))) for q in groups]):
            p=c[ix].copy()
            for q,val in zip(groups,pp):p[q]=val
            vv.append(statistic(x,Z[ix],p,f[ix])[0,1])
        assert np.allclose(raw,e[i,0]) and np.allclose(np.mean(vv,axis=0),e[i,1])
if __name__=="__main__":main()
