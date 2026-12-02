"""V53: nominal stratum opportunity and continuous trait compression, no ecological prediction."""
import hashlib,io,json,os,sys,zipfile,math,importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS,META,blob
from macro_fd_v33a_cover import archive
from latitude_control import balanced_weights,native_block_folds,compare
spec=importlib.util.spec_from_file_location("insect_strata_gedi_prior",ROOT/"insect_strata_gedi/run.py")
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
OUT=Path("v53_stratum_trait_compression.json")
GRAINS=(5,10)
MODELS=("N","B","H","V")
NORTH=("Europe","North_America","East_Asia")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V53_STAGE="+o["status"],flush=True)
def sensor_archive(o):
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15317996052/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();buf=bytearray()
        for x in r.iter_content(65536):
            buf.extend(x);assert len(buf)<10*1024**2
    digest=hashlib.sha256(buf).hexdigest()
    assert digest=="5dbfc083fc070c68ea08615d0985f6e5d9b6f5cbffd36d0589630ca070d7377b"
    data={};o["sensor_archive"]={"artifact":15317996052,"sha256":digest,"members":{}}
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        assert sum(i.file_size for i in z.infolist())<30*1024**2 and z.testzip() is None
        for s in ("gedi","icesat"):
            name="v36_"+s+"_cells.npz";f=[i for i in z.infolist() if Path(i.filename).name==name];assert len(f)==1
            raw=z.read(f[0]);o["sensor_archive"]["members"][name]=hashlib.sha256(raw).hexdigest()
            with np.load(io.BytesIO(raw),allow_pickle=False) as a:data[s]={k:a[k] for k in a.files}
    assert (data["gedi"]["valid_fraction"]>=.5).sum()==4515 and (data["icesat"]["valid_fraction"]>=.5).sum()==20
    return data
def support(rc,reg,regions):
    out={}
    for r in regions:
        q=reg==r;rec={"cells":int(q.sum()),"grains":{}}
        for g in GRAINS:
            rr=rc[q];f=native_block_folds(rr,g)
            b=np.unique(rr//g,axis=0,return_inverse=True)[1]
            folds=[{"cells":int((f==k).sum()),"blocks":len(set(b[f==k]))} for k in range(5)]
            rec["grains"][str(g)]={"blocks":len(set(b)),"folds":folds,"admitted":bool(len(rr)>=100 and len(set(b))>=10 and all(t["cells"]>=10 and t["blocks"]>=2 for t in folds))}
        rec["admitted"]=all(z["admitted"] for z in rec["grains"].values());out[r]=rec
    return out
def score(X,Y,rc,reg,admitted,g,project):
    by={};foldout={};blockout={}
    for r in admitted:
        q=reg==r;x=X[q];y=Y[q];rr=rc[q];rg=reg[q]
        b=np.unique(rr//g,axis=0,return_inverse=True)[1]
        f=native_block_folds(rr,g);sc=np.full((len(y),4),np.nan);folds=[]
        for k in range(5):
            te=f==k;tr=~te;assert not set(b[tr])&set(b[te])
            w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
            ps=[np.broadcast_to(w@y[tr],y[te].shape)]
            ps.extend(prior.ridge(x[:,:n],y,tr,te,w,.1,project) for n in (10,13,14))
            for i,p in enumerate(ps):sc[te,i]=((p-y[te])**2).sum(1)
            foldmean=wt@sc[te]
            folds.append({"fold":k,"cells":int(te.sum()),"V_H":float(foldmean[2]-foldmean[3]),"V_N":float(foldmean[0]-foldmean[3])})
        assert np.isfinite(sc).all()
        a=balanced_weights(rg,b)@sc
        by[r]=dict(zip(MODELS,a.tolist()));foldout[r]=folds
        vals=[float((sc[b==k,2]-sc[b==k,3]).mean()) for k in np.unique(b)]
        blockout[r]={"blocks":len(vals),"positive":sum(x>0 for x in vals),"V_H":vals}
        assert np.isclose(np.mean(vals),a[2]-a[3])
    m={k:np.array([z[k] for z in by.values()]) for k in MODELS}
    comparisons={f"{k}_vs_{j}":compare(m[j],m[k]) for k,j in (("H","B"),("V","H"),("V","N"))}
    s=comparisons["V_vs_H"]
    ok=bool(s["percent_lower_mse"]>0 and comparisons["V_vs_N"]["percent_lower_mse"]>0 and s["regions_improved"]>=math.ceil(len(admitted)*2/3) and s["min_omit_one_mean_gain"]>0)
    return {"MSE":{k:float(z.mean()) for k,z in m.items()},"regions":by,"folds":foldout,"blocks":blockout,"comparisons":comparisons,"pass":ok}
def main():
    o={"status":"START","scope":"nominal stratum opportunity and continuous trait variance; no ecological prediction","series":{},"original_sdm_admitted":False};save(o)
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
        o["status"]="DECOMPOSITION";save(o)
        o["decomposition"]={}
        for tag,k in (("all_land",mb),("V52_common",mb&scored)):
            o["decomposition"][tag]=decompose_cohort(MR[:,k],Z,cs,cf,rc[k],reg[k])
            save(o)
        o["status"]="COMPLETE";save(o)
        print("V53_RESULT="+json.dumps({k:o[k] for k in ("status","scope","max_original_replay_error","support","category_roster","opportunity","physical_roster","decomposition","original_sdm_admitted")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise

def compact(a):
    return {k:a[k] for k in ("MSE","comparisons","pass","regions")}

def opportunity(Q,rich,w):
    live=Q>0;k=live.sum(1);assert (k>=1).all()
    entropy=-np.sum(Q*np.log(np.where(live,Q,1.)),axis=1)
    names=list(v.STRATA)
    return {"cells":len(Q),"weighted_proportion":dict(zip(names,(w@Q).tolist())),
        "positive_cell_count":dict(zip(names,live.sum(0).tolist())),
        "positive_weight":dict(zip(names,(w@live).tolist())),
        "singleton_category_weight":dict(zip(names,(w@(rich==1)).tolist())),
        "pair_both_positive":{names[i]+"_"+names[j]:float(w@(live[:,i]&live[:,j])) for i in range(4) for j in range(i+1,4)},
        "pair_both_positive_cells":{names[i]+"_"+names[j]:int((live[:,i]&live[:,j]).sum()) for i in range(4) for j in range(i+1,4)},
        "contrast_rank_distribution":{str(n):float(w@(k==n+1)) for n in range(4)},
        "mean_entropy":float(w@entropy),"mean_effective_codes":float(w@np.exp(entropy))}

def parts(P,Z,groups):
    # Return within and between components independently, with each axis unaggregated.
    center=P@Z
    total=P@(Z*Z)-center*center
    wi=np.zeros_like(total);be=np.zeros_like(total)
    for g in sorted(set(groups)):
        k=groups==g;m=P[:,k].sum(1);s=P[:,k]@Z[k]
        c=np.divide(s,m[:,None],out=np.zeros_like(s),where=m[:,None]>0)
        wi+=P[:,k]@(Z[k]*Z[k])-m[:,None]*c*c
        be+=m[:,None]*(c-center)**2
    assert np.max(abs(wi+be-total))<1e-10
    assert min(wi.min(),be.min(),total.min())>-1e-10
    return np.maximum(total,0),np.maximum(wi,0),np.maximum(be,0)

def decomposition(P,Z,code,family):
    total,wc,bc=parts(P,Z,code)
    t,wf,bf=parts(P,Z,family);assert np.allclose(t,total,atol=1e-10)
    comb=np.char.add(np.char.add(family.astype(str),"|"),code.astype(str))
    t,wfc,bfc=parts(P,Z,comb);assert np.allclose(t,total,atol=1e-10)
    # Within-family code increment is calculated independently from conditional centroids.
    inc=np.zeros_like(total)
    for g in sorted(set(family)):
        k=family==g;m=P[:,k].sum(1);s=P[:,k]@Z[k]
        c=np.divide(s,m[:,None],out=np.zeros_like(s),where=m[:,None]>0)
        for h in sorted(set(code[k])):
            q=k&(code==h);n=P[:,q].sum(1);t=P[:,q]@Z[q]
            d=np.divide(t,n[:,None],out=np.zeros_like(t),where=n[:,None]>0)
            inc+=n[:,None]*(d-c)**2
    assert np.max(abs(wfc+inc-wf))<1e-10
    assert np.max(abs(wfc+inc+bf-total))<1e-10
    vals={"total":total,"within_code":wc,"between_code":bc,"within_family":wf,"between_family":bf,"within_family_code":wfc,"incremental_code_within_family":inc}
    # First two axes are standardized wing morphology; third is log mass.
    return {k:np.c_[a[:,:2].sum(1),a[:,2]] for k,a in vals.items()}

def fractions(m):
    a=np.asarray(m["total"])
    return {k:[float(x/y) if y>1e-15 else None for x,y in zip(v,a)] for k,v in m.items() if k!="total"}

def decompose_cohort(R,Z,code,family,rc,region):
    if R.shape[1]==0:return {"status":"SUPPORT_STOP","cells":0}
    P=R.T.astype(float);P/=P.sum(1)[:,None]
    d=decomposition(P,Z,code,family)
    support={r:{"cells":int((region==r).sum()),"blocks":{str(g):len(np.unique(rc[region==r]//g,axis=0)) for g in GRAINS}} for r in REGIONS}
    admitted=[r for r in REGIONS if support[r]["cells"]>=100 and min(support[r]["blocks"].values())>=10]
    o={"cells":len(P),"support":support,"admitted_regions":admitted,"domain_order":["wing_AR_logWL","log_mass"],"status":"COMPLETE" if len(admitted)>=4 else "SUPPORT_STOP","grains":{},"majority_within_code":False}
    for g in GRAINS:
        b=np.unique(rc//g,axis=0,return_inverse=True)[1]
        by={}
        for r in sorted(set(region)):
            q=region==r;w=balanced_weights(region[q],b[q])
            m={k:(w@x[q]).tolist() for k,x in d.items()}
            active=R[:,q].any(1)
            rich=R[:,q].T.astype(int)@np.eye(4)[[list(v.STRATA).index(c) for c in code]]
            prop=P[q]@np.eye(4)[[list(v.STRATA).index(c) for c in code]]
            by[r]={"means":m,"fractions":fractions(m),"active_species":int(active.sum()),
                "active_species_by_code":{c:int((active&(code==c)).sum()) for c in v.STRATA},
                "active_species_by_family":{str(f):int((active&(family==f)).sum()) for f in sorted(set(family[active]))},
                "category_opportunity":opportunity(prop,rich,w),"zero_wing_variance_cells":int((d["total"][q,0]<=1e-15).sum())}
        rec={"regions":by};o["grains"][str(g)]=rec
        if len(admitted)<4:continue
        means={k:np.array([by[r]["means"][k] for r in admitted]) for k in d}
        agg={k:x.mean(0).tolist() for k,x in means.items()}
        f=fractions(agg);p=means["within_code"][:,0]/means["total"][:,0]
        loo=(means["within_code"][:,0].sum()-means["within_code"][:,0])/(means["total"][:,0].sum()-means["total"][:,0])
        rec.update(aggregate_means=agg,aggregate_fractions=f,majority_regions=int((p>.5).sum()),min_omit_region_fraction=float(loo.min()),
            descriptive_majority=bool(f["within_code"][0]>.5 and (p>.5).sum()>=math.ceil(2*len(admitted)/3) and loo.min()>.5))
    if len(admitted)>=4:o["majority_within_code"]=all(t["descriptive_majority"] for t in o["grains"].values())
    return o

if __name__=="__main__":main()
