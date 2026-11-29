"""V34 fixed-source global acoustic geography; primary matched-roster geometry and structure."""
from pathlib import Path
import hashlib,io,json,zipfile,os
import numpy as np,pandas as pd,requests
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v5_structure import check_overlap,edges,climate,gedi
from macro_fd_v7_multidomain import distance
from macro_fd_v11_wing_phylogeography import geography
from macro_fd_v16_batamp_structure import CLIM_HASH,ENV_HASH
import macro_fd_v32_regional_pool_transfer as v
ROOT=Path(__file__).resolve().parent
OUT=Path("macro_fd_v34_result.json")
SEED=20261129
REPS=1999
RESP=["acoustic_residual","acoustic_MPD","wing_residual","wing_MPD","K_residual","K_raw"]
def numpy_scalar(v):
    if isinstance(v,np.generic):return v.item()
    raise TypeError(type(v).__name__)
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=numpy_scalar)+"\n")
    print("V34_STAGE",o["status"],flush=True)
def digest(b):return hashlib.sha256(b).hexdigest()
def source(o):
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15310012081/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,60)) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>2*1024**2:raise ValueError("source cap")
    assert digest(b)=="81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4"
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        receipt=json.loads(z.read("receipt.json"))
        assert receipt["document_sha256"]=="57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16"
        raw=z.read("candidate_table.csv")
    a=pd.read_csv(io.BytesIO(raw));assert a.shape==(329,8) and a.columns.tolist()==["Suborder","Family","Species","Band","BM","Call  Dur","PF","Ech.T"]
    norm=lambda s:"_".join(s.strip().casefold().replace("_"," ").split())
    a["name"]=a.Species.map(norm)
    assert a.name.is_unique and a.name.str.fullmatch(r"[a-z]+_[a-z]+").all()
    x=a[["PF","Call  Dur","Band"]].apply(pd.to_numeric,errors="coerce")
    good=np.isfinite(x)&x.gt(0)
    o["acoustic_source"]={"doi":receipt["doi"],"artifact":15310012081,"zip_sha256":digest(b),"table_sha256":digest(raw),"document_sha256":receipt["document_sha256"],"rows":len(a),"positive":good.sum().astype(int).to_dict(),"family_counts":a.Family.value_counts().astype(int).to_dict(),"invalid_primary_names":a.loc[~good[["PF","Call  Dur"]].all(1),"name"].tolist(),"columns":a.columns.tolist(),"semantics":"search-phase PF kHz and call duration ms; table 3, measured/non-imputed per paper"}
    return a.loc[good[["PF","Call  Dur"]].all(1)].set_index("name")
def group_ids(a):return np.unique(a,return_inverse=True)[1]
def expected(D,g):
    H=np.eye(int(g.max())+1)[g];sz=H.sum(0)
    M=(H.T@D@H)/np.outer(sz,sz)
    M[np.diag_indices(len(sz))]*=np.divide(sz,sz-1,out=np.zeros_like(sz),where=sz>1)
    E=H@M@H.T;np.fill_diagonal(E,0)
    assert np.allclose(E,E.T) and np.allclose(np.diag(E),0)
    return E
def zscore(X):
    X=np.array(X,float);assert np.isfinite(X).all() and (X.std(0)>0).all()
    return (X-X.mean(0))/X.std(0)
def block(rc,g):return v.block_ids(rc//g)
def cohort(M,full,reg,rc,threshold,mask):
    n=M.sum(0);cov=np.divide(n,full,out=np.zeros_like(n,float),where=full>0)
    ok=(n>=5)&(cov>=threshold)&mask;use=[];info={}
    for r in REGIONS:
        q=ok&(reg==r);n5=len(np.unique(rc[q]//5,axis=0));n10=len(np.unique(rc[q]//10,axis=0))
        admit=q.sum()>=100 and n5>=10 and n10>=10
        info[r]={"cells":int(q.sum()),"blocks5":n5,"blocks10":n10,"matched_species":int(M[:,q].any(1).sum()),"median_coverage":float(np.median(cov[q])) if q.any() else None,"admitted":bool(admit)}
        if admit:use.append(r)
    keep=ok&np.isin(reg,use)
    rec={"threshold":threshold,"eligible_all_cells":int(ok.sum()),"analysis_cells":int(keep.sum()),"admitted_regions":use,"regions":info,"supported":bool(keep.sum()>=1000 and len(use)>=4)}
    return keep,cov,rec
def mpd(P,D,den):return np.sum((P@D)*P,axis=1)/den
def perms(groups):
    rng=np.random.default_rng(SEED);strata=[np.flatnonzero(groups==i) for i in np.unique(groups)]
    moving=[a for a in strata if len(a)>1];ans=[]
    for _ in range(REPS):
        p=np.arange(len(groups))
        for a in moving:p[a]=rng.permutation(a)
        assert np.array_equal(groups[p],groups)
        ans.append(p)
    return np.array(ans),sum(map(len,moving))
def aggregate_vector(Y,r,b):
    w=v.weights(r,b,np.ones(len(r),bool))
    return (w@Y).tolist()
def matrix(P,den,w):return P.T@((w/den)[:,None]*P)
def corr(a,b):
    if min(np.std(a),np.std(b))<=1e-14:return None
    return float(np.corrcoef(a,b)[0,1])
def geo_test(P,den,W,A,E,EG,g,gg,r,rc,Y):
    # K is linear in the acoustic distance matrix for fixed wing distance and cell incidence.
    mw=mpd(P,W,den)
    tests={}
    for key,group,ex in [("genus",g,E),("genus_geography",gg,EG)]:
        ps,movable=perms(group);tests[key]={"movable_taxa":movable,"strata":len(set(group)),"grains":{}}
        for grain in (5,10):
            b=block(rc,grain);w=v.weights(r,b,np.ones(len(r),bool))
            L=W*matrix(P,den,w)-matrix(P,den,w*mw)
            np.fill_diagonal(L,0)
            obs=float((L*A).sum());expect=float((L*ex).sum())
            assert abs(obs-w@Y[:,-1])<1e-10
            if key=="genus":assert abs(obs-expect-w@Y[:,-2])<1e-10
            vals=np.array([(L*A[np.ix_(p,p)]).sum() for p in ps])
            q=np.quantile(vals,[.025,.5,.975]);res=obs-expect;region_res={}
            for reg in sorted(set(r)):
                ix=r==reg;wr=v.weights(r,b,ix)
                l=W*matrix(P,den,wr)-matrix(P,den,wr*mw);np.fill_diagonal(l,0)
                region_res[reg]=float((l*(A-ex)).sum())
            loo=[float(np.mean([x for k,x in region_res.items() if k!=reg])) for reg in region_res]
            tests[key]["grains"][str(grain)]={"observed_K":obs,"expected_K":expect,"residual":res,"null_quantiles":q.tolist(),"rank_le":float(np.mean(vals<=obs+1e-12)),"rank_ge":float(np.mean(vals>=obs-1e-12)),"region_residual":region_res,"delete_one_region_range":[min(loo),max(loo)],"pass":bool(movable>=20 and (obs<q[0] or obs>q[2]) and all(z*res>0 for z in loo))}
        tests[key]["pass"]=bool(all(t["pass"] for t in tests[key]["grains"].values()) and np.prod([t["residual"] for t in tests[key]["grains"].values()])>0)
    tests["primary_pass"]=bool(all(tests[k]["pass"] for k in ("genus","genus_geography")) and tests["genus"]["grains"]["5"]["residual"]*tests["genus_geography"]["grains"]["5"]["residual"]>0)
    return tests
def response(P,den,W,A,E,EW):
    mw=mpd(P,W,den);ma=mpd(P,A,den);me=mpd(P,E,den)
    K=mpd(P,W*A,den)-mw*ma;EK=mpd(P,W*E,den)-mw*me
    return np.c_[ma-me,ma,mw-mpd(P,EW,den),mw,K-EK,K]
def summarize(Y,r,rc):
    ans={}
    for grain in (5,10):
        b=block(rc,grain)
        ans[str(grain)]={"mean":dict(zip(RESP,aggregate_vector(Y,r,b))),"regions":{k:dict(zip(RESP,(v.weights(r,b,r==k)@Y).tolist())) for k in sorted(set(r))},"raw_W_A_cell_correlation":corr(Y[:,1],Y[:,3]),"conditional_W_A_cell_correlation":corr(Y[:,0],Y[:,2])}
    return ans
def ridge(X,Y,r,b,tr,te,nd,nb):
    w=v.weights(r,b,tr)[tr];xx=X[tr];mu=w@xx;sd=np.sqrt(w@((xx-mu)**2));ok=sd>1e-12;sd[~ok]=1.
    Z=(xx-mu)/sd;zt=(X[te]-mu)/sd;Z[:,~ok]=0;zt[:,~ok]=0
    ym=w@Y[tr];yc=Y[tr]-ym
    pred=[np.tile(ym,(te.sum(),1))]
    for n in (nd,nb,X.shape[1]):
        z=Z[:,:n];beta=np.linalg.solve(z.T@(w[:,None]*z)+.1*np.eye(n),z.T@(w[:,None]*yc))
        assert np.max(np.abs(z.T@(w[:,None]*(z@beta-yc))+.1*beta))<1e-8
        pred.append(ym+zt[:,:n]@beta)
    return np.stack([(p-Y[te])**2 for p in pred],axis=1)
def scoring(X,Y,r,rc,woody,nd,nb,grain,transfer):
    b=block(rc,grain);regions=sorted(set(r))
    keys=sorted(set(map(tuple,rc//grain)),key=v.keyhash);look={k:i%5 for i,k in enumerate(keys)}
    f=r if transfer else np.array([look[tuple(k)] for k in rc//grain])
    sc=np.full((len(Y),4,Y.shape[1]),np.nan);folds=[]
    for k in sorted(set(f)):
        te=f==k;tr=~te
        if transfer:tr&=~np.isin(b,b[te])
        assert not set(b[tr])&set(b[te])
        if len(set(b[te]))<5 or tr.sum()<100 or (not transfer and set(r[tr])!=set(r)) or (transfer and len(set(r[tr]))!=len(regions)-1):
            return {"status":"FOLD_SUPPORT_STOP","failed_fold":str(k)}
        sc[te]=ridge(X,Y,r,b,tr,te,nd,nb)
        m=np.einsum("i,ijk->jk",v.weights(r,b,te)[te],sc[te])
        folds.append({"fold":str(k),"test_cells":int(te.sum()),"train_cells":int(tr.sum()),"test_blocks":len(set(b[te])),"V_B":(m[2]-m[3]).tolist(),"V_N":(m[0]-m[3]).tolist()})
    assert np.isfinite(sc).all()
    w=v.weights(r,b,np.ones(len(r),bool));m=np.einsum("i,ijk->jk",w,sc);gain=m[2]-m[3]
    reg_g=[];by=[]
    for k in regions:
        ix=r==k;ww=v.weights(r,b,ix);reg_g.append(ww@(sc[:,2]-sc[:,3]))
        for bb in np.unique(b[ix]):by.append((sc[ix&(b==bb),2]-sc[ix&(b==bb),3]).mean(0))
    reg_g=np.array(reg_g);by=np.array(by);assert np.allclose(reg_g.mean(0),gain)
    loo=(reg_g.sum(0)-reg_g)/(len(regions)-1)
    pf=int(sum(x["V_B"][0]>0 for x in folds));pb=int((by[:,0]>0).sum())
    ok=bool(gain[0]>0 and m[0,0]>m[3,0] and loo[:,0].min()>0 and (pf>=int(np.ceil(2*len(regions)/3)) if transfer else pf>=4 and pb/len(by)>=.6))
    out={"status":"SCORED","MSE":dict(zip(["N","D","B","V"],m.tolist())),"V_B":gain.tolist(),"V_N":(m[0]-m[3]).tolist(),"relative_V_B":(gain/np.maximum(m[2],1e-15)).tolist(),"folds":folds,"positive_folds_primary":pf,"region_blocks":len(by),"positive_region_blocks":(by>0).sum(0).tolist(),"regional_V_B":dict(zip(regions,reg_g.tolist())),"leave_one_region_gain_range":[loo.min(0).tolist(),loo.max(0).tolist()],"pass":ok}
    out["woody"]={}
    for k,mask in [("yes",woody),("no",~woody)]:
        if mask.any():
            q=np.einsum("i,ijk->jk",v.weights(r,b,mask),sc)
            out["woody"][k]={"cells":int(mask.sum()),"relative_V_B":((q[2]-q[3])/np.maximum(q[2],1e-15)).tolist()}
    return out
def main():
    o={"stage":"V34 global sensory geography","status":"START","response_order":RESP,"cohorts":{}}
    try:
        a=source(o);names,R,shape,crs,T=read_ranges(o);w=wing(o)
        assert len(names)==1141
        ac=sorted(set(names)&set(a.index));nm=sorted(set(ac)&set(w.index))
        o["roster"]={"acoustic_range":len(ac),"joint_range_wing":len(nm),"joint_genera":len({x.split("_")[0] for x in nm}),"joint_names":nm,"acoustic_range_names":ac,"no_range":sorted(set(a.index)-set(names)),"joint_family_counts":a.loc[nm].Family.value_counts().astype(int).to_dict()}
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T;rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        lat0=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lat1=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        reg=np.full(len(rc),"other",dtype="U24")
        for name,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=name
        full=R.sum(0);allmask=np.ones(len(reg),bool);idx={n:i for i,n in enumerate(names)}
        broad=R[[idx[n] for n in ac]]
        Ab=distance(zscore(np.log(a.loc[ac,["PF","Call  Dur"]].to_numpy(float))))
        gb=group_ids([n.split("_")[0] for n in ac]);Eb=expected(Ab,gb)
        for tag,cut in [("broad_acoustic",.2),("broad_acoustic_high",.5)]:
            keep,cov,rec=cohort(broad,full,reg,rc,cut,allmask);o["cohorts"][tag]=rec
            if keep.any():
                P=broad[:,keep].T.astype(float);P/=P.sum(1)[:,None];den=1-(P*P).sum(1)
                Y=np.c_[mpd(P,Ab,den),mpd(P,Ab-Eb,den)]
                rec["mean_by_region"]={r:(v.weights(reg[keep],block(rc[keep],5),reg[keep]==r)@Y).tolist() for r in rec["admitted_regions"]}
        o["status"]="ACOUSTIC_AND_WING_ROSTER";save(o)
        if len(nm)<40 or o["roster"]["joint_genera"]<10:o["status"]="JOINT_ROSTER_STOP";save(o);return
        M=R[[idx[n] for n in nm]];raw=w.loc[nm,["AR","WL_N_m2"]].to_numpy(float);raw[:,1]=np.log(raw[:,1]);Z=zscore(raw)
        W=distance(Z);A=distance(zscore(np.log(a.loc[nm,["PF","Call  Dur"]].to_numpy(float))))
        g=group_ids([n.split("_")[0] for n in nm]);geo,info=geography(M,reg);gg=group_ids([f"{x}:{y}" for x,y in zip(g,geo)])
        E=expected(A,g);EG=expected(A,gg);EW=expected(W,g);o["geography_bins"]=info
        for tag,cut in [("joint",.2),("joint_high",.5)]:
            keep,cov,rec=cohort(M,full,reg,rc,cut,allmask);o["cohorts"][tag]=rec
            if not rec["supported"]:continue
            P=M[:,keep].T.astype(float);P/=P.sum(1)[:,None];den=1-(P*P).sum(1)
            Y=response(P,den,W,A,E,EW);assert np.isfinite(Y).all()
            rec["summary"]=summarize(Y,reg[keep],rc[keep])
            rec["geometry"]=geo_test(P,den,W,A,E,EG,g,gg,reg[keep],rc[keep],Y)
            print("V34_GEOMETRY",tag,rec["analysis_cells"],rec["geometry"],flush=True)
        o["status"]="GEOMETRY_COMPLETE";save(o)
        check_overlap();tx,ty=edges(T,shape)
        o["status"]="CLIMATE_ACQUISITION";save(o);clim,cc=climate(o,tx,ty)
        prior=json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
        assert o["climate"]["sha256"]==CLIM_HASH and o["climate"]["members"]==prior["climate"]["members"]
        o["status"]="GEDI_ACQUISITION";save(o);veg,vc=gedi(o,tx,ty)
        assert {k:t["sha256"] for k,t in o["GEDI"]["metrics"].items()}==ENV_HASH
        env=(np.maximum(lat0,lat1)<=51.6)&(np.minimum(lat0,lat1)>=-51.6)&(cc>=.5)&(vc>=.5)&np.isfinite(clim).all(1)&np.isfinite(veg).all(1)&(veg[:,2]>0)
        for tag,cut in [("structure",.2),("structure_high",.5)]:
            keep,cov,rec=cohort(M,full,reg,rc,cut,env);o["cohorts"][tag]=rec
            if not rec["supported"]:continue
            P=M[:,keep].T.astype(float);P/=P.sum(1)[:,None];den=1-(P*P).sum(1)
            Y=response(P,den,W,A,E,EW);gen=P@np.eye(g.max()+1)[g]
            D=np.c_[np.log(full[keep]),np.log(M[:,keep].sum(0)),cov[keep],np.abs(lat[keep]),cc[keep],vc[keep],gen,Y[:,3],P@Z]
            B=np.c_[D,clim[keep],np.log1p(veg[keep,0]),veg[keep,1],np.log1p(veg[keep,2])]
            X=np.c_[B,veg[keep,3]];assert np.isfinite(X).all() and np.isfinite(Y).all()
            woody=(veg[keep,0]>5)&(veg[keep,1]>=.3);rec["woody_cells"]=int(woody.sum());rec["tests"]={}
            for grain in (5,10):
                for transfer in (False,True):
                    k=("region" if transfer else "spatial")+"_"+str(grain)
                    rec["tests"][k]=scoring(X,Y,reg[keep],rc[keep],woody,D.shape[1],B.shape[1],grain,transfer)
            rec["primary_pass"]=all(x.get("pass",False) for x in rec["tests"].values())
            print("V34_STRUCTURE",tag,rec["analysis_cells"],json.dumps({k:{"status":x["status"],"relative_V_B":x.get("relative_V_B"),"pass":x.get("pass")} for k,x in rec["tests"].items()}),flush=True)
        o["geometry_pass"]=o["cohorts"]["joint"].get("geometry",{}).get("primary_pass",False)
        o["structure_pass"]=o["cohorts"]["structure"].get("primary_pass",False)
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,AssertionError):o["validation"]=str(e)[:150]
        save(o);raise
if __name__=="__main__":main()
