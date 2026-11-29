"""V32: transfer from environmental analogues with disjoint target regional pool calibration."""
import collections as C,hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from combine_v6b_coverage import acquire,COARSE
from macro_fd_v7_multidomain import mapping
from macro_fd_v5_structure import edges,check_overlap,climate,gedi
from macro_fd_v9_strategy import project,STRATA
from macro_fd_v11_wing_phylogeography import geography
from macro_fd_v16_batamp_structure import ENV_HASH,CLIM_HASH
OUT=Path("macro_fd_v32_result.json")
MODELS=("N","C","T","A","G")
SEED=20261129
NREP=199
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("GLOBAL_V32_REPORT="+json.dumps(o,allow_nan=False),flush=True)
def keyhash(v):return hashlib.sha256(repr(tuple(v)).encode()).hexdigest()
def block_ids(rc):
    return np.unique(rc,axis=0,return_inverse=True)[1]
def weights(reg,b,mask):
    w=np.zeros(len(reg));ix=np.flatnonzero(mask);rr=sorted(set(reg[ix]))
    for r in rr:
        j=ix[reg[ix]==r];_,inv,c=np.unique(b[j],return_inverse=True,return_counts=True)
        w[j]=1/(len(rr)*len(c)*c[inv])
    assert np.isclose(w.sum(),1)
    return w
def loss(e,common):
    v=(e[:,:12]**2).sum(1)
    if not common:return np.c_[v,e[:,12]**2]
    w=(e[:,12:14]**2).sum(1)
    return np.c_[(w+v)/2,w,v,e[:,14]**2]
def encode(tab,w,common):
    s=np.eye(4)[[STRATA.index(x) for x in tab.stratum]]
    J=(tab[COARSE].to_numpy(float)[:,:,None]*s[:,None,:]).reshape(len(tab),12)
    assert np.allclose(J.sum(1),1) and (J>=0).all()
    scale=np.sqrt(((J-J.mean(0))**2).sum(1).mean());assert scale>0
    if common:
        a=w.loc[tab.index,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
        a[:,1:]=np.log(a[:,1:]);a=(a-a.mean(0))/a.std(0)
        Z=np.c_[J/scale,a[:,:2]/np.sqrt(2),a[:,2]]
    else:
        a=np.log(tab.mass.to_numpy(float));a=(a-a.mean())/a.std()
        Z=np.c_[J/scale,a]
    assert np.isfinite(Z).all()
    return Z,scale
def group_matrix(g):
    g=np.unique(g,return_inverse=True)[1]
    h=csr_matrix((np.ones(len(g)),(g,np.arange(len(g)))),shape=(int(g.max()+1),len(g)))
    return h
def analog(X,P,reg,b,train,query):
    w=weights(reg,b,train);mu=w[train]@X[train];sd=np.sqrt(w[train]@((X[train]-mu)**2));sd[sd<1e-12]=1
    V=(X-mu)/sd;qi=np.flatnonzero(query);rs=sorted(set(reg[train]));pc=np.zeros((len(qi),P.shape[1]))
    for r in rs:
        ix=np.flatnonzero(train&(reg==r));assert len(ix)>=64
        # Stable sorting of squared distance, with source rows in fixed ascending native-cell order.
        for start in range(0,len(qi),32):
            take=qi[start:start+32]
            d=cdist(V[take],V[ix],"sqeuclidean")
            k=np.argsort(d,axis=1,kind="stable")[:,:64]
            dd=np.take_along_axis(d,k,axis=1)
            cells=ix[k];a=np.exp(-dd/(2*np.maximum(dd[:,-1,None],1e-12)))
            for j,c in enumerate(cells):
                _,g,n=np.unique(b[c],return_inverse=True,return_counts=True)
                a[j]/=n[g]
            a/=a.sum(1)[:,None]
            pc[start:start+len(take)]+=np.einsum("ij,ijk->ik",a,P[cells])/len(rs)
    assert np.allclose(pc.sum(1),1) and (pc>=0).all()
    return pc,w[train]@P[train]
def likelihood(pc,ps,H):
    q=(H@pc.T).T;p=np.asarray(H@ps).ravel()
    L=np.ones_like(q)
    np.divide(q,p[None,:],out=L,where=p[None,:]>1e-15)
    L=.5+.5*L
    assert np.isfinite(L).all() and (L>=.5).all()
    return L,p
def predict_group(L,H,pt,Z):
    t=np.asarray(H@pt).ravel();u=H@(pt[:,None]*Z)
    den=L@t;assert (den>0).all()
    pred=(L@u)/den[:,None]
    assert np.isfinite(pred).all()
    return pred
def summarize_region(sc,w,folds):
    m=np.einsum("i,imk->mk",w,sc)
    return {"MSE":dict(zip(MODELS,m.tolist())),"gains":{a:(m[MODELS.index(a)]-m[-1]).tolist() for a in MODELS[:-1]},"folds":folds}
def evaluate(X,P,Z,scale,reg,rc,groups,perms,common,grain,observer=None):
    b=block_ids(rc//grain);rs=sorted(set(reg));Y=P@Z;H=group_matrix(groups)
    records={};null=[];domain_n=4 if common else 2
    # Permutations are fixed globally; each draw reused in every region and both grains.
    HM=[group_matrix(p) for p in perms]
    for r in rs:
        target=reg==r;train=(~target)&~np.isin(b,b[target])
        source_boundary_excluded=int((~target).sum()-train.sum())
        assert not set(b[target])&set(b[train])
        assert len(set(reg[train]))==len(rs)-1
        ti=np.flatnonzero(target)
        keys=sorted(set(map(tuple,rc[target]//grain)),key=keyhash)
        lookup={k:i%5 for i,k in enumerate(keys)}
        fold=np.array([lookup[tuple(k)] for k in rc[target]//grain])
        pc,ps=analog(X,P,reg,b,train,target)
        c=pc@Z;N=ps@Z;L,p=likelihood(pc,ps,H)
        by=[];sc=np.full((len(ti),len(MODELS),domain_n),np.nan);ctx=[]
        tweight=weights(reg,b,target)[target]
        for k in range(5):
            te=fold==k;cal=fold==(k+1)%5
            cali=ti[cal];testi=ti[te]
            if cal.sum()<30 or te.sum()<30 or len(set(b[cali]))<2 or len(set(b[testi]))<2:
                return {"status":"FOLD_SUPPORT_STOP","region":r,"fold":k,"cal_cells":int(cal.sum()),"test_cells":int(te.sum()),"cal_blocks":len(set(b[cali])),"test_blocks":len(set(b[testi]))}
            assert not set(b[cali])&set(b[testi])
            assert not set(b[cali])&set(b[train]) and not set(b[testi])&set(b[train])
            mask=np.zeros(len(reg),bool);mask[cali]=True
            wc=weights(reg,b,mask)[mask]
            pt=wc@P[cali];assert np.isclose(pt.sum(),1)
            t=pt@Z
            A=c[te]+(t-wc@c[cal])
            A[:,:12]=project(A[:,:12]*scale)/scale
            G=predict_group(L[te],H,pt,Z)
            preds=[np.tile(N,(te.sum(),1)),c[te],np.tile(t,(te.sum(),1)),A,G]
            if observer is not None:
                observer(r,k,testi,Y[testi,:12],t[:12],A[:,:12],tweight[te])
            for i,v in enumerate(preds):
                assert np.allclose(v[:,:12].sum(1)*scale,1)
                sc[te,i]=loss(Y[testi]-v,common)
            ww=tweight[te]/tweight[te].sum();ms=np.einsum("i,imk->mk",ww,sc[te])
            ctx.append((te,pt))
            by.append({"fold":k,"cal_cells":int(cal.sum()),"test_cells":int(te.sum()),"cal_blocks":len(set(b[cali])),"test_blocks":len(set(b[testi])),"cal_pool_species":int((pt>0).sum()),"test_incidence_mass_in_cal_pool":float(ww@P[testi][:,pt>0].sum(1)),"target_pool_mass_in_source_absent_genera":float(np.sum((H@pt)[p<=1e-15])),"G_T":(ms[2]-ms[4]).tolist(),"G_A":(ms[3]-ms[4]).tolist(),"G_C":(ms[1]-ms[4]).tolist()})
        assert np.isfinite(sc).all()
        rec=summarize_region(sc,tweight,by);rec["cells"]=len(ti);rec["blocks"]=len(keys);rec["source_boundary_excluded_cells"]=source_boundary_excluded;rec["source_training_cells"]=int(train.sum())
        records[r]=rec
        if len(HM):
            vv=[]
            for h in HM:
                l,_=likelihood(pc,ps,h)
                s=np.zeros((len(ti),domain_n))
                for te,pt in ctx:s[te]=loss(Y[ti[te]]-predict_group(l[te],h,pt,Z),common)
                vv.append(tweight@s)
            null.append(np.asarray(vv))
        print("V32_REGION_COMPLETE",grain,r,flush=True)
    m=np.mean([list(v["MSE"].values()) for v in records.values()],axis=0)
    gains={a:m[i]-m[-1] for i,a in enumerate(MODELS[:-1])}
    regional={a:sum(v["gains"][a][0]>0 for v in records.values()) for a in ("T","A","C","N")}
    both=sum(v["gains"]["T"][0]>0 and v["gains"]["A"][0]>0 for v in records.values())
    omit={}
    for a in MODELS[:-1]:
        v=np.array([x["gains"][a] for x in records.values()])
        omit[a]=((v.sum(0)-v)/(len(rs)-1)).min(0).tolist()
    out={"status":"SCORED","grain":grain,"MSE":dict(zip(MODELS,m.tolist())),"gains":{k:v.tolist() for k,v in gains.items()},"relative_G_gain":{k:np.divide(v,m[MODELS.index(k)],out=np.zeros_like(v),where=m[MODELS.index(k)]>1e-15).tolist() for k,v in gains.items()},"regions":records,"positive_regions":regional,"positive_regions_joint_T_A":both,"delete_one_region_min_gain":omit}
    domain_ok=bool((gains["T"][:3]>0).all() and (gains["A"][:3]>0).all()) if common else bool(gains["T"][0]>0 and gains["A"][0]>0)
    out["non_null_screen"]=bool(all(v[0]>0 for v in gains.values()) and domain_ok and both>=math.ceil(len(rs)*5/6) and all(v[0]>0 for v in omit.values()))
    if null:
        a=np.mean(null,axis=0);q=np.quantile(a,[.025,.5,.975],axis=0)
        out["null"]={"draws":len(perms),"quantiles":q.tolist(),"rank_le":(a<=m[-1]+1e-12).mean(0).tolist(),"actual_below_q025":(m[-1]<q[0]).tolist()}
        out["primary_pass"]=bool(out["non_null_screen"] and m[-1,0]<q[0,0])
    return out
def permutations(g,geo):
    r=np.random.default_rng(SEED);strata=[np.flatnonzero(geo==k) for k in np.unique(geo)]
    mutable=[a for a in strata if len(set(g[a]))>1];P=[]
    for i in range(NREP):
        p=g.copy()
        for a in mutable:p[a]=r.permutation(g[a])
        assert np.array_equal(np.bincount(p),np.bincount(g))
        P.append(p)
    return P,{"draws":len(P),"mutable_fraction":sum(len(a) for a in mutable)/len(g),"changed_fraction_quantiles":np.quantile([np.mean(p!=g) for p in P],[0,.5,1]).tolist()}
def select(X,names,tab,reg,rc,clim,cc,threshold,mask=None,regions=None):
    ids=[names.index(n) for n in tab.index];R=X[ids];full=X.sum(0);rich=R.sum(0)
    cov=np.divide(rich,full,out=np.zeros_like(full,float),where=full>0)
    ok=(rich>=5)&(cov>=threshold)&(cc>=.5)&np.isfinite(clim).all(1)
    if mask is not None:ok&=mask
    use=[];support={}
    for r in (list(REGIONS) if regions is None else regions):
        q=ok&(reg==r);b5=len(np.unique(rc[q]//5,axis=0));b10=len(np.unique(rc[q]//10,axis=0))
        a={"cells":int(q.sum()),"blocks5":b5,"blocks10":b10,"coverage_median":float(np.median(cov[q])) if q.any() else None}
        a["admitted"]=bool(q.sum()>=100 and b5>=10 and b10>=10)
        support[r]=a
        if a["admitted"]:use.append(r)
    keep=ok&np.isin(reg,use)
    P=R[:,keep].T.astype(float);P/=P.sum(1,keepdims=True)
    return P,keep,{"cells":int(keep.sum()),"regions":support,"admitted_regions":use,"species":len(tab),"coverage_threshold":threshold}
def run_cohort(o,tag,X,names,tab,w,reg,rc,clim,cc,threshold,mask=None,regions=None,common=True,do_null=False,env_extra=None):
    P,keep,rec=select(X,names,tab,reg,rc,clim,cc,threshold,mask,regions)
    o["cohorts"][tag]=rec
    if len(rec["admitted_regions"])<(6 if tag=="primary" else 4):
        rec["status"]="REGION_SUPPORT_STOP";return
    if tag=="primary":assert rec["cells"]==7264 and [rec["regions"][r]["cells"] for r in REGIONS]==[779,1297,812,1733,2087,556]
    if tag=="woody":assert rec["cells"]==2232
    if tag=="broad":assert rec["cells"]==7146
    Z,scale=encode(tab,w,common)
    _,g=np.unique([n.split("_")[0] for n in tab.index],return_inverse=True)
    rec["genera"]=int(g.max()+1);rec["domain_order"]=["joint","wing","strategy","mass"] if common else ["strategy","mass"]
    R=X[[names.index(n) for n in tab.index]]
    geo,inf=geography(R,reg);rec["geography_bins"]=inf
    perms=[]
    if do_null:perms,rec["null_support"]=permutations(g,geo)
    rec["status"]="ADMITTED";rec["tests"]={}
    for kind,A in [("climate",clim[keep])]+([("climate_structure",np.c_[clim[keep],env_extra[keep]])] if env_extra is not None else []):
        rec["tests"][kind]={}
        for grain in (5,10):
            rec["tests"][kind][str(grain)]=evaluate(A,P,Z,scale,reg[keep],rc[keep],g,perms,common,grain)
    rec["primary_pass"]=bool(do_null and rec["null_support"]["mutable_fraction"]>=.5 and all(v.get("primary_pass",False) for v in rec["tests"]["climate"].values()))
    rec["status"]="COMPLETE";save(o)
def selftest():
    p=np.array([.2,.3,.5]);z=np.array([[1.,0.],[0.,1.],[.2,.8]])
    H=group_matrix([0,0,1]);pc=np.array([p]);L,_=likelihood(pc,p,H)
    assert np.allclose(L,1) and np.allclose(predict_group(L,H,p,z),p@z)
def main():
    o={"stage":"calibrated regional pool functional transfer","status":"START","models":{"N":"source mean","C":"source environmental analog","T":"target calibration mean","A":"additive calibrated analog","G":"target calibration species pool reweighted by source genus environmental affinities"},"limits":["same potential range/trait archive, not independent surveys","target calibration uses mapped species incidences in disjoint blocks","not zero-shot transfer or actual occupancy","known traits of calibration pool species used; no test-cell trait composition or incidence in predictors","coarse strategy source coding","genus is not full phylogeny","no new structural endpoint tuning"],"cohorts":{}}
    try:
        selftest();check_overlap()
        names,R,shape,crs,T=read_ranges(o);assert len(names)==1141
        w=wing(o);a,b,_=acquire(o);broad=mapping(a,b,names,w,o).sort_index()
        tab=broad.loc[broad.index.intersection(w.index)].sort_index();assert len(tab)==234 and len(broad)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        _,la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e);_,lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=edges(T,shape);o["status"]="CLIMATE_ACQUISITION";save(o)
        clim,cc=climate(o,tx,ty);assert o["climate"]["sha256"]==CLIM_HASH
        prior=json.loads((Path(__file__).resolve().parent/"MACRO_FD_V5_MEASURED_STRUCTURE_RESULT.json").read_text())
        assert o["climate"]["members"]==prior["climate"]["members"]
        o["status"]="PRIMARY_CLIMATE";save(o);run_cohort(o,"primary",R,names,tab,w,reg,rc,clim,cc,.2,do_null=True)
        o["status"]="COVERAGE_SENSITIVITY";save(o);run_cohort(o,"higher_coverage",R,names,tab,w,reg,rc,clim,cc,.5)
        o["status"]="GEDI_SECONDARY";save(o)
        try:
            veg,vc=gedi(o,tx,ty)
            assert {k:v["sha256"] for k,v in o["GEDI"]["metrics"].items()}==ENV_HASH
            assert o["GEDI"]["common_native_pixels"]==749456
            env=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)&(vc>=.5)&np.isfinite(veg).all(1)
            woody=env&(veg[:,0]>5)&(veg[:,1]>=.3)
            run_cohort(o,"broad",R,names,broad,w,reg,rc,clim,cc,.8,mask=env,common=False)
            run_cohort(o,"woody",R,names,tab,w,reg,rc,clim,cc,.2,mask=woody,regions=["North_America","East_Asia","South_America","Africa"],env_extra=veg)
        except Exception as e:o["secondary_environment_stop"]=type(e).__name__
        o["primary_pass"]=o["cohorts"]["primary"].get("primary_pass",False);o["status"]="COMPLETE";save(o)
    except Exception as e:o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o)
if __name__=="__main__":main()
