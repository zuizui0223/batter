"""V33: cross-domain cross-genus functional routing, V32 pinned support."""
from pathlib import Path
import json
import hashlib
import numpy as np
from scipy.spatial.distance import cdist
from pyproj import Transformer
import macro_fd_v32_regional_pool_transfer as v
OUT=Path("macro_fd_v33_result.json")
SEED=20261129
NREP=199
MODES=("T","A","G","F_wing","F_strategy")
DOMAINS=("wing","strategy")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V33_STATUS",o["status"],flush=True)
def kernel(Z,g,domain):
    # Outcome traits excluded from the routing distance.
    cols=np.r_[0:12,14] if domain=="wing" else np.r_[12:14,14]
    return np.exp(-cdist(Z[:,cols],Z[:,cols],"sqeuclidean")/4)
def routing(pc,ps,K,g):
    K=K*(g[:,None]!=g[None,:])
    den=K@ps
    q=pc@K.T
    L=np.ones_like(q)
    np.divide(q,den[None,:],out=L,where=den[None,:]>1e-15)
    L=.5+.5*L
    assert np.isfinite(L).all() and (L>=.5-1e-12).all()
    return L,den<=1e-15
def pred(L,pt,Z):
    w=L*pt[None,:];den=w.sum(1)
    assert (den>0).all()
    return (w@Z)/den[:,None]
def score(y,p,domain):
    sl=slice(12,14) if domain=="wing" else slice(0,12)
    return ((y[:,sl]-p[:,sl])**2).sum(1)
def shuffled_labels(geo,Z):
    rng=np.random.default_rng(SEED)
    groups=[np.flatnonzero(geo==k) for k in np.unique(geo)]
    movable=[ix for ix in groups if len(ix)>1 and np.any(Z[ix]!=Z[ix[0]])]
    perms=[]
    for _ in range(NREP):
        p=np.arange(len(geo))
        for ix in movable:p[ix]=rng.permutation(ix)
        assert np.array_equal(geo[p],geo)
        perms.append(p)
    return perms,sum(len(ix) for ix in movable)/len(geo)
def evaluate(X,P,Z,scale,reg,rc,g,perms,grain,old):
    b=v.block_ids(rc//grain);rs=sorted(set(reg));Y=P@Z;H=v.group_matrix(g)
    kernels={d:kernel(Z,g,d) for d in DOMAINS}
    records={};null=[];maxerr=0.
    for region in rs:
        target=reg==region;train=(~target)&~np.isin(b,b[target]);ti=np.flatnonzero(target)
        assert not set(b[target])&set(b[train]) and len(set(reg[train]))==len(rs)-1
        keys=sorted(set(map(tuple,rc[target]//grain)),key=v.keyhash)
        lookup={k:i%5 for i,k in enumerate(keys)}
        fold=np.array([lookup[tuple(k)] for k in rc[target]//grain])
        pc,ps=v.analog(X,P,reg,b,train,target)
        c=pc@Z;L,p=v.likelihood(pc,ps,H)
        rr={d:routing(pc,ps,kernels[d],g) for d in DOMAINS}
        tw=v.weights(reg,b,target)[target]
        losses=np.full((len(ti),len(MODES),2),np.nan)
        missing=np.zeros(2);ctx=[]
        for k in range(5):
            te=fold==k;cal=fold==(k+1)%5;cali=ti[cal];testi=ti[te]
            assert cal.sum()>=30 and te.sum()>=30 and len(set(b[cali]))>=2 and len(set(b[testi]))>=2
            assert not set(b[cali])&set(b[testi]) and not set(b[cali])&set(b[train])
            mask=np.zeros(len(reg),bool);mask[cali]=True;wc=v.weights(reg,b,mask)[mask]
            pt=wc@P[cali];T=pt@Z;A=c[te]+(T-wc@c[cal]);A[:,:12]=v.project(A[:,:12]*scale)/scale
            G=v.predict_group(L[te],H,pt,Z)
            preds=[np.tile(T,(te.sum(),1)),A,G]+[pred(rr[d][0][te],pt,Z) for d in DOMAINS]
            for i,pr in enumerate(preds):
                assert np.allclose(pr[:,:12].sum(1)*scale,1)
                for j,d in enumerate(DOMAINS):losses[te,i,j]=score(Y[testi],pr,d)
            missing+=tw[te].sum()*np.array([pt@rr[d][1] for d in DOMAINS])
            ctx.append((te,pt))
        assert np.isfinite(losses).all()
        m=np.einsum("i,imk->mk",tw,losses)
        for i,model in enumerate(MODES[:3]):
            ref=np.array(old["regions"][region]["MSE"][model])[[1,2]]
            maxerr=max(maxerr,float(np.max(np.abs(m[i]-ref))))
        assert maxerr<=1e-8,(region,maxerr)
        # Random routing labels are permuted jointly for source and recipient, while actual response traits remain fixed.
        vals=[]
        for perm in perms:
            lp,_=routing(pc,ps,kernels["wing"][np.ix_(perm,perm)],g)
            ss=np.zeros(len(ti))
            for te,pt in ctx:ss[te]=score(Y[ti[te]],pred(lp[te],pt,Z),"wing")
            vals.append(float(tw@ss))
        if vals:null.append(vals)
        records[region]={"cells":len(ti),"blocks":len(keys),"MSE":dict(zip(MODES,m.tolist())),"no_donor_calibration_mass":dict(zip(DOMAINS,missing.tolist()))}
        print("V33_REGION",grain,region,records[region],flush=True)
    m=np.mean([list(x["MSE"].values()) for x in records.values()],axis=0);result={"status":"SCORED","MSE":dict(zip(MODES,m.tolist())),"max_v32_replay_abs":maxerr,"regions":records,"domains":{}}
    for j,d in enumerate(DOMAINS):
        f="F_"+d;i=MODES.index(f)
        by={a:np.array([x["MSE"][a][j]-x["MSE"][f][j] for x in records.values()]) for a in MODES[:3]}
        result["domains"][d]={"relative_gain":{a:float(1-m[i,j]/m[MODES.index(a),j]) for a in MODES[:3]},"positive_regions":{a:int((v>0).sum()) for a,v in by.items()},"leave_one_region_min_gain":{a:float(((v.sum()-v)/(len(rs)-1)).min()) for a,v in by.items()}}
    if null:
        a=np.mean(np.array(null),axis=0);q=np.quantile(a,[.025,.5,.975]);r=result["domains"]["wing"];obs=m[MODES.index("F_wing"),0]
        r["null"]={"draws":len(a),"quantiles":q.tolist(),"rank_le":float(np.mean(a<=obs+1e-12))}
        result["primary_pass"]=bool(all(x>0 for x in r["relative_gain"].values()) and all(r["positive_regions"][a]>=5 for a in ("A","T")) and all(r["leave_one_region_min_gain"][a]>0 for a in ("A","T")) and obs<q[0])
    return result
def selftest():
    p=np.array([.2,.3,.5]);pc=np.array([p,p]);g=np.array([0,1,2]);z=np.zeros((3,15));z[:,0]=[1,0,0];z[:,1]=[0,1,1];z[:,12]=[.5,1.,2.];z[:,14]=[0,1,2]
    K=kernel(z,g,"wing")
    z2=z.copy();z2[:,12]+=np.arange(3)*100
    assert np.array_equal(K,kernel(z2,g,"wing"))
    L,m=routing(pc,p,K,g)
    assert not m.any() and np.allclose(L,1) and np.allclose(pred(L,p,z),p@z)
    L,m=routing(pc,p,K,np.zeros(3,int));assert m.all() and np.allclose(L,1)
def main():
    o={"status":"START","stage":"cross-genus cross-domain climate routing","protocol":"MACRO_FD_V33_CROSS_DOMAIN_ROUTING_CONTRACT.md","domains":list(DOMAINS),"models":list(MODES),"cohorts":{}}
    try:
        selftest();v.check_overlap()
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);a,b,_=v.acquire(o);broad=v.mapping(a,b,names,w,o).sort_index()
        tab=broad.loc[broad.index.intersection(w.index)].sort_index();assert len(tab)==234 and len(broad)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in v.REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=v.edges(T,shape);o["status"]="CLIMATE_ACQUISITION";save(o)
        clim,cc=v.climate(o,tx,ty);assert o["climate"]["sha256"]==v.CLIM_HASH
        priorfile=Path(__file__).resolve().parent/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json"
        old=json.loads(priorfile.read_text());o["v32_raw_sha256"]=hashlib.sha256(priorfile.read_bytes()).hexdigest()
        assert o["climate"]["members"]==old["climate"]["members"]
        assert o["trait_source"]==old["trait_source"] and o["range_source"]==old["range_source"]
        assert o["sources"]==old["sources"] and o["trait_mapping"]==old["trait_mapping"]
        Z,scale=v.encode(tab,w,True);_,g=np.unique([n.split("_")[0] for n in tab.index],return_inverse=True)
        geo,info=v.geography(R[[names.index(n) for n in tab.index]],reg)
        perms,movable=shuffled_labels(geo,Z[:,np.r_[0:12,14]])
        o["null_movable_fraction"]=movable;o["geography_bins"]=info
        for tag,threshold in (("primary",.2),("higher_coverage",.5)):
            P,keep,rec=v.select(R,names,tab,reg,rc,clim,cc,threshold)
            assert rec["cells"]==old["cohorts"][tag]["cells"] and rec["admitted_regions"]==old["cohorts"][tag]["admitted_regions"] and rec["regions"]==old["cohorts"][tag]["regions"]
            o["cohorts"][tag]=rec;rec["tests"]={};o["status"]="SCORING_"+tag;save(o)
            for grain in (5,10):
                rec["tests"][str(grain)]=evaluate(clim[keep],P,Z,scale,reg[keep],rc[keep],g,perms if tag=="primary" else [],grain,old["cohorts"][tag]["tests"]["climate"][str(grain)])
                save(o)
        o["primary_pass"]=bool(movable>=.5 and all(x.get("primary_pass",False) for x in o["cohorts"]["primary"]["tests"].values()))
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;o["error"]=str(e)[:500];save(o);raise
if __name__=="__main__":main()
