"""V62: exact family alignment null preserving all individual mapped range geometries."""
import json,math,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy.sparse import csr_matrix
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
import macro_fd_v61_geographic_family_availability as v61
OUT=Path("v62_range_geometry_family_alignment.json")
GRAINS=(5,10)
NREP=999
SEED=20261202
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V62_STAGE="+o["status"],flush=True)
def pair_matrices(edges,n):
    rows=[];cols=[];d=[];u=[];c=[]
    for k,(i,j,a,b) in enumerate(edges):
        un=np.r_[a,b];na=len(a);nb=len(b);nn=len(un)
        rows.extend([k]*nn);cols.extend(un)
        d.extend([1/na]*na+[-1/nb]*nb);u.extend([1/nn]*nn)
        c.append(nn*nn/(na*nb*(nn-1)))
    D=csr_matrix((d,(rows,cols)),shape=(len(edges),n))
    U=csr_matrix((u,(rows,cols)),shape=D.shape)
    assert np.allclose(np.asarray(D.sum(1)).ravel(),0)
    assert np.allclose(np.asarray(U.sum(1)).ravel(),1)
    return D,U,np.array(c)
def direct(D,U,c,labels):
    F=np.eye(int(labels.max())+1)[labels]
    O=np.sum((D@F)**2,axis=1)
    N=c*(1-np.sum((U@F)**2,axis=1))
    assert N.min()>-1e-10
    return np.c_[O,N,O-N]
def make_weight_matrices(D,U,c,w):
    a=(D.T@D.multiply(w[:,None])).tocsr()
    b=(U.T@U.multiply((w*c)[:,None])).tocsr()
    # E=O-N; N = constant - weighted squared union centroid.
    return a,b,float(w@c)
def eval_matrix(a,b,constant,labels):
    x=a.tocoo();y=b.tocoo()
    O=float(x.data[labels[x.row]==labels[x.col]].sum())
    N=constant-float(y.data[labels[y.row]==labels[y.col]].sum())
    return np.array([O,N,O-N])
def build_cache(mats,n):
    # Flatten upper-triangle entries; common family-label equality across all strata.
    # Use a single compressed union of nonzero off-diagonal locations.
    from scipy.sparse import triu
    coords=set()
    for a,b,c in mats:
        for x in (a,b):
            y=triu(x,k=1,format="coo")
            coords.update((y.row.astype(np.int64)*n+y.col).tolist())
    key=np.array(sorted(coords),dtype=np.int64)
    row=key//n;col=key%n
    coef=np.zeros((len(mats),2,len(key)))
    const=np.zeros((len(mats),2))
    for k,(a,b,c) in enumerate(mats):
        const[k]=[a.diagonal().sum(),c-b.diagonal().sum()]
        for j,x in enumerate((a,b)):
            y=triu(x,k=1,format="coo")
            idx=np.searchsorted(key,y.row.astype(np.int64)*n+y.col)
            assert np.array_equal(key[idx],y.row.astype(np.int64)*n+y.col)
            coef[k,j,idx]=(2 if j==0 else -2)*y.data
    return row,col,coef.reshape(len(mats)*2,len(key)),const
def eval_cache(cache,labels):
    row,col,coef,const=cache
    x=(coef@(labels[row]==labels[col]).astype(float)).reshape(const.shape)+const
    return np.c_[x,x[:,0]-x[:,1]]
def groups_for(R,reg,lat,shape):
    labs=sorted(set(REGIONS)|{"other"})
    cnt=R.sum(1);assert np.all(cnt>0)
    by=np.stack([R[:,reg==r].sum(1) for r in labs],axis=1)
    assert np.array_equal(by.sum(1),cnt)
    dom=np.argmax(by,axis=1)
    ab=np.floor(np.log2(cnt)).astype(int)
    P=R.reshape(len(R),*shape)
    perimeter=np.count_nonzero(P[:,1:,:]!=P[:,:-1,:],axis=(1,2))+np.count_nonzero(P[:,:,1:]!=P[:,:,:-1],axis=(1,2))
    assert np.all(perimeter>0)
    pb=np.floor(np.log2(perimeter)).astype(int)
    occupied=R.any(0)
    assert np.isfinite(lat[occupied]).all()
    mb=np.floor((R@np.where(occupied,lat,0.)/cnt+90)/20).astype(int)
    return {"unrestricted":np.zeros(len(R),int),"V11_geography":np.unique(np.c_[dom,ab],axis=0,return_inverse=True)[1],
            "primary_geometry":np.unique(np.c_[dom,ab,pb,mb],axis=0,return_inverse=True)[1]},{
            "area_cell_quantiles":np.quantile(cnt,[0,.25,.5,.75,1]).tolist(),
            "boundary_edge_quantiles":np.quantile(perimeter,[0,.25,.5,.75,1]).tolist(),
            "latitude_band_counts":{str(k):int((mb==k).sum()) for k in np.unique(mb)}}
def shuffle(labels,bins,rng):
    y=labels.copy()
    for ix in bins:y[ix]=rng.permutation(labels[ix])
    return y
def main():
    o={"status":"START","scope":"family label alignment of exclusive expert-map boundaries; not measured habitat use","reference":"76ec68c2134a75829444c5db0edc9ae9471858f8","nulls":{}}
    save(o)
    try:
        names,R,shape,crs,T=read_ranges(o)
        assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names]);fn,fi=np.unique(family,return_inverse=True);assert len(fn)==20
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        eligible=(R.sum(0)>=5)&(reg!="other")
        edges=v61.make_pairs(R,rc,shape,eligible,reg)
        assert int(eligible.sum())==9798 and len(edges)==2354
        o["status"]="V61_REPLAY";save(o)
        avail={}
        for g in GRAINS:
            avail[g],_,_=v61.availability(R,rc,reg,eligible,edges,fi,g,T)
        assert all(all(np.isfinite(avail[g][[i,j]]).all() for g in GRAINS) for i,j,x,y in edges)
        regs=["North_America","East_Asia","South_America","Africa"]
        edges=[e for e in edges if reg[e[0]] in regs]
        assert len(edges)==2224
        ep=np.array([(i,j) for i,j,x,y in edges],int)
        D,U,c=pair_matrices(edges,len(R));values=direct(D,U,c,fi)
        # Exact replay of V61 geographic means, not a refit.
        Z=np.eye(len(fn))[fi]
        ref=json.loads((Path(__file__).parent/"V61_GEOGRAPHIC_FAMILY_AVAILABILITY_RESULT.json").read_text())["cohorts"]["full_family"]
        mats=[];ws=[];keys=[];replays=[]
        for g in GRAINS:
            geo=[]
            for i,j,x,y in edges:
                un=np.r_[x,y];f=fi[un]
                lw=np.log(avail[g][i,f])-np.log(avail[g][j,f])
                geo.append(v61.weighted_expectation(Z[un],len(x),lw).sum())
            geo=np.array(geo)
            for r in regs:
                q=reg[ep[:,0]]==r;b=v61.ids(rc[ep[q,0]],g)
                w=np.zeros(len(edges));w[q]=v61.weights(b)
                a=w@values;gv=float(w@geo)
                old=ref["grains"][str(g)]["regions"][r]
                assert int(q.sum())==old["pairs"] and len(set(b))==old["blocks"]
                err=float(max(abs(a[0]-old["observed"][0]),abs(a[1]-old["uniform_reference"][0]),abs(gv-old["geographic_reference"][0])))
                assert err<1e-10
                replays.append(err);ws.append(w);keys.append((g,r));mats.append(make_weight_matrices(D,U,c,w))
            # Aggregate mean replay.
            old=ref["grains"][str(g)]["aggregate"]
            w=np.mean(ws[-4:],axis=0);a=w@values
            assert np.max(abs(a[:2]-np.array([old["observed"][0],old["uniform_reference"][0]])))<1e-10
            assert abs(w@geo-old["geographic_reference"][0])<1e-10
        W=np.stack(ws);obs=W@values
        cache=build_cache(mats,len(R))
        assert np.max(abs(eval_cache(cache,fi)-obs))<1e-10
        rng=np.random.default_rng(SEED)
        checks=[]
        for _ in range(3):
            p=rng.permutation(fi);exact=W@direct(D,U,c,p)
            q=np.stack([eval_matrix(a,b,v,p) for a,b,v in mats])
            checks.append(float(max(np.max(abs(exact-q)),np.max(abs(exact-eval_cache(cache,p))))))
        assert max(checks)<1e-10
        o["replay"]={"species":len(R),"families":len(fn),"eligible_cells":int(eligible.sum()),"pairs":len(edges),"maximum_v61_mean_error":max(replays),"maximum_quadratic_check_error":max(checks),"cache_nonzero_upper_entries":len(cache[0]),"strata":[{"grain":g,"region":r,"O_N_E":a.tolist()} for (g,r),a in zip(keys,obs)]}
        o["status"]="GEOGRAPHY";save(o)
        gg,shape_diag=groups_for(R,reg,lat,shape);o["geometry"]=shape_diag
        active=np.unique(U.indices)
        for k,(tag,labels) in enumerate(gg.items()):
            bins=[np.flatnonzero(labels==j) for j in np.unique(labels)]
            mixed=[ix for ix in bins if len(np.unique(fi[ix]))>1]
            movable=np.zeros(len(R),bool)
            for ix in mixed:movable[ix]=True
            fams=len(set(fi[movable]))
            inc=np.asarray(U@movable.astype(float)).ravel()
            by=W@inc
            mob_active=float(movable[active].mean())
            mobile={"bins":len(bins),"mixed_bins":len(mixed),"movable_species":int(movable.sum()),"active_species":len(active),"active_movable_species":int(movable[active].sum()),"active_movable_fraction":mob_active,"families_in_mixed_bins":fams,
                 "regional_incidence":[{"grain":g,"region":r,"fraction":float(x)} for (g,r),x in zip(keys,by)],
                 "grain_incidence":[float(x) for x in by.reshape(2,4).mean(1)]}
            mobility=mob_active>=.5 and min(mobile["grain_incidence"])>=.5 and fams>=3
            rng=np.random.default_rng(SEED+k);sims=[];changed=[]
            o["status"]="PERMUTE_"+tag;save(o)
            for j in range(NREP):
                p=shuffle(fi,mixed,rng)
                assert np.array_equal(np.bincount(p,minlength=len(fn)),np.bincount(fi,minlength=len(fn)))
                if j<3:
                    for ix in mixed:assert np.array_equal(np.sort(p[ix]),np.sort(fi[ix]))
                v=eval_cache(cache,p);assert np.isfinite(v).all()
                sims.append(v);changed.append(int((p!=fi).sum()))
            sim=np.stack(sims);result={"mobility":mobile,"mobility_pass":bool(mobility),"changed_label_quantiles":np.quantile(changed,[0,.25,.5,.75,1]).tolist(),"grains":{}}
            def report(s,ob):
                return {"observed":ob.tolist(),"null_mean":s.mean(0).tolist(),"null_quantiles":np.quantile(s,[.025,.5,.975],axis=0).tolist(),
                        "upper_tail_reference":((1+np.sum(s>=ob-1e-12,axis=0))/(NREP+1)).tolist()}
            for gi,g in enumerate(GRAINS):
                p=slice(gi*4,(gi+1)*4);x=sim[:,p];ob=obs[p]
                agg=report(x.mean(1),ob.mean(0))
                gain=ob[:,2]-x[:,:,2].mean(0)
                loo=(gain.sum()-gain)/3
                agg["regions_above_null_mean"]=int((gain>0).sum())
                agg["minimum_omit_region_excess"]=float(loo.min())
                agg["screen"]=bool(mobility and agg["observed"][2]>agg["null_quantiles"][2][2]+1e-12 and (gain>0).sum()>=3 and loo.min()>0)
                result["grains"][str(g)]={"aggregate":agg,"regions":{r:report(x[:,i],ob[i]) for i,r in enumerate(regs)}}
            result["joint_pass"]=all(v["aggregate"]["screen"] for v in result["grains"].values())
            o["nulls"][tag]=result;save(o)
        o["status"]="COMPLETE";o["primary_pass"]=o["nulls"]["primary_geometry"]["joint_pass"];save(o)
        print("V62_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
