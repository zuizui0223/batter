"""V61 geographically calibrated family availability, exact conditional subset moments."""
import json,math,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS,META,blob

OUT=Path("v61_geographic_family_availability.json")
GRAINS=(5,10)
SEED=20261202
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V61_STAGE="+o["status"],flush=True)

def weighted_expectation(Z,k,logw):
    """Expected coordinate-wise square of exclusive-set centroid difference.
    DP log partition and conditional first/second moments, fixed subset size."""
    Z=np.asarray(Z,float);logw=np.asarray(logw,float)
    n,d=Z.shape
    assert 0<k<n and len(logw)==n and np.isfinite(logw).all()
    if k>n-k:return weighted_expectation(Z,n-k,-logw)
    logw=logw-logw.mean()
    lz=np.full(k+1,-np.inf);lz[0]=0.
    m=np.zeros((k+1,d));q=np.zeros_like(m)
    for i,(z,w) in enumerate(zip(Z,logw),1):
        ix=np.arange(1,min(i,k)+1)
        old=lz[ix];inc=lz[ix-1]+w
        den=np.logaddexp(old,inc)
        p=np.exp(inc-den);p0=np.exp(old-den)
        assert np.allclose(p+p0,1.,atol=1e-12)
        m0=m[ix].copy();m1=m[ix-1].copy()
        q0=q[ix].copy();q1=q[ix-1].copy()
        m[ix]=p0[:,None]*m0+p[:,None]*(m1+z)
        q[ix]=p0[:,None]*q0+p[:,None]*(q1+2*m1*z+z*z)
        lz[ix]=den
    a=n/(k*(n-k));b=Z.sum(0)/(n-k)
    out=a*a*q[k]-2*a*b*m[k]+b*b
    assert np.isfinite(out).all() and out.min()>-1e-8
    return np.maximum(out,0.)

def uniform_expectation(Z,k):
    n=len(Z)
    return n*n/(k*(n-k)*(n-1))*Z.var(0)

def direct_expectation(Z,k,lw):
    vals=[];ls=[]
    for ix in itertools.combinations(range(len(Z)),k):
        a=np.zeros(len(Z),bool);a[list(ix)]=True
        vals.append((Z[a].mean(0)-Z[~a].mean(0))**2)
        ls.append(lw[a].sum())
    w=np.exp(np.array(ls)-max(ls));w/=w.sum()
    return w@np.asarray(vals)

def selftest():
    rng=np.random.default_rng(SEED);err=0.
    for n in (4,5,8):
        z=rng.normal(size=(n,4));z[:,0]=1
        lw=rng.normal(size=n)*4
        for k in range(1,n):
            x=weighted_expectation(z,k,lw)
            y=direct_expectation(z,k,lw)
            err=max(err,float(np.max(abs(x-y))),float(np.max(abs(x-weighted_expectation(z,n-k,-lw)))))
            un=weighted_expectation(z,k,np.zeros(n))
            err=max(err,float(np.max(abs(un-uniform_expectation(z,k)))))
    assert err<1e-10
    return err

def blocks(rc,g):
    return rc//g

def ids(rc,g):
    return np.unique(blocks(rc,g),axis=0,return_inverse=True)[1]

def weights(b):
    _,i,n=np.unique(b,return_inverse=True,return_counts=True)
    w=1/(len(n)*n[i]);assert np.isclose(w.sum(),1)
    return w

def make_pairs(R,rc,shape,eligible,reg):
    # Fixed native 5x5 block and side-sharing offsets.
    grid=np.full(shape,-1,int);grid[tuple(rc.T)]=np.arange(len(rc))
    arr=[]
    for i in np.flatnonzero(eligible):
        r,c=rc[i]
        for rr,cc in ((r+1,c),(r,c+1)):
            if rr>=shape[0] or cc>=shape[1] or rr//5!=r//5 or cc//5!=c//5:continue
            j=grid[rr,cc]
            if j<0 or not eligible[j] or reg[i]!=reg[j]:continue
            x=np.flatnonzero(R[:,i]&~R[:,j]);y=np.flatnonzero(R[:,j]&~R[:,i])
            if len(x)>=2 and len(y)>=2:arr.append((int(i),int(j),x,y))
    return arr

def availability(R,rc,reg,eligible,edges,fi,g,T):
    # Whole evaluation block plus one-cell border excluded from donors.
    F=np.eye(int(fi.max())+1)[fi]
    props=np.stack([R[fi==f].sum(0) for f in range(F.shape[1])],axis=1).astype(float)
    p=props.sum(1)
    props=np.divide(props,p[:,None],out=np.zeros_like(props),where=p[:,None]>0)
    assert np.allclose(props[eligible].sum(1),1)
    out=np.full_like(props,np.nan);unseen=np.zeros_like(props,bool)
    support={}
    b=blocks(rc,g)
    endpoint=np.unique(np.array([(i,j) for i,j,x,y in edges],int).ravel())
    for region in sorted(set(reg[endpoint])):
        ep=endpoint[reg[endpoint]==region];train0=np.flatnonzero(eligible&(reg==region))
        rec={"test_blocks":0,"supported_blocks":0,"unsupported_blocks":0,"donor_counts":[],"distance64_km":[]}
        for br,bc in np.unique(b[ep],axis=0):
            q=ep[(b[ep,0]==br)&(b[ep,1]==bc)]
            donor=rc[train0]
            excluded=(donor[:,0]>=br*g-1)&(donor[:,0]<=(br+1)*g)&(donor[:,1]>=bc*g-1)&(donor[:,1]<=(bc+1)*g)
            tr=train0[~excluded]
            rec["test_blocks"]+=1;rec["donor_counts"].append(len(tr))
            assert not np.intersect1d(q,tr).size and not np.any((b[tr,0]==br)&(b[tr,1]==bc))
            if len(tr)<64:rec["unsupported_blocks"]+=1;continue
            rec["supported_blocks"]+=1
            db=ids(rc[tr],g);w=weights(db)
            prior=w@props[tr]
            assert np.isclose(prior.sum(),1)
            ps=np.zeros((len(q),props.shape[1]))
            for k,i in enumerate(q):
                delta=rc[tr]-rc[i]
                d=(delta[:,0]*abs(T.e))**2+(delta[:,1]*abs(T.a))**2
                # Explicit stable native-ID ties.
                ix=np.lexsort((tr,d))[:64]
                assert len(ix)==64 and d[ix[-1]]>0
                _,inv,n=np.unique(db[ix],return_inverse=True,return_counts=True)
                ww=np.exp(-d[ix]/(2*d[ix[-1]]))/n[inv];ww/=ww.sum()
                ps[k]=ww@props[tr[ix]]
                rec["distance64_km"].append(float(np.sqrt(d[ix[-1]])/1000))
            out[q]=.95*ps+.05*(.99*prior+.01/props.shape[1])
            unseen[q]=prior==0
            assert np.all(out[q]>0) and np.allclose(out[q].sum(1),1)
        for k in ("donor_counts","distance64_km"):
            x=rec.pop(k);rec[k+"_quantiles"]=np.quantile(x,[0,.25,.5,.75,1]).tolist() if x else None
        support[region]=rec
    return out,unseen,support

def domain(z,nf,physical):
    return np.r_[z[:nf].sum(),z[nf:nf+2].sum(),z[-1]] if physical else np.array([z.sum()])

def score_region(V,rc,region,g):
    # V: pair x [O,N,G] x domain
    b=ids(rc,g)
    val=np.concatenate([V,(V[:,0:1,:]-V[:,1:2,:])**2,(V[:,0:1,:]-V[:,2:3,:])**2],axis=1)
    mat=np.stack([val[b==k].mean(0) for k in np.unique(b)])
    mu=mat.mean(0)
    assert np.allclose(weights(b)@val.reshape(len(val),-1),mu.ravel())
    return mu,mat

def receipt(mu):
    O,N,G,mseN,mseG=mu
    gap=O-N;shift=G-N;remain=O-G
    assert np.allclose(gap,shift+remain,atol=1e-10)
    def div(a,b):
        return [float(x/y) if abs(y)>1e-12 else None for x,y in zip(a,b)]
    return {"observed":O.tolist(),"uniform_reference":N.tolist(),"geographic_reference":G.tolist(),
        "O_minus_N":gap.tolist(),"G_minus_N":shift.tolist(),"O_minus_G":remain.tolist(),
        "observed_uniform_ratio":div(O,N),"geographic_uniform_ratio":div(G,N),
        "geographic_share_of_excess":div(shift,gap),
        "MSE_N":mseN.tolist(),"MSE_G":mseG.tolist(),"MSE_gain":(mseN-mseG).tolist(),
        "relative_MSE_gain":div(mseN-mseG,mseN)}

def summarize(V,ep,rc,reg,admitted,g):
    means=[];mats=[];out={}
    for r in admitted:
        q=reg[ep[:,0]]==r
        mu,mat=score_region(V[q],rc[ep[q,0]],r,g)
        out[r]={"pairs":int(q.sum()),"blocks":len(mat),**receipt(mu)}
        means.append(mu);mats.append(mat)
    mean=np.stack(means);mu=mean.mean(0);a=receipt(mu)
    gain=mean[:,3,:]-mean[:,4,:]
    loo=(gain.sum(0)-gain)/(len(mean)-1)
    a["regions_improved"]=(gain>0).sum(0).tolist()
    a["minimum_omit_region_MSE_gain"]=loo.min(0).tolist()
    rng=np.random.default_rng(SEED+g);boot=np.zeros((9999,*mu.shape))
    for mat in mats:
        draw=rng.integers(0,len(mat),size=(9999,len(mat)))
        boot+=mat[draw].mean(1)/len(mats)
    d={"O_minus_N":boot[:,0]-boot[:,1],"G_minus_N":boot[:,2]-boot[:,1],
        "O_minus_G":boot[:,0]-boot[:,2],"MSE_gain":boot[:,3]-boot[:,4]}
    a["conditional_block_bootstrap95"]={k:np.quantile(x,[.025,.975],axis=0).tolist() for k,x in d.items()}
    a["screen"]=bool(mu[0,0]>mu[1,0] and mu[2,0]>mu[1,0] and mu[3,0]>mu[4,0] and (gain[:,0]>0).sum()>=math.ceil(2*len(mean)/3) and loo[:,0].min()>0)
    return {"aggregate":a,"regions":out}

def cohort(R,rc,shape,reg,eligible,family,Z,physical,T,o):
    fi=np.unique(family,return_inverse=True)[1];nf=int(fi.max()+1)
    assert Z.shape[0]==len(R) and Z.shape[1]==nf+(3 if physical else 0)
    edges=make_pairs(R,rc,shape,eligible,reg)
    out={"species":len(R),"families":nf,"eligible_cells":int(eligible.sum()),"candidate_pairs":len(edges),"calibration":{}}
    if not edges:out["status"]="SUPPORT_STOP";return out
    avail={};unseen={}
    for g in GRAINS:
        avail[g],unseen[g],out["calibration"][str(g)]=availability(R,rc,reg,eligible,edges,fi,g,T)
    old=len(edges)
    edges=[(i,j,x,y) for i,j,x,y in edges if all(np.isfinite(avail[g][[i,j]]).all() for g in GRAINS)]
    out["excluded_donor_support_pairs"]=old-len(edges)
    if not edges:out["status"]="SUPPORT_STOP";return out
    ep=np.array([(i,j) for i,j,x,y in edges],int)
    out["support"]={r:{"pairs":int((reg[ep[:,0]]==r).sum()),"blocks":{str(g):len(np.unique(rc[ep[reg[ep[:,0]]==r,0]]//g,axis=0)) for g in GRAINS}} for r in REGIONS}
    admitted=[r for r in REGIONS if out["support"][r]["pairs"]>=100 and min(out["support"][r]["blocks"].values())>=10]
    out["admitted_regions"]=admitted
    if len(admitted)<4:out["status"]="SUPPORT_STOP";return out
    edges=[e for e in edges if reg[e[0]] in admitted]
    ep=np.array([(i,j) for i,j,x,y in edges],int)
    out["scored_pairs"]=len(edges)
    values={g:[] for g in GRAINS};miss={g:[] for g in GRAINS};reverse_error=0.;uniform_error=0.
    for ii,(i,j,x,y) in enumerate(edges):
        u=np.r_[x,y];z=Z[u];k=len(x)
        observed=(Z[x].mean(0)-Z[y].mean(0))**2
        neutral=uniform_expectation(z,k)
        if ii<20:
            uniform_error=max(uniform_error,float(np.max(abs(neutral-weighted_expectation(z,k,np.zeros(len(u)))))))
        for g in GRAINS:
            f=fi[u];lw=np.log(avail[g][i,f])-np.log(avail[g][j,f])
            geographic=weighted_expectation(z,k,lw)
            if ii<20:
                reverse_error=max(reverse_error,float(np.max(abs(geographic-weighted_expectation(z,len(y),-lw)))))
            values[g].append(np.stack([domain(a,nf,physical) for a in (observed,neutral,geographic)]))
            miss[g].append(float(np.mean(unseen[g][i,f]|unseen[g][j,f])))
    assert max(reverse_error,uniform_error)<1e-8
    out["exact_reference_checks"]={"uniform_error":uniform_error,"side_reversal_error":reverse_error}
    out["domain_order"]=["family","wing","log_mass"] if physical else ["family"]
    out["grains"]={}
    for g in GRAINS:
        V=np.stack(values[g])
        assert np.isfinite(V).all()
        result=summarize(V,ep,rc,reg,admitted,g)
        result["union_species_fraction_in_unseen_donor_families"]=float(np.mean([np.mean(np.asarray(miss[g])[reg[ep[:,0]]==r]) for r in admitted]))
        out["grains"][str(g)]=result
    out["status"]="COMPLETE"
    out["family_screen"]=all(a["aggregate"]["screen"] for a in out["grains"].values())
    return out

def main():
    o={"status":"START","scope":"geographically calibrated conditional family allocation; potential range maps, not occupancy or actual altitude","cohorts":{}}
    save(o)
    try:
        o["toy_exact_moment_error"]=selftest()
        names,R,shape,crs,T=read_ranges(o)
        assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names])
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        # Follow V4 boundary convention, excluding "other" from regional analyses.
        total=R.sum(0);o["range_replay"]={"species":len(names),"occupied_cells":int((total>0).sum()),"families":len(set(family))}
        elig=(total>=5)&(reg!="other")
        fi=np.unique(family,return_inverse=True)[1];Z=np.eye(int(fi.max())+1)[fi]
        o["status"]="FULL_FAMILY";save(o)
        o["cohorts"]["full_family"]=cohort(R,rc,shape,reg,elig,family,Z,False,T,o);save(o)
        w=wing(o);keep=np.array([n in w.index for n in names]);assert keep.sum()==264
        nm=np.array(names)[keep];RR=R[keep];f=family[keep];rich=RR.sum(0)
        coverage=np.divide(rich,total,out=np.zeros(len(total),float),where=total>0)
        m=(rich>=5)&(coverage>=.2);assert int(m.sum())==9310
        z=w.loc[nm,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
        z[:,1:]=np.log(z[:,1:]);z=(z-z.mean(0))/z.std(0);z[:,:2]/=np.sqrt(2)
        ff=np.unique(f,return_inverse=True)[1];ZZ=np.c_[np.eye(int(ff.max())+1)[ff],z]
        o["status"]="WING_SENSITIVITY";save(o)
        o["cohorts"]["wing_common"]=cohort(RR,rc,shape,reg,m&(reg!="other"),f,ZZ,True,T,o)
        o["status"]="COMPLETE";o["primary_pass"]=o["cohorts"]["full_family"].get("family_screen",False);save(o)
        print("V61_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
