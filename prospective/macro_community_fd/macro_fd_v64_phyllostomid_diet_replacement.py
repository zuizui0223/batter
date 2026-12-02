"""V64 fixed-edge within-Phyllostomidae dietary replacement, exact subset moments."""
import collections as C,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
from combine_v6b_coverage import acquire,norm,present,COARSE
import macro_fd_v61_geographic_family_availability as v61

OUT=Path("v64_phyllostomid_diet_replacement.json")
GRAINS=(5,10)
FIELDS=list(COARSE)+["det_fruit","det_nect"]
AXES=list(COARSE)+["det_fruit","det_nect","remaining_diet"]
DOMAINS={"coarse":slice(0,3),"resource":slice(3,6)}
SEED=20261202
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V64_STAGE="+o["status"],flush=True)

def reference(z,group,k):
    n=len(z);na=int(np.sum(k));nb=n-na
    assert na>0 and nb>0
    a=n/(na*nb);b=z.sum(0)/nb
    mu=np.zeros(z.shape[1]);var=mu.copy()
    for f in np.unique(group):
        ix=group==f;x=z[ix];m=len(x);h=int(k[ix].sum())
        mu+=h*x.mean(0)
        if m>1:var+=h*(m-h)/(m-1)*x.var(0)
    return (a*mu-b)**2+a*a*var

def direct(z,group,k):
    lists=[]
    for f in np.unique(group):
        ix=np.flatnonzero(group==f);lists.append(list(itertools.combinations(ix,int(k[ix].sum()))))
    values=[]
    for parts in itertools.product(*lists):
        q=np.zeros(len(z),bool);q[list(itertools.chain.from_iterable(parts))]=True
        values.append((z[q].mean(0)-z[~q].mean(0))**2)
    return np.mean(values,axis=0)

def selftest():
    rng=np.random.default_rng(SEED);err=[]
    for n in (4,5,8):
        z=rng.random((n,6))
        g=np.arange(n)%3
        for na in range(1,n):
            k=np.arange(n)<na
            j=reference(z,g,k)
            N=reference(z,np.zeros(n,int),k)
            err.extend([np.max(abs(j-direct(z,g,k))),np.max(abs(j-reference(z,g,~k))),np.max(abs(N-v61.uniform_expectation(z,na))),np.max(abs(N-direct(z,np.zeros(n,int),k)))])
    assert max(err)<1e-10
    return float(max(err))

def diet_map(names,o):
    a,b,_=acquire(o)
    bat=a.order.str.strip().str.casefold().eq("chiroptera")
    z=a.phylacine_binomial.map(norm)
    valid=bat&present(a.phylacine_binomial)&z.isin(names)
    counts=z[valid].value_counts();amb=set(counts[counts!=1].index)
    uni=valid&~z.isin(amb)
    assert int(valid.sum())==1256 and len(amb)==72 and int(uni.sum())==1069
    use=uni.copy();nosplit=uni.copy();src={}
    for f in FIELDS:
        assert f in a and f in b,f
        flag=b[f].str.strip()
        use &= present(a[f])&present(flag)&~flag.str.contains("imput",case=False,regex=False)
        nosplit &= ~flag.str.contains("split from",case=False,regex=False)
        src[f]=dict(C.Counter(flag[uni&present(a[f])]))
    nums=a[FIELDS].apply(pd.to_numeric,errors="coerce")
    use &= np.isfinite(nums).all(1)&nums.ge(0).all(1)&nums.le(100).all(1)&np.isclose(nums[COARSE].sum(1),100,atol=1e-8,rtol=0)&nums[["det_fruit","det_nect"]].sum(1).le(100)
    tab=pd.DataFrame({"name":z[use],"nosplit":nosplit[use]})
    tab=tab.join(nums.loc[use,FIELDS]/100).set_index("name")
    assert not tab.index.duplicated().any()
    tab["remaining_diet"]=1-tab.det_fruit-tab.det_nect
    assert tab.remaining_diet.min()>-1e-10
    o["diet_source_audit"]={"unique_exact":int(uni.sum()),"ambiguous":len(amb),"complete_joint":len(tab),"complete_no_split":int(tab.nosplit.sum()),"source_flag_counts":src}
    return tab

def summarize(x,b):
    # edge x [O,N,J] x 6; identical bootstrap draw across all domains.
    B=np.stack([x[b==k].mean(0) for k in np.unique(b)])
    m=B.mean(0)
    assert np.allclose(v61.weights(b)@x.reshape(len(x),-1),m.ravel())
    rng=np.random.default_rng(SEED+len(B))
    boot=B[rng.integers(0,len(B),size=(9999,len(B)))].mean(1)
    loo=(B.sum(0)-B)/(len(B)-1)
    out={}
    for tag,sl in {**DOMAINS,**{n:slice(i,i+1) for i,n in enumerate(AXES)}}.items():
        mu=m[:,sl].sum(1);bb=boot[:,:,sl].sum(2);ll=loo[:,:,sl].sum(2)
        O,N,J=mu
        d={"O_minus_N":(O-N,bb[:,0]-bb[:,1],ll[:,0]-ll[:,1]),"J_minus_N":(J-N,bb[:,2]-bb[:,1],ll[:,2]-ll[:,1]),"O_minus_J":(O-J,bb[:,0]-bb[:,2],ll[:,0]-ll[:,2])}
        assert abs(d["O_minus_N"][0]-d["J_minus_N"][0]-d["O_minus_J"][0])<1e-12
        out[tag]={"O_N_J":mu.tolist(),"O_over_N":float(O/N) if N>1e-12 else None,
            "genus_share_of_excess":float((J-N)/(O-N)) if abs(O-N)>1e-12 else None,
            "contrasts":{k:{"value":float(v),"conditional_block95":np.quantile(sim,[.025,.975]).tolist(),"omit_one_block_range":[float(om.min()),float(om.max())],
            "screen":bool(v>0 and np.quantile(sim,.025)>0 and om.min()>0)} for k,(v,sim,om) in d.items()}}
    return out

def analyze(edges,rc,reg,phyl,cover,Z,genus):
    kept=[];attr=C.Counter();active=set()
    for i,j,a,b in edges:
        x=a[phyl[a]];y=b[phyl[b]]
        if min(len(x),len(y))<2:attr["all_family_side_lt2"]+=1;continue
        xx=x[cover[x]];yy=y[cover[y]]
        if min(len(xx),len(yy))<2:attr["covered_side_lt2"]+=1;continue
        if len(xx)/len(x)<.8 or len(yy)/len(y)<.8:attr["coverage_lt80"]+=1;continue
        u=np.r_[xx,yy];k=np.arange(len(u))<len(xx);g=genus[u];z=Z[u]
        O=(z[k].mean(0)-z[~k].mean(0))**2
        N=v61.uniform_expectation(z,int(k.sum()))
        J=reference(z,g,k)
        informative=bool(set(g[k])&set(g[~k]))
        if not informative:assert np.allclose(O,J,atol=1e-10)
        active.update(u.tolist());kept.append((i,j,u,np.stack([O,N,J]),informative))
    assert sum(attr.values())+len(kept)==len(edges)
    nactive=len(active);ng=len(set(genus[list(active)])) if active else 0
    def subset(rows,minimum,minblocks,needspecies):
        coords=rc[np.array([x[0] for x in rows],int)]
        blocks={str(g):len(np.unique(coords//g,axis=0)) for g in GRAINS}
        taxa=set(int(v) for x in rows for v in x[2])
        support={"pairs":len(rows),"blocks":blocks,"active_species":len(taxa),"active_genera":len(set(genus[list(taxa)])) if taxa else 0}
        allowed=len(rows)>=minimum and min(blocks.values())>=minblocks and (not needspecies or (len(taxa)>=20 and support["active_genera"]>=5))
        if not allowed:return {"status":"SUPPORT_STOP","support":support}
        values=np.stack([x[3] for x in rows])
        result={str(g):summarize(values,v61.ids(coords,g)) for g in GRAINS}
        return {"status":"COMPLETE","support":support,"grains":result,"total_differentiation_screen":all(result[str(g)][d]["contrasts"]["O_minus_N"]["screen"] for g in GRAINS for d in DOMAINS),
            "within_genus_screen":all(result[str(g)][d]["contrasts"]["O_minus_J"]["screen"] for g in GRAINS for d in DOMAINS)}
    informative=[x for x in kept if x[4]]
    return {"candidate_edges":len(edges),"excluded_reasons":dict(attr),"eligible_edges":len(kept),"active_species":nactive,"active_genera":ng,"genus_informative_edges":len(informative),"main":subset(kept,50,10,True),"informative":subset(informative,20,5,False)}

def main():
    o={"status":"START","scope":"Exploratory mapped dietary replacement within South American Phyllostomidae; no actual prey access or causal mechanism","reference_commit":"d4ff28bd2cf94ca62712aa6bc02ee8c81d6f6820"}
    save(o)
    try:
        o["toy_reference_error"]=selftest()
        names,R,shape,crs,T=read_ranges(o)
        assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names]);fn,fi=np.unique(family,return_inverse=True)
        phyl=family=="phyllostomidae";assert int(phyl.sum())==179
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        elig=(R.sum(0)>=5)&(reg!="other")
        edges=v61.make_pairs(R,rc,shape,elig,reg);assert int(elig.sum())==9798 and len(edges)==2354
        o["status"]="REPLAY";save(o)
        av={}
        for g in GRAINS:av[g],_,_=v61.availability(R,rc,reg,elig,edges,fi,g,T)
        assert all(all(np.isfinite(av[g][[i,j]]).all() for g in GRAINS) for i,j,x,y in edges)
        regs=["North_America","East_Asia","South_America","Africa"]
        edges=[e for e in edges if reg[e[0]] in regs];assert len(edges)==2224
        F=np.eye(len(fn))[fi];ep=np.array([(i,j) for i,j,x,y in edges],int)
        old=json.loads((Path(__file__).parent/"V61_GEOGRAPHIC_FAMILY_AVAILABILITY_RESULT.json").read_text())["cohorts"]["full_family"]
        errs=[]
        for g in GRAINS:
            values=[]
            for i,j,x,y in edges:
                u=np.r_[x,y];z=F[u];lw=np.log(av[g][i,fi[u]])-np.log(av[g][j,fi[u]])
                values.append([(F[x].mean(0)-F[y].mean(0))@ (F[x].mean(0)-F[y].mean(0)),v61.uniform_expectation(z,len(x)).sum(),v61.weighted_expectation(z,len(x),lw).sum()])
            V=np.array(values)
            for r in regs:
                q=reg[ep[:,0]]==r;b=v61.ids(rc[ep[q,0]],g);m=v61.weights(b)@V[q]
                rr=old["grains"][str(g)]["regions"][r]
                assert int(q.sum())==rr["pairs"] and len(set(b))==rr["blocks"]
                errs.append(float(np.max(abs(m-np.array([rr["observed"][0],rr["uniform_reference"][0],rr["geographic_reference"][0]])))))
        assert max(errs)<1e-10
        sa=[e for e in edges if reg[e[0]]=="South_America"];assert len(sa)==747
        o["replay"]={"max_v61_mean_error":max(errs),"admitted_edges":len(edges),"south_america_edges":len(sa),"phyllostomid_maps":int(phyl.sum())}
        o["status"]="DIET_ACQUISITION";save(o)
        tab=diet_map(names,o)
        aligned=tab.reindex(names);Z=aligned[AXES].to_numpy(float)
        cover=np.isfinite(Z).all(1);nosplit=aligned.nosplit.eq(True).to_numpy(bool)&cover
        genus=np.array([n.split("_")[0] for n in names])
        o["phyllostomid_trait_roster"]={"all":int(phyl.sum()),"joint_covered":int((phyl&cover).sum()),"no_split":int((phyl&nosplit).sum()),"covered_genera":len(set(genus[phyl&cover]))}
        o["status"]="ANALYSIS";save(o)
        o["cohorts"]={"primary":analyze(sa,rc,reg,phyl,cover,Z,genus),"no_split":analyze(sa,rc,reg,phyl,nosplit,Z,genus)}
        o["status"]="COMPLETE";save(o)
        print("V64_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise

if __name__=="__main__":main()
