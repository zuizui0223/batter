"""G25 fixed atlas baseline geographical accounting; not actual abundance, field validation or causal decomposition."""
from pathlib import Path
import sys,hashlib,io,json,zipfile,itertools
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import spearmanr

ZIP,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
A_SHA="d6e15c27780b78de8f053429e67ed95115d4d74aa8894fb8d9deb56b2d870d36"
B_SHA="8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213"
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==A_SHA
pins={"H.csv":"a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","species.csv":"be1dbca89036a6d97804355fe274052a72928824","parents.csv":"2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe","summary.json":"e7fccbef9d4437509372a233d0ac8d29c1014668","env.gz":"97d0133b82bccb891dcffe4468f83765b949e7d3"}
with zipfile.ZipFile(ZIP) as z:
    assert z.testzip() is None
    src={}
    for n in [*pins,"b57.zip"]:
        match=[k for k in z.namelist() if Path(k).name==n]
        assert len(match)==1,(n,match)
        src[n]=z.read(match[0])
for n,d in pins.items():
    b=src[n];assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==d,n
assert hashlib.sha256(src["b57.zip"]).hexdigest()==B_SHA
H=pd.read_csv(io.BytesIO(src["H.csv"]));S=pd.read_csv(io.BytesIO(src["species.csv"])).set_index("species")
PM=pd.read_csv(io.BytesIO(src["parents.csv"])).set_index("parent");E=pd.read_csv(io.BytesIO(src["env.gz"]),compression="gzip")
summ=json.loads(src["summary.json"]);env=summ["refEnvironment"]
assert len(S)==25 and S.index.is_unique and len(H)==10563 and not H.duplicated(["parent","species"]).any()
assert H.H.gt(0).all() and H.H.le(1).all()
E["parent"]=E.parent_row.astype(int)*360+E.parent_col.astype(int)
hull=np.array(summ["hull"]);diff=np.roll(hull,-1,axis=0)-hull
v=E[["canopy","profile"]].to_numpy()[:,None,:]-hull[None,:,:]
inside=(diff[None,:,0]*v[:,:,1]-diff[None,:,1]*v[:,:,0]>=-1e-8).all(1)
E=E.loc[inside & E.parent.isin(H.groupby("parent").size().loc[lambda x:x>=2].index)].copy()
assert len(E)==18639 and E.parent.nunique()==491 and not E.duplicated(["row","col"]).any() and set(E.parent)==set(PM.index)
C={"artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","uroderma_bilobatum"}
U={"carollia_perspicillata","rhinophylla_pumilio","sturnira_tildae"}
assert C|U<=set(S.index)
with zipfile.ZipFile(io.BytesIO(src["b57.zip"])) as z:
    assert z.testzip() is None
    k=[n for n in z.namelist() if n.endswith("fine_trait_mapping.csv")];assert len(k)==1
    T=pd.read_csv(io.BytesIO(z.read(k[0])))
T["species"]=T.species.str.strip().str.lower().str.replace(" ","_",regex=False)
assert T.species.is_unique
T=T.set_index("species");D={}
for tag,cols,n in [("physical",["AR","WL_N_m2"],264),("skeletal",["LD3_FL","LD5_FL"],76)]:
    x=T[cols].astype(float);x=x.loc[np.isfinite(x).all(axis=1)&(x>0).all(axis=1)]
    assert len(x)==n,(tag,len(x))
    x=np.log(x);D[tag]=((x-x.mean())/x.std(ddof=0)).reindex(S.index)
x=np.log(S[["PF"]]);D["PF"]=(x-x.mean())/x.std(ddof=0)
rosters={"common18":D["skeletal"].dropna().index.intersection(D["PF"].dropna().index),
         "common10":D["physical"].dropna().index.intersection(D["skeletal"].dropna().index).intersection(D["PF"].dropna().index)}
assert [len(rosters["common18"]),len(rosters["common10"])]==[18,10]
axes={"common18":["skeletal","PF"],"common10":["physical","skeletal","PF"]}
audit={"checks":0,"max":{}}
def eq(name,a,b,tol=1e-9):
    a,b=np.asarray(a),np.asarray(b)
    assert a.shape==b.shape,(name,a.shape,b.shape)
    err=float(np.max(np.abs(a-b),initial=0))
    audit["checks"]+=int(a.size);audit["max"][name]=max(err,audit["max"].get(name,0.))
    assert err<tol,(name,err)
eq("qref",S.q_ref.to_numpy(),expit(S.alpha.to_numpy()))
# Reconstruct fixed model at each fine cell, never extrapolate outside horizontal support.
cells={};inc=0
for parent,e in E.groupby("parent",sort=True):
    hh=H.loc[H.parent==parent].set_index("species");sp=hh.index.to_list();h=hh.H.to_numpy();m=S.loc[sp];pm=PM.loc[parent]
    assert len(sp)==pm.n and len(e)==pm.fine_cells
    a=(e.canopy.to_numpy()-env["canopy"]["mean"])/env["canopy"]["sd"]
    b=(e.profile.to_numpy()-env["profile"]["mean"])/env["profile"]["sd"]
    z=m.alpha.to_numpy()[None,:]+a[:,None]*m[["ARreported_canopy","PFreported_canopy","plant_canopy"]].sum(axis=1).to_numpy()[None,:]+b[:,None]*m[["ARreported_profile","PFreported_profile","plant_profile"]].sum(axis=1).to_numpy()[None,:]
    q=expit(z);eq("source_upper_mass",np.mean(q@h/h.sum()),pm.upper_mass)
    eq("source_mass",q*h+(1-q)*h,np.broadcast_to(h,q.shape))
    inc+=len(e)*len(sp)
    if not C.intersection(sp) or not U.intersection(sp):continue
    cells[int(parent)]={"sp":sp,"h":h,"q":q,"lat":float(pm.lat),"lon":float(pm.lon),"cells":len(e)}
assert inc==412987 and len(cells)==480 and sum(d["cells"] for d in cells.values())==18474
ref2={s:float(np.mean([d["q"][:,d["sp"].index(s)].mean() for d in cells.values() if s in d["sp"]])) for s in S.index if any(s in d["sp"] for d in cells.values())}
def geom(p,q,x):
    q=np.atleast_2d(q)
    eq("weight",p.sum(),1.)
    m=q@p
    xc=x-p@x
    V=float(p@np.sum(xc*xc,axis=1))
    assert V>1e-12 and np.all((m>0)&(m<1))
    cc=((q-m[:,None])*p)@xc
    f=np.sum(cc*cc,axis=1)/(m*(1-m)*V)
    hi=(q*p)@x/m[:,None];lo=((1-q)*p)@x/(1-m)[:,None]
    eq("centroid",f,m*(1-m)*np.sum((hi-lo)**2,axis=1)/V)
    sq=((q-m[:,None])**2)@p
    R=sq/(m*(1-m))
    G=np.divide(np.sum(cc*cc,axis=1),sq*V,out=np.zeros_like(sq),where=sq>1e-15)
    eq("RG",f,R*G)
    assert np.isfinite(f).all() and (f>=-1e-10).all() and (f<=1+1e-9).all()
    return f
rows=[]
for parent,c in cells.items():
    for roster,TAXA in rosters.items():
        k=np.array([s in TAXA for s in c["sp"]]);ss=[s for s,a in zip(c["sp"],k) if a];assert len(ss)>=3
        h=c["h"][k];w=h/h.sum();u=np.ones(len(h))/len(h);q=c["q"][:,k]
        for refname,q0 in [("archived",S.loc[ss,"q_ref"].to_numpy()),("occupied_parent_mean",np.array([ref2[s] for s in ss]))]:
            for ax in axes[roster]:
                x=D[ax].loc[ss].to_numpy()
                fa=geom(u,q0,x)[0];fb=geom(w,q0,x)[0];fc=geom(u,q,x);fd=geom(w,q,x)
                A=float(fa);B=float(fb);C0=float(fc.mean());D0=float(fd.mean())
                W=(B-A+D0-C0)/2;Q=(C0-A+D0-B)/2
                eq("parent_shapley",D0,A+W+Q)
                eq("fine_shapley",fd,fa+(fb-fa+fd-fc)/2+(fc-fa+fd-fb)/2)
                rows.append({"parent":parent,"lat":c["lat"],"lon":c["lon"],"cells":c["cells"],"roster_domain":roster,"ref":refname,"axis":ax,"n":len(ss),"roster":";".join(sorted(ss)),"A":A,"B":B,"C":C0,"D":D0,"W":W,"Q":Q})
df=pd.DataFrame(rows)
assert len(df)==480*10
for ax,target in [("skeletal",.0752961917633),("PF",.0919840386341)]:
    g=df[(df.roster_domain=="common18")&(df.ref=="archived")&(df.axis==ax)]
    eq("baseline_"+ax,g.D.mean(),target,tol=2e-9)
def norm(w):return w/w.sum()
def wmean(x,w):return float(np.dot(x,norm(w)))
def wcov(x,y,w):
    w=norm(w);return float(np.dot(w,(x-w@x)*(y-w@y)))
def rank(x,y):
    r=spearmanr(x,y).statistic
    return float(r) if np.isfinite(r) else None
def top(x,n,ids):
    return set(ids[np.lexsort((ids,-x))[:n]])
def centered(g,col,weights,key):
    a=g[col].to_numpy(float).copy();v=a.copy()
    for _,indices in g.groupby(key,sort=False).indices.items():
        v[indices]-=wmean(a[indices],weights[indices])
    return v
def summary(g,w):
    g=g.reset_index(drop=True)
    D=g.D.to_numpy();A=g.A.to_numpy();W=g.W.to_numpy();Q=g.Q.to_numpy()
    w=norm(np.asarray(w,float));V=wcov(D,D,w);assert V>0
    cov={k:wcov(x,D,w) for k,x in [("A",A),("W",W),("Q",Q)]}
    eq("cov_sum",sum(cov.values()),V)
    res={"n":len(g),"fine_cells":int(g.cells.sum()),"rosters":int(g.roster.nunique()),"size_range":[int(g.n.min()),int(g.n.max())],
        "mean":{k:wmean(g[k].to_numpy(),w) for k in ["A","B","C","D","W","Q"]},"sd_D":float(np.sqrt(V)),
        "abs_mean_W":wmean(abs(W),w),"abs_mean_Q":wmean(abs(Q),w),
        "covariance_shares":{k:v/V for k,v in cov.items()}}
    size_res=centered(g,"A",w,"n");size_mean=A-size_res
    eq("size_accounting",A,size_mean+size_res)
    res["roster_size_component"]={"size_mean_share":wcov(size_mean,D,w)/V,"identity_within_size_share":wcov(size_res,D,w)/V}
    eq("size_cov",sum(res["roster_size_component"].values()),res["covariance_shares"]["A"])
    ids=g.parent.to_numpy();n=max(1,len(g)//4)
    res["map_agreement"]={k:{"spearman":rank(g[k].to_numpy(),D),"top_overlap":len(top(g[k].to_numpy(),n,ids)&top(D,n,ids)),"top_n":n,
         "weighted_RMSE":float(np.sqrt(wmean((g[k].to_numpy()-D)**2,w)))} for k in ["A","B","C"]}
    keep=g.roster.map(g.roster.value_counts()).to_numpy()>=5
    sub=g[keep].reset_index(drop=True);ww=norm(w[keep])
    if len(sub)>0:
        dd=centered(sub,"D",ww,"roster");aa=centered(sub,"A",ww,"roster");vw=centered(sub,"W",ww,"roster");vq=centered(sub,"Q",ww,"roster")
        eq("within_roster",dd,aa+vw+vq);eq("within_A_constant",aa,np.zeros(len(aa)))
        vv=wcov(dd,dd,ww)
        vv0=wcov(sub.D.to_numpy(),sub.D.to_numpy(),ww)
        if vv>1e-15:
            vals={k:wcov(x,dd,ww)/vv for k,x in [("A",aa),("W",vw),("Q",vq)]};eq("within_cov",sum(vals.values()),1.)
        else: vals=None
        res["within_roster"]={"parents":len(sub),"rosters":int(sub.roster.nunique()),"within_variance_fraction":vv/vv0 if vv0 else None,"shares":vals}
    return res
def pair_diag(g):
    ids=g.parent.to_numpy();rc=np.column_stack([ids//360,ids%360]);i,j=np.triu_indices(len(g),k=1)
    delta=g[["A","W","Q","D"]].to_numpy()[j]-g[["A","W","Q","D"]].to_numpy()[i]
    eq("pair_shapley",delta[:,:3].sum(1),delta[:,3])
    adj=(np.abs(rc[j]-rc[i]).sum(1)==1)
    same=(g.roster.to_numpy()[i]==g.roster.to_numpy()[j])
    out={}
    for key,mask in [("all",np.ones(len(i),bool)),("adjacent",adj),("all_same",same),("all_different",~same),("adjacent_same",adj&same),("adjacent_different",adj&~same)]:
        z=abs(delta[mask])
        if len(z)==0:out[key]={"n":0};continue
        a=z.mean(0);tot=a[:3].sum()
        out[key]={"n":len(z),"abs_D":float(a[3]),"abs_components":dict(zip(["A","W","Q"],a[:3].tolist())),"magnitude_shares":dict(zip(["A","W","Q"],(a[:3]/tot).tolist())) if tot else None}
    return out
result={"source":{"parents":491,"fine_cells":18639,"species":25,"incidences":inc,"primary_parents":480,"primary_fine_cells":18474,"archive_sha256":A_SHA,"pins":pins,"trait_rosters":{k:list(v) for k,v in rosters.items()}},"arms":{}}
for (roster,refname,axis),g in df.groupby(["roster_domain","ref","axis"],sort=True):
    g=g.sort_values("parent").reset_index(drop=True)
    g["block"]=(np.floor(g.lat/5).astype(int).astype(str)+"|"+np.floor(g.lon/5).astype(int).astype(str))
    ones=np.ones(len(g));block=1/g.groupby("block").block.transform("size").to_numpy(float)
    arms={"parent_equal":summary(g,ones),"block_equal":summary(g,block),"fine_weight":summary(g,g.cells.to_numpy(float))}
    if refname=="archived":
        arms["pairs"]=pair_diag(g)
        dd=[]
        for b in g.block.unique():
            sub=g[g.block!=b].reset_index(drop=True);ss=summary(sub,np.ones(len(sub)))
            dd.append({"block":b,"shares":ss["covariance_shares"]})
        arms["block_deletions"]=dd
        arms["block_delete_ranges"]={k:[min(r["shares"][k] for r in dd),max(r["shares"][k] for r in dd)] for k in ["A","W","Q"]}
    arms["blocks"]=int(g.block.nunique())
    result["arms"]["|".join([roster,refname,axis])]=arms
df.to_csv(OUT/"parent_geometry.csv",index=False)
result["audit"]=audit
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("G25_SOURCE="+json.dumps({"source":result["source"],"audit":audit,"result_sha256":hashlib.sha256((OUT/"result.json").read_bytes()).hexdigest(),"ledger_sha256":hashlib.sha256((OUT/"parent_geometry.csv").read_bytes()).hexdigest()},separators=(",",":"),allow_nan=False),flush=True)
for k,v in result["arms"].items():
    print("G25_ARM="+json.dumps({"id":k,**{a:b for a,b in v.items() if a!="block_deletions"}},separators=(",",":"),allow_nan=False),flush=True)
