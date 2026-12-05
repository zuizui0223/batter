"""MD-SDM1: fit actual multi-stratum counts, integrate over absolute height and measured PAVD."""
from pathlib import Path
import io,sys,json,hashlib,zipfile,math
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.special import logsumexp,softmax
from scipy.optimize import minimize
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
OUT=Path(sys.argv[4]);OUT.mkdir(exist_ok=True,parents=True)
profilezip,atlaszip,sitefile=map(Path,sys.argv[1:4])
base=HERE.parent/"all_pair_layer_transfer"
wdir=base/"wing_convergence"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def gitsha(p):
    b=p.read_bytes();return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def pin(p,h):assert gitsha(p)==h,(str(p),gitsha(p),h);return p
I=json.loads(pin(wdir/"JDF29_INPUT_20261205.json","5de1ad8d9c84116a60469168f30d7e85d203c71d").read_text())
F=json.loads(pin(wdir/"JDF29_RESULT_20261205.json","b55265000636c27c0385b86e3c3805ff57fc660c").read_text())
names=F["full"]["species"];ns=len(names);assert ns==29 and names==sorted(names)
idx={s:i for i,s in enumerate(names)}
traits=np.array([F["full"]["scaled"][s] for s in names])
vouchers={r["species"]:int(r["vouchers"]) for r in I["traits"]}
L=np.array(F["full"]["L"])
K=np.array([[I["K_triangle"][max(i,j)][min(i,j)] for j in range(ns)] for i in range(ns)])
assert np.max(abs(L@L.T-K))<1e-10
assert sha(profilezip)=="c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3"
assert sha(atlaszip)=="78896221559adf436113d6ccf9484eaf1e19e4b9c44ffb6b0b46b2ae052b92e4"
def member(z,name):
    a=[n for n in z.namelist() if Path(n).name==name];assert len(a)==1
    return z.read(a[0])
with zipfile.ZipFile(profilezip) as z:
    assert z.testzip() is None
    b=member(z,"gedi_absolute_profiles.npz")
    assert hashlib.sha256(b).hexdigest()=="1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"
    with np.load(io.BytesIO(b),allow_pickle=False) as a:E={k:a[k] for k in a.files}
assert len(E["row"])==167361 and int(E["epsg"])==6933
assert np.array_equal(E["height_edges_m"],np.arange(17)*5)
assert E["complete"].all() and E["valid"].all() and (E["count"]>=10).all()
assert np.isfinite(E["mean_PAVD"]).all() and (E["mean_PAVD"]>=0).all()
keys=list(zip(E["row"].astype(int),E["col"].astype(int)));assert len(set(keys))==len(keys)
gidx={k:i for i,k in enumerate(keys)}
site=pd.read_csv(pin(sitefile,"d902450a2400135b86a0cfcc205a988a2d09b7b5")).set_index("forest")
site0=pd.DataFrame(I["sites"]).set_index("forest")
site_names=["Amana","Madre_Selva","Mocoa","Paranapiacaba","SaltoMorato","BDFFP"]
def plant(p):
    v=np.log1p(np.asarray(p)/.1);return v-v.mean(axis=-1,keepdims=True)
env={}
for f in site_names:
    s=site.loc[f];i=gidx[int(s.row),int(s.col)]
    a=E["mean_PAVD"][i]
    profile=(a[3:5].mean()-a[:2].mean())/(a[3:5].mean()+a[:2].mean())
    assert abs(profile-s.profile)<1e-6,(f,profile,s.profile)
    env[f]={"pavd":a[:7].astype(float),"canopy":float(site0.loc[f,"canopy"]),"row":int(s.row),"col":int(s.col),"lat":float(s.lat),"lon":float(s.lon)}
rows=pd.read_csv(pin(base/"field_inventory.csv","e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d"))
south=pd.read_csv(pin(HERE.parent/"plant_wing_height/southern_tables.csv","2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"))
salto=pd.read_csv(pin(HERE.parent/"plant_wing_height/resource_reversal/salto_captures.csv","a95e516c7bb4d636f90badce91aab150e71ffb05"))
silva=pd.read_csv(pin(wdir/"silva2020_table1.csv","1cba7712b62498f22224387cc2a187feda1263c4"))
assert tuple(south.query("forest=='Paranapiacaba'")[["low","middle","high"]].sum())==(64,30,23)
assert tuple(salto[["low","middle","high"]].sum())==(473,437,290)
norm=lambda s:"_".join(str(s).strip().lower().split())
def records(cut=5,vcut=1,cap=25,silvacap=18,omit_salto=False):
    R=[]
    def add(f,c,s,counts,eff,bands,unknown=False):
        if s not in idx or vouchers[s]<vcut:return
        counts=np.array(counts,float)
        assert np.isfinite(counts).all() and (counts>=0).all() and np.all(counts==counts.astype(int))
        if counts.sum()<cut:return
        assert len(eff)==len(counts)==len(bands) and min(eff)>0
        R.append(dict(forest=f,condition=c,species=s,counts=counts.tolist(),effort=list(eff),bands=[list(x) for x in bands],unknown_effort=unknown))
    for f,bands in {"Amana":[(0,3),(17,35)],"Madre_Selva":[(.5,2.5),(12,20)],"Mocoa":[(0,3),(10,20)]}.items():
        for r in rows[(rows.method=="capture")&(rows.forest==f)].itertuples():
            if r.species not in idx or norm(r.source_species)!=norm(r.species):continue
            if not np.isfinite([r.low,r.high]).all():continue
            assert r.low+r.high==r.records
            add(f,r.condition,r.species,[r.low,r.high],[1.,float(r.effort_ratio)],bands)
    for r in south.query("forest=='Paranapiacaba'").itertuples():
        add("Paranapiacaba","pooled",r.species,[r.low,r.middle,r.high],[1.,1.,1.],[(0,3),(4,7),(8,12)])
    if not omit_salto:
        assert salto.effort_m2h_per_layer.eq(52020).all()
        for r in salto.itertuples():
            add("SaltoMorato","pooled",r.species,[r.low,r.middle,r.high],[1.,1.,1.],[(0,3),(4,8),(8,cap)])
    for r in silva.to_dict("records"):
        cc=[[r[f"{p}_{k}"] for k in ["u","lm","um","sc"]] for p in ["cf","f"]]
        if any(sum(v)!=r[p+"_total"] for p,v in zip(["cf","f"],cc)):continue
        for p,v in zip(["cf","f"],cc):
            add("BDFFP",p,r["species"],v,[1.,1.,1.,1.],[(0,3),(3,9),(9,15),(15,silvacap)],True)
    # Context needs at least two taxa; if all other contexts stop, retain explicit list.
    d=defaultdict(list)
    for r in R:d[(r["forest"],r["condition"])].append(r)
    keep=[r for r in R if len(d[(r["forest"],r["condition"])])>=2]
    assert len({(r["forest"],r["condition"],r["species"]) for r in keep})==len(keep)
    return keep
models=["Z","K","W","D","J"]
GN,GW=leggauss(3)
def quadrature(a,b,nodes=GN,weights=GW):
    zz=[];ww=[];jj=[]
    for j in range(7):
        lo=max(a,5*j);hi=min(b,5*(j+1))
        if hi<=lo:continue
        zz.extend((hi+lo)/2+(hi-lo)/2*nodes)
        ww.extend((hi-lo)/2*weights/(b-a));jj.extend([j]*len(nodes))
    assert abs(sum(ww)-1)<1e-12
    return np.array(zz),np.array(ww),np.array(jj,int)
def features(model,s,z,p,canopy):
    z,p=np.broadcast_arrays(z,p)
    t=(z-17.5)/10.;h=t*t
    if model=="Z":return np.empty(z.shape+(0,))
    # Common smooth height and correlated species deviation (fixed 20-tree Cholesky).
    a=[t[...,None],h[...,None],t[...,None]*L[s],h[...,None]*L[s]]
    fl,pf,ar,d3,d5=traits[s]
    if model in ["W","D","J"]:
        v=np.array([fl,pf,ar] if model=="W" else [fl,pf,d3,d5])
        a += [t[...,None]*v,h[...,None]*v]
    if model=="J":
        a += [p[...,None],(p*t)[...,None],p[...,None]*np.array([pf,d3,d5]),
              (t*(canopy-25.)/10.)[...,None]]
    return np.concatenate(a,axis=-1)
audit={"gradient_max_error":0.,"fit_gradient_max":0.,"fit_count":0,"allocation_error":0.,"horizontal_replay":0.,"fd_identity":0.,"fd_pairwise":0.,"quadrature_replay":0.,"nc_replay":0.,"silva_margin_error":0.}
def prep(R,m):
    # All observation nodes and stratum-to-panel index, plus group offsets only for Silva.
    D=features(m,0,np.array([0.]),np.array([0.]),25.).shape[-1]
    G=sorted({(r["forest"],r["condition"]) for r in R if r["unknown_effort"]})
    offsets={g:D+3*j for j,g in enumerate(G)}
    X=[];o=[];lev=[];panel=[];y=[];pl=[];rowweight=[]
    fs=defaultdict(set);cs=defaultdict(int)
    for r in R:fs[r["forest"]].add(r["condition"]);cs[(r["forest"],r["condition"])]+=1
    for i,r in enumerate(R):
        s=idx[r["species"]];f=r["forest"];c=r["condition"]
        env_=env[f];p=plant(env_["pavd"])
        rowweight.append(1/len(fs)/len(fs[f])/cs[(f,c)])
        for k,((lo,hi),eff,count) in enumerate(zip(r["bands"],r["effort"],r["counts"])):
            z,w,j=quadrature(lo,hi)
            a=features(m,s,z,p[j],env_["canopy"])
            aa=np.zeros((len(z),D+3*len(G)));aa[:,:D]=a
            if r["unknown_effort"] and k>0:aa[:,offsets[(f,c)]+k-1]=1
            X.extend(aa);o.extend(np.log(w*eff));lev.extend([len(y)]*len(z))
            y.append(count/sum(r["counts"]));pl.append(i)
    X=np.array(X);o=np.array(o);lev=np.array(lev,int);pl=np.array(pl,int);y=np.array(y);rw=np.array(rowweight)
    assert abs(rw.sum()-1)<1e-10
    # vectorized segment sums; each node has one stratum and one panel
    npan=len(R);nlev=len(y);nodepan=pl[lev];weights=rw[pl];pen=np.r_[np.full(D,.05),np.full(3*len(G),.001)]
    def calc(b):
        v=X@b+o
        mx=np.full(nlev,-np.inf);np.maximum.at(mx,lev,v)
        ex=np.exp(v-mx[lev]);summ=np.bincount(lev,weights=ex,minlength=nlev)
        ls=mx+np.log(summ)
        px=np.full(npan,-np.inf);np.maximum.at(px,pl,ls)
        den=np.bincount(pl,weights=np.exp(ls-px[pl]),minlength=npan)
        logp=ls-px[pl]-np.log(den[pl]);prob=np.exp(logp)
        val=-np.dot(weights*y,logp)+.5*np.dot(pen*b,b)
        grad=X.T@((weights*(prob-y))[lev]*ex/summ[lev])+pen*b
        return float(val),grad
    return D,pen,calc
def estimate(R,m,check=False):
    D,pen,calc=prep(R,m)
    if not len(pen):return np.zeros(0)
    if check:
        x=np.linspace(-.1,.1,len(pen))
        _,g=calc(x)
        for j in np.linspace(0,len(x)-1,min(len(x),16),dtype=int):
            xx=x.copy();xx[j]+=1e-5;yy=x.copy();yy[j]-=1e-5
            audit["gradient_max_error"]=max(audit["gradient_max_error"],abs((calc(xx)[0]-calc(yy)[0])/2e-5-g[j]))
    r=minimize(calc,np.zeros(len(pen)),method="L-BFGS-B",jac=True,options={"ftol":1e-12,"gtol":1e-8,"maxiter":700,"maxls":40})
    e=float(np.max(abs(r.jac)));audit["fit_gradient_max"]=max(audit["fit_gradient_max"],e);audit["fit_count"]+=1
    assert r.success and e<2e-5,(m,str(r.message),e,len(R))
    return r.x[:D]
def rates(r,m,b):
    f=r["forest"];s=idx[r["species"]];e=env[f];p=plant(e["pavd"])
    a=[]
    for (lo,hi),ef in zip(r["bands"],r["effort"]):
        z,w,j=quadrature(lo,hi)
        a.append(logsumexp(features(m,s,z,p[j],e["canopy"])@b+np.log(w))+np.log(ef))
    return np.array(a)
def score(rows,m,betas,tag,split):
    out=[]
    groups=defaultdict(list)
    for r in rows:groups[(r["forest"],r["condition"])].append(r)
    for (f,c),rs in groups.items():
        rr=np.array([rates(r,m,betas[r["species"]]) for r in rs])
        obs=np.array([np.array(r["counts"])/sum(r["counts"]) for r in rs])
        conditional=rs[0]["unknown_effort"]
        if conditional:
            # Held observation totals inform only a common layer offset; explicitly conditional score.
            target=obs.mean(0);active=target>0
            # If an entire stratum has zero records, condition on zero margin.
            u=rr[:,active];t=target[active]
            def obj(d):
                v=u+np.r_[0.,d];pr=softmax(v,axis=1)
                return float(np.mean(logsumexp(v,axis=1))-np.dot(t,np.r_[0.,d])),pr.mean(0)[1:]-t[1:]
            if active.sum()>1:
                opt=minimize(obj,np.zeros(active.sum()-1),jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":400})
                dd=np.r_[0.,opt.x]
            else:dd=np.zeros(1)
            pr=np.zeros_like(rr);pr[:,active]=softmax(u+dd,axis=1)
            e=float(abs(pr.mean(0)-target).max());assert e<1e-6
            audit["silva_margin_error"]=max(audit["silva_margin_error"],e)
        else:pr=softmax(rr,axis=1)
        for r,y,p in zip(rs,obs,pr):
            ce=float(-np.sum(y[y>0]*np.log(np.maximum(p[y>0],1e-300))))
            out.append(dict(scenario=tag,split=split,model=m,forest=f,condition=c,species=r["species"],layers=len(y),
                            conditional_effort=conditional,counts=r["counts"],observed=y.tolist(),predicted=p.tolist(),ce=ce,
                            tv=float(.5*abs(y-p).sum())))
    return out
scenarios={"primary":{},"count10":{"cut":10},"voucher2":{"vcut":2},"salto15":{"cap":15},"salto35":{"cap":35},
           "omit_salto":{"omit_salto":True},"silva20":{"silvacap":20}}
pred=[];support={}
for tag,kw in scenarios.items():
    R=records(**kw);fs=sorted({r["forest"] for r in R})
    support[tag]={"forests":fs,"species":sorted({r["species"] for r in R}),"rows":len(R),"records":int(sum(sum(r["counts"]) for r in R)),
                  "by_forest":{f:{"species":len({r["species"] for r in R if r["forest"]==f}),"rows":sum(r["forest"]==f for r in R),"layers":sorted({len(r["counts"]) for r in R if r["forest"]==f})} for f in fs}}
    if tag=="primary":
        pd.DataFrame(R).to_csv(OUT/"training_observations.csv",index=False)
        primary=R
    if len(fs)<3:continue
    for f in fs:
        train=[r for r in R if r["forest"]!=f];test=[r for r in R if r["forest"]==f]
        for m in models:
            b=estimate(train,m,check=(tag=="primary" and f==fs[0]))
            pred.extend(score(test,m,{r["species"]:b for r in test},tag,"forest"))
            if tag=="primary":
                genera=sorted({r["species"].split("_")[0] for r in test});bb={}
                for g in genera:
                    tr=[r for r in train if r["species"].split("_")[0]!=g]
                    if len({r["forest"] for r in tr})<2:continue
                    b=estimate(tr,m)
                    bb.update({r["species"]:b for r in test if r["species"].split("_")[0]==g})
                # score all model-common support, explicit species-level cold holdout.
                pred.extend(score([r for r in test if r["species"] in bb],m,bb,tag,"forest_genus"))
    print("FIT_DONE",tag,support[tag]["rows"],flush=True)
df=pd.DataFrame(pred);df.to_csv(OUT/"held_predictions.csv",index=False)
# equal conditions then forests, never combine Silva conditional and effort-known scores.
summary={}
for (tag,split,conditional),g in df.groupby(["scenario","split","conditional_effort"]):
    per=g.groupby(["model","forest","condition"])[["ce","tv"]].mean().groupby(["model","forest"]).mean()
    allf=per.groupby("model").mean()
    c={m:{"ce":float(allf.loc[m,"ce"]),"tv":float(allf.loc[m,"tv"]),
          "by_forest":{f:float(per.loc[m,f]["ce"]) for f in per.loc[m].index}} for m in models}
    summary[f"{tag}|{split}|{conditional}"]=c
print("MD_SDM_FIT "+json.dumps({"support":support,"summary":summary,"audit":audit},allow_nan=False),flush=True)
# Full primary model coefficients for actual multidimensional cube, not selected after validation.
coef={m:estimate(primary,m,check=True) for m in models}
with zipfile.ZipFile(atlaszip) as z:
    assert z.testzip() is None
    cells=pd.read_csv(io.BytesIO(member(z,"cells.csv.gz")),compression="gzip")
    with np.load(io.BytesIO(member(z,"allocations_0.5.npz")),allow_pickle=False) as a:
        U=a["horizontal"];assert a["names"].tolist()==names and np.array_equal(a["row"],cells.row) and np.array_equal(a["col"],cells.col)
assert len(cells)==17007 and not cells.duplicated(["row","col"]).any()
assert cells[["parent_row","parent_col"]].drop_duplicates().shape[0]==481
ii=np.array([gidx[int(r),int(c)] for r,c in zip(cells.row,cells.col)])
pavd=E["mean_PAVD"][ii,:7].astype(float)
# Reconcile prior absolute-band contrast to original native profile.
pr=(pavd[:,3:5].mean(1)-pavd[:,:2].mean(1))/(pavd[:,3:5].mean(1)+pavd[:,:2].mean(1))
assert np.max(abs(pr-cells.profile.values))<1e-6
with Dataset(pin(base/"bat_layer_sdm.nc","c12bda019154a175907be581927563987136111b")) as nc:
    a=nc["species"][:].tolist();a=[str(s) for s in a]
    H=np.ma.filled(nc["horizontal_suitability"][:],np.nan)[[a.index(s) for s in names]][:,cells.parent_row.values,cells.parent_col.values].T.astype(float)
valid=np.isfinite(H)&(H>0);assert (valid.sum(1)>=5).all()
assert np.max(abs(np.where(valid,H,0)/np.where(valid,H,0).sum(1,keepdims=True)-U))<1e-10
audit["horizontal_replay"]=float(np.max(abs(np.where(valid,H,0)/np.where(valid,H,0).sum(1,keepdims=True)-U)))
H=np.where(valid,H,np.nan);n=len(cells);mid=np.arange(7)*5+2.5
p=plant(pavd)
def curve(m,b,nodes=GN,weights=GW,subset=None):
    if subset is None:subset=np.arange(n)
    v=np.empty((len(subset),ns,7))
    for j in range(7):
        z=mid[j]+2.5*nodes
        for s in range(ns):
            # Broadcast measured local band foliage to all quadrature nodes.
            X=features(m,s,z[None,:],p[subset,j,None],cells.canopy.values[subset,None])
            v[:,s,j]=logsumexp(X@b+np.log(weights/2),axis=1)
    return softmax(v,axis=-1)
qs={};fds={};mean_h={};ent={};summap={}
for m,b in coef.items():
    q=curve(m,b)
    audit["allocation_error"]=max(audit["allocation_error"],float(abs(q.sum(2)-1).max()))
    # Independent 15-node quadrature on fixed subset, quantify numerical approximation (not fit uncertainty).
    sub=np.linspace(0,n-1,25,dtype=int);z,wt=leggauss(15);qc=curve(m,b,z,wt,sub)
    audit["quadrature_replay"]=max(audit["quadrature_replay"],float(abs(q[sub]-qc).max()))
    Q=U[:,:,None]*q;wt=Q.sum(1);assert (wt>0).all()
    fd={}
    for d,X in {"skeletal":traits[:,3:5],"acoustic":traits[:,1:2]}.items():
        mu=U@X;V=(U*np.sum((X[None,:,:]-mu[:,None,:])**2,axis=2)).sum(1)
        assert min(V)>0
        W=Q/wt[:,None,:]
        means=np.einsum("nsz,sd->nzd",W,X)
        within=np.einsum("nsz,nsz->nz",W,np.sum((X[None,:,None,:]-means[:,None,:,:])**2,axis=3))
        between=np.sum(wt*np.sum((means-mu[:,None,:])**2,axis=2),axis=1)
        audit["fd_identity"]=max(audit["fd_identity"],float(abs(V-(wt*within).sum(1)-between).max()))
        Fd=between/V
        # Pairwise squared Euclidean Rao identity for independent check on fixed cells.
        DD=((X[:,None,:]-X[None,:,:])**2).sum(2)
        for i in sub:
            gamma=U[i]@DD@U[i]
            alpha=np.array([W[i,:,j]@DD@W[i,:,j] for j in range(7)])
            audit["fd_pairwise"]=max(audit["fd_pairwise"],abs(Fd[i]-(1-wt[i]@alpha/gamma)))
        fd[d]={"between":Fd,"within":within,"means":means}
    qs[m]=q;fds[m]=fd
    mean_h[m]=np.sum(q*mid,axis=2);ent[m]=-np.sum(q*np.log(np.maximum(q,1e-300)),axis=2)/np.log(7)
    summap[m]={"median_layer_share":np.median(wt,axis=0).tolist(),"mean_height_m_quantiles":np.quantile(mean_h[m][valid],[0,.1,.5,.9,1]).tolist(),
               "median_between_fd_pct":{k:100*float(np.median(v["between"])) for k,v in fd.items()}}
    print("MAP_DONE",m,flush=True)
# Environmental extrapolation flag by absolute height band, plus canopy and unobserved taxa.
trforests=sorted({r["forest"] for r in primary});training_taxa={r["species"] for r in primary}
pa=np.array([env[f]["pavd"] for f in trforests]);ca=np.array([env[f]["canopy"] for f in trforests])
flag=(pavd<pa.min(0)[None,:])|(pavd>pa.max(0)[None,:])|(cells.canopy.values[:,None]<ca.min())|(cells.canopy.values[:,None]>ca.max())
ncpath=OUT/"multidimensional_sdm.nc"
with Dataset(ncpath,"w",format="NETCDF4") as nc:
    nc.setncattr("title","MD-SDM1 exploratory relative capture-allocation atlas, not true occupancy")
    nc.setncattr("horizontal_support","Inherited coarse PHYLACINE/climate score; native 12-km PAVD locations are not independently calibrated occupancy")
    nc.setncattr("vertical_support","Conditional 0-35m absolute 5m bands; unknown detection, uniform effort within reported net ranges, 2019-23 mean PAVD, historical captures")
    nc.createDimension("cell",n);nc.createDimension("species",ns);nc.createDimension("height",7);nc.createDimension("model",len(models));nc.createDimension("bounds",2)
    nc.createVariable("species",str,("species",))[:]=np.array(names,object)
    nc.createVariable("model",str,("model",))[:]=np.array(models,object)
    for k in ["row","col","parent_row","parent_col"]:
        nc.createVariable(k,"i4",("cell",))[:]=cells[k].values
    for k in ["lat","lon","x","y","canopy","profile"]:
        nc.createVariable(k,"f8",("cell",))[:]=cells[k].values
    nc.createVariable("height_m","f8",("height",))[:]=mid
    nc.createVariable("height_bounds_m","f8",("height","bounds"))[:]=np.c_[mid-2.5,mid+2.5]
    nc.createVariable("PAVD","f4",("cell","height"),zlib=True)[:]=pavd
    nc.createVariable("environment_extrapolation","i1",("cell","height"),zlib=True)[:]=flag
    nc.createVariable("training_taxon","i1",("species",))[:]=[s in training_taxa for s in names]
    nc.createVariable("horizontal_suitability","f8",("cell","species"),zlib=True,fill_value=np.nan)[:]=H
    Q=nc.createVariable("conditional_height_allocation","f4",("model","cell","species","height"),zlib=True,complevel=4,fill_value=np.nan)
    V=nc.createVariable("relative_suitability","f4",Q.dimensions,zlib=True,complevel=4,fill_value=np.nan)
    for k in ["skeletal","acoustic"]:
        nc.createVariable(k+"_between_fraction","f4",("model","cell"),zlib=True)
        nc.createVariable(k+"_within_variance","f4",("model","cell","height"),zlib=True)
    for i,m in enumerate(models):
        q=qs[m];Q[i]=np.where(valid[:,:,None],q,np.nan);V[i]=H[:,:,None]*q
        for k,v in fds[m].items():
            nc[k+"_between_fraction"][i]=v["between"];nc[k+"_within_variance"][i]=v["within"]
    nc.createVariable("trait_FL_PF_AR_D3_D5","f8",("species","trait")) if False else None
with Dataset(ncpath) as nc:
    assert nc["species"][:].tolist()==names
    for i,m in enumerate(models):
        v=np.ma.filled(nc["relative_suitability"][i],np.nan)
        q=np.ma.filled(nc["conditional_height_allocation"][i],np.nan)
        assert np.array_equal(np.isfinite(v).all(2),valid)
        audit["nc_replay"]=max(audit["nc_replay"],float(np.max(abs(v[valid].sum(1)-H[valid]))),float(np.max(abs(q[valid].sum(1)-1))))
        assert np.max(abs(q[valid]-qs[m][valid]))<1e-6
for k in ["gradient_max_error","fit_gradient_max","allocation_error","horizontal_replay","fd_identity","fd_pairwise","nc_replay","silva_margin_error"]:
    assert audit[k]<3e-5,(k,audit[k])
assert audit["quadrature_replay"]<1e-4,audit["quadrature_replay"]
# Compact geography outputs and genuine height slice figure.
focal=["carollia_perspicillata","phyllostomus_discolor","molossus_rufus"]
q=qs["J"]
fig,axs=plt.subplots(3,3,figsize=(12,10),constrained_layout=True)
for i,s in enumerate(focal):
    j=idx[s];m=valid[:,j]
    for ax,b in zip(axs[i],[0,2,5]):
        sc=ax.scatter(cells.lon[m],cells.lat[m],c=H[m,j]*q[m,j,b],s=2,cmap="viridis",vmin=0,vmax=float(np.nanmax(H[:,j])))
        ax.set_title(s.replace("_"," ")+" "+str(b*5)+"–"+str((b+1)*5)+" m");ax.set_aspect("equal")
        fig.colorbar(sc,ax=ax,shrink=.75)
fig.suptitle("MD-SDM1: height-specific relative suitability (conditional prototype)")
fig.savefig(OUT/"height_slices.png",dpi=160);plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(12,6),constrained_layout=True)
for ax,k in zip(axs,["skeletal","acoustic"]):
    sc=ax.scatter(cells.lon,cells.lat,c=100*fds["J"][k]["between"],s=2,cmap="viridis")
    ax.set_title(k+" between-height trait variance (%)");ax.set_aspect("equal");fig.colorbar(sc,ax=ax)
fig.savefig(OUT/"vertical_FD.png",dpi=160);plt.close(fig)
# Source and per-species support metadata, compact results.
meta=cells[["row","col","lat","lon","parent_row","parent_col","canopy"]].copy()
meta["extrapolated_bands"]=flag.sum(1)
for k in ["skeletal","acoustic"]:meta[k+"_between_pct"]=100*fds["J"][k]["between"]
for j,s in enumerate(focal):
    meta[s+"_mean_height_m"]=np.where(valid[:,idx[s]],mean_h["J"][:,idx[s]],np.nan)
meta.to_csv(OUT/"cell_summary.csv.gz",index=False)
result={"status":"MULTIHEIGHT_FITTED_CONDITIONAL_SDM_PROTOTYPE","direct_independent_ecological_gate":False,
        "cells":n,"parents":481,"height_bands":7,"height_edges_m":list(range(0,36,5)),"mapped_taxa":int(valid.any(0).sum()),
        "mapped_species_height_values":int(valid.sum()*7),"n_training_taxa":len(training_taxa),
        "training_taxa":sorted(training_taxa),"transfer_only_taxa":sorted(set(names)-training_taxa),
        "environment_outside_training_band_range_cells":int(flag.any(1).sum()),"environment_extrapolated_band_slots":int(flag.sum()),
        "support":support,"held_scores":summary,"map_summary":summap,"audit":audit,
        "coefficients":{m:b.tolist() for m,b in coef.items()},"source_profiles":{f:{**x,"pavd":x["pavd"].tolist()} for f,x in env.items()},
        "netcdf_sha256":sha(ncpath)}
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
print("MD_SDM_RESULT "+json.dumps(result,allow_nan=False),flush=True)
