"""G28b: blocked marginal occupancy likelihood, not calibrated abundance or vertical use."""
import sys, json, io, hashlib, zipfile, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit, logsumexp
from scipy.optimize import minimize

SRC, TRAIT, OUT = map(Path,sys.argv[1:4])
OUT.mkdir(parents=True,exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha(SRC.read_bytes())=="872adc6359899fb17afa2e7f92d42e8c774efba8329d5f0cd0d88c8be400b9d6"
pins={"detections.csv":"fad89a5353b344bc1cc573938cc4166f7d61168182adeaee7e4199c07da4fecc",
      "visits.csv":"c6962e7a353a49516a7292b4a07e1a9c1223a8a139d83d40da5c61e8ec70cca9",
      "site_covariates.csv":"fb46e26d652d3eb85253908ad9126a019ba4439ebd4fc373ec5fc55054b983a5",
      "phylo_mean.csv":"6ff57d7451107ba03a1af54a55c4e53480b5162453649a208dd9fb016d9af618",
      "distance.csv":"a72b671f60eb027c7efdfa036a284fbc94c9127ccad9451d15f2c1a8f66e9e51"}
with zipfile.ZipFile(SRC) as z:
    assert z.testzip() is None
    files={}
    for n,h in pins.items():
        k=[v for v in z.namelist() if Path(v).name==n];assert len(k)==1
        b=z.read(k[0]);assert sha(b)==h,n
        files[n]=b
def csv(n,**kw):return pd.read_csv(io.BytesIO(files[n]),**kw)
d=csv("detections.csv");v=csv("visits.csv");c=csv("site_covariates.csv").sort_values("si")
assert len(d)==7770 and len(v)==90 and len(c)==18
assert not d.duplicated(["si","yi","ri","ti"]).any()
assert not v.duplicated(["si","yi"]).any()
assert d.y.isin([0,1]).all() and d.y.sum()==1710
assert c.si.tolist()==list(range(1,19)) and c.coffee.isin([0,1]).all() and c.coffee.sum()==6
names=d[["ti","taxon"]].drop_duplicates().sort_values("ti").taxon.to_list()
sites=c.site.astype(str).to_list()
years=d[["yi","year"]].drop_duplicates().sort_values("yi").year.astype(int).to_list()
assert len(names)==42 and len(set(names))==42 and years==list(range(2009,2014))
for k,idcol,vals in [("site","si",sites),("year","yi",years),("taxon","ti",names)]:
    assert (d[k].astype(str).to_numpy()==np.array(vals,dtype=str)[d[idcol].to_numpy(int)-1]).all()
nrep=np.zeros((18,5),int)
nrep[v.si.to_numpy(int)-1,v.yi.to_numpy(int)-1]=v.nrep.to_numpy(int)
assert nrep.sum()==185 and ((nrep>=1)&(nrep<=3)).all()
mask=(np.arange(3)[None,None,:]<nrep[:,:,None]).reshape(90,3)
S=np.repeat(np.arange(18),5);J=np.tile(np.arange(5),18)
Y=np.zeros((90,3,42),float)
g=(d.si.to_numpy(int)-1)*5+d.yi.to_numpy(int)-1
r=d.ri.to_numpy(int)-1;t=d.ti.to_numpy(int)-1
assert mask[g,r].all()
Y[g,r,t]=d.y
assert Y.sum()==1710 and int(mask.sum())*42==len(d)
assert np.all(d.groupby(["si","yi","ri"]).size().to_numpy()==42)
K0=csv("phylo_mean.csv",index_col=0);D0=csv("distance.csv",index_col=0)
assert list(K0.index)==names and list(K0.columns)==names
assert list(D0.index)==sites and list(D0.columns)==sites
K0=K0.to_numpy(float);D0=D0.to_numpy(float)
assert np.allclose(K0,K0.T) and np.allclose(np.diag(K0),1) and np.allclose(D0,D0.T) and np.allclose(np.diag(D0),0)
env=c[["cover_1","terrain","coffee"]].to_numpy(float);assert np.isfinite(env).all()
assert sha(TRAIT.read_bytes())=="8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213"
with zipfile.ZipFile(TRAIT) as z:
    assert z.testzip() is None
    k=[v for v in z.namelist() if v.endswith("fine_trait_mapping.csv")];assert len(k)==1
    T=pd.read_csv(io.BytesIO(z.read(k[0])))
T["species"]=T.species.str.strip().str.lower().str.replace(" ","_",regex=False)
assert T.species.is_unique;T=T.set_index("species")
trait_rows=[]
for i,s in enumerate(names):
    a=T.reindex([s.lower()])[["AR","WL_N_m2"]].apply(pd.to_numeric,errors="coerce").to_numpy(float)[0]
    ok=bool(np.isfinite(a).all() and (a>0).all())
    n=int(Y[:,:,i].sum())
    trait_rows.append({"species":s,"index":i,"AR":float(a[0]) if np.isfinite(a[0]) else None,"WL":float(a[1]) if np.isfinite(a[1]) else None,"detections":n,"eligible":ok and n>=3})
ti=np.array([x["index"] for x in trait_rows if x["eligible"]],int)
ng=len(set(names[i].split("_")[0] for i in ti))
audit={"checks":0,"max":{},"fits":0,"optimizer_starts":0,"nonconverged_selected":0,"max_scaled_gradient":0.,"start_objective_gap_max":0.}
def eq(name,a,b,tol=1e-9):
    a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape,(name,a.shape,b.shape)
    e=float(np.max(np.abs(a-b),initial=0));audit["checks"]+=a.size;audit["max"][name]=max(e,audit["max"].get(name,0.))
    assert np.isfinite(e) and e<tol,(name,e)
def mean(x):return float(np.mean(x))
def softplus(x):return np.logaddexp(0,x)
def evaluate(psi,p,y,msk):
    # Exact marginal history under constant-within-site-year latent occupancy.
    log_psi=-softplus(-psi);log_no=-softplus(psi)
    log_p=-softplus(-p);log_1p=-softplus(p)
    lp=((y*log_p+(1-y)*log_1p)*msk[:,:,None]).sum(1)
    pos=(y*msk[:,:,None]).sum(1)>0
    ll=np.where(pos,log_psi+lp,np.logaddexp(log_no,log_psi+lp))
    post=np.where(pos,1,np.exp(log_psi+lp-ll))
    q=expit(psi);pp=expit(p)
    return ll,post-q,post[:,None,:]*(y-pp)*msk[:,:,None],q,pp

def fit_model(y,tr,te,lam,mode,K,T=None):
    k=y.shape[2]; n=len(tr)
    train_sites=np.unique(S[tr]);x=env[train_sites];sd=x.std(0)
    sd=np.where(sd>1e-10,sd,1)
    xx=(env-env[train_sites].mean(0))/sd
    cv=xx[S,0]; terr=xx[S,1];coffee=xx[S,2]
    feat=np.stack([np.broadcast_to(terr[:,None],(90,3)),np.broadcast_to(coffee[:,None],(90,3)),
       np.broadcast_to((np.arange(3)==1)[None,:],(90,3)),np.broadcast_to((np.arange(3)==2)[None,:],(90,3))],axis=2)
    local=mode in ["BL","KL"];cover=mode not in ["B","BL"]
    if mode=="D":basis=np.eye(k)
    elif mode in ["K","KL"]:basis=K
    elif mode=="T":basis=T
    elif mode=="KT":basis=np.column_stack([K,T])
    else:basis=np.empty((k,0))
    ncoef=basis.shape[1] if cover else 0
    locmap={int(s):i for i,s in enumerate(train_sites)}
    ix=np.array([locmap.get(int(s),-1) for s in S])
    # Shared intercepts weakly shrunk, species deviations and slopes ridge, site effects stronger.
    pos=0; sl={}
    def add(name,n):
        nonlocal pos
        sl[name]=slice(pos,pos+n);pos+=n
    add("a0",1);add("a",k);add("d0",1);add("d",k);add("g",4)
    if cover:add("b0",1);add("b",ncoef)
    if local:add("loc",len(train_sites)*k)
    penalty=np.full(pos,lam);penalty[sl["a0"]]=.1*lam;penalty[sl["d0"]]=.1*lam
    if local:penalty[sl["loc"]]=5*lam
    def pred(par,idx):
        a=par[sl["a0"]][0]+par[sl["a"]]; d=par[sl["d0"]][0]+par[sl["d"]]
        ps=np.broadcast_to(a,(len(idx),k)).copy()
        if cover:ps+=cv[idx,None]*(par[sl["b0"]][0]+basis@par[sl["b"]])[None,:]
        if local:
            l=par[sl["loc"]].reshape(len(train_sites),k)
            ii=ix[idx];good=ii>=0
            ps[good]+=l[ii[good]]
        de=(feat[idx]@par[sl["g"]])[:,:,None]+d[None,None,:]
        return ps,de
    den=n*k
    def obj(par):
        ps,de=pred(par,tr);ll,g,h,_,_=evaluate(ps,de,y[tr],mask[tr])
        val=(-ll.sum()+.5*np.dot(penalty,par*par))/den
        grad=np.zeros(pos)
        grad[sl["a0"]]=g.sum();grad[sl["a"]]=g.sum(0)
        grad[sl["d0"]]=h.sum();grad[sl["d"]]=h.sum((0,1))
        grad[sl["g"]]=np.sum(h.sum(2)[:,:,None]*feat[tr],axis=(0,1))
        if cover:
            z=(cv[tr,None]*g).sum(0)
            grad[sl["b0"]]=z.sum();grad[sl["b"]]=basis.T@z
        if local:
            z=np.zeros((len(train_sites),k));np.add.at(z,ix[tr],g);grad[sl["loc"]]=z.ravel()
        return float(val),(-grad+penalty*par)/den
    p0=np.zeros(pos)
    # Check analytic derivative on fixed nonzero starts, first instance per model/roster.
    tag=f"{k}:{mode}"
    if tag not in gradient_checked:
        p0[:]=np.linspace(-.15,.15,pos)
        inds=np.unique(np.linspace(0,pos-1,min(12,pos)).astype(int))
        g=obj(p0)[1][inds];fd=[]
        for i in inds:
            q=p0.copy();q[i]+=1e-5;z=p0.copy();z[i]-=1e-5
            fd.append((obj(q)[0]-obj(z)[0])/2e-5)
        eq("gradient",g,np.array(fd),tol=2e-6);gradient_checked.add(tag)
    opts=[]
    for a0,d0 in [(-1.,-.5),(0.,1.)]:
        init=np.zeros(pos);init[sl["a0"]]=a0;init[sl["d0"]]=d0
        z=minimize(obj,init,jac=True,method="L-BFGS-B",options={"maxiter":1200,"ftol":1e-12,"gtol":2e-8,"maxls":40})
        audit["optimizer_starts"]+=1;opts.append(z)
    z=min(opts,key=lambda r:r.fun)
    audit["start_objective_gap_max"]=max(audit["start_objective_gap_max"],abs(opts[0].fun-opts[1].fun))
    gr=float(np.max(abs(obj(z.x)[1])));audit["max_scaled_gradient"]=max(audit["max_scaled_gradient"],gr)
    audit["fits"]+=1
    if not z.success:audit["nonconverged_selected"]+=1
    assert gr<1e-4,(mode,k,gr,z.message)
    ps,de=pred(z.x,te);ll,_,_,q,pp=evaluate(ps,de,y[te],mask[te])
    marg=q[:,None,:]*pp
    assert np.isfinite(ll).all() and np.all((marg>0)&(marg<1))
    # Enumerate actual history probabilities in test, verify total and marginal means.
    for nvisit in [1,2,3]:
        ix2=np.flatnonzero(mask[te].sum(1)==nvisit)
        if not len(ix2):continue
        q2=q[ix2];p2=pp[ix2,:nvisit,:]
        total=np.zeros_like(q2);mm=np.zeros_like(p2)
        for bits in itertools.product([0,1],repeat=nvisit):
            b=np.array(bits)
            pr=q2*np.prod(np.where(b[None,:,None]>0,p2,1-p2),axis=1)
            if not b.any():pr+=1-q2
            total+=pr;mm+=pr[:,None,:]*b[None,:,None]
        eq("history_total",total,np.ones_like(total));eq("history_marginal",mm,marg[ix2,:nvisit,:])
    rows=[]
    for i,g in enumerate(te):
        a=mask[g];yy=y[g,a,:];pr=marg[i,a,:]
        bern=-(yy*np.log(pr)+(1-yy)*np.log1p(-pr)).mean()
        npos=yy.sum(1)>0;ce=tv=None
        if npos.any():
            obs=yy[npos]/yy[npos].sum(1,keepdims=True)
            w=pr[npos]/pr[npos].sum(1,keepdims=True)
            eq("comp_norm",w.sum(1),np.ones(len(w)))
            ce=mean(-np.sum(obs*np.log(w),axis=1));tv=mean(.5*np.abs(obs-w).sum(1))
        rows.append({"idx":int(g),"history":mean(-ll[i]),"visit":float(bern),"richness_MAE":mean(abs(yy.sum(1)-pr.sum(1))),
                    "comp_CE":ce,"comp_TV":tv,"positive_visits":int(npos.sum())})
    return rows
gradient_checked=set()
metrics=["history","visit","richness_MAE","comp_CE","comp_TV"]
def agg(rows,model,metric):
    # All 18 sites x 5 years present; for conditional composition exclude all-zero histories from that metric only.
    vv=[]
    for s in sorted(set(r["site"] for r in rows)):
        v=[r["scores"][model][metric] for r in rows if r["site"]==s and r["scores"][model][metric] is not None]
        if v:vv.append(mean(v))
    return mean(vv) if vv else None
def comparison(rows,b,a):
    out={}
    for m in metrics:
        def gain(rs):
            z=[r for r in rs if r["scores"][a][m] is not None and r["scores"][b][m] is not None]
            return None if not z else agg(z,b,m)-agg(z,a,m)
        g=gain(rows)
        sites1=sorted(set(r["site"] for r in rows));years1=sorted(set(r["year"] for r in rows))
        wins=[gain([r for r in rows if r["site"]==s]) for s in sites1]
        ds=[gain([r for r in rows if r["site"]!=s]) for s in sites1]
        dy=[gain([r for r in rows if r["year"]!=y]) for y in years1]
        ds=[v for v in ds if v is not None];dy=[v for v in dy if v is not None]
        out[m]={"gain":g,"site_wins":sum(v is not None and v>1e-12 for v in wins),"sites_estimable":sum(v is not None for v in wins),
              "site_delete_range":[min(ds),max(ds)] if ds else None,"year_delete_range":[min(dy),max(dy)] if dy else None}
    return out
def run(roster,split,lam,traits=False):
    y=Y[:,:,roster];k=len(roster);Kmat=.5*np.eye(k)+.5*K0[np.ix_(roster,roster)]
    K=np.linalg.cholesky(Kmat);eq("phylo_basis",K@K.T,Kmat)
    T=None
    models=["B","C","D","K"]
    if traits:
        x=np.log(np.array([[trait_rows[i]["AR"],trait_rows[i]["WL"]] for i in roster]))
        x=(x-x.mean(0))/x.std(0);U,s,V=np.linalg.svd(x,full_matrices=False);rank=int(np.sum(s>1e-10));T=U[:,:rank];eq("trait_basis",T.T@T,np.eye(rank));models+=["T","KT"]
    elif split=="year":models+=["BL","KL"]
    groups=[]
    if split=="year":
        groups=[(np.flatnonzero(J!=j),np.flatnonzero(J==j)) for j in range(5)]
    elif split=="site":
        groups=[(np.flatnonzero(S!=s),np.flatnonzero(S==s)) for s in range(18)]
    else:
        groups=[(np.flatnonzero((S!=s)&(J!=j)),np.flatnonzero((S==s)&(J==j))) for s in range(18) for j in range(5)]
    led={int(g):{"site":sites[S[g]],"year":years[J[g]],"visits":int(mask[g].sum()),"scores":{}} for g in range(90)}
    for tr,te in groups:
        assert not set(tr)&set(te)
        if split in ["year","double"]:assert not set(J[tr])&set(J[te])
        if split in ["site","double"]:assert not set(S[tr])&set(S[te])
        for m in models:
            for r in fit_model(y,tr,te,lam,m,K,T):
                g=r.pop("idx");assert m not in led[g]["scores"];led[g]["scores"][m]=r
    rows=list(led.values());assert all(len(r["scores"])==len(models) for r in rows)
    scores={m:{a:agg(rows,m,a) for a in metrics} for m in models}
    pairs=[("B","C"),("C","D"),("D","K"),("B","K")]
    if "BL" in models:pairs += [("B","BL"),("K","KL"),("BL","KL")]
    if traits:pairs += [("C","T"),("D","T"),("K","KT"),("B","KT")]
    return {"n":90,"sites":18,"years":5,"taxa":k,"visits":185,"positive_detections":int(y.sum()),"scores":scores,"comparisons":{b+"_"+a:comparison(rows,b,a) for b,a in pairs},"rows":rows}
res={"source":{"sites":18,"years":years,"visits":185,"taxa":42,"binary_cells":7770,"detections":1710,"zero_detection_visits":int(((Y.sum(2)==0)&mask).sum()),"padded_cells":3570,"coffee_sites":6,"cover_columns":1,"visit_histories":90*42,"trait_rows":trait_rows,"trait_eligible":len(ti),"trait_genera":ng,"cover_correlation_coffee":float(np.corrcoef(env[:,0],env[:,2])[0,1])},"arms":{}}
for split in ["year","site","double"]:
    for lam in ([1,.25,4] if split!="double" else [1]):
        key=f"all_{split}_{lam}"
        res["arms"][key]=run(np.arange(42),split,lam)
        print("G28B_ARM="+json.dumps({"id":key,**{k:v for k,v in res["arms"][key].items() if k!="rows"}},separators=(",",":"),allow_nan=False),flush=True)
if len(ti)>=12 and ng>=5:
    for split in ["year","site"]:
        for lam in [1,.25,4]:
            key=f"trait_{split}_{lam}"
            res["arms"][key]=run(ti,split,lam,True)
            print("G28B_ARM="+json.dumps({"id":key,**{k:v for k,v in res["arms"][key].items() if k!="rows"}},separators=(",",":"),allow_nan=False),flush=True)
else:res["trait_stop"]="insufficient exact AR/WL roster"
res["audit"]=audit
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("G28B_SOURCE="+json.dumps({"source":res["source"],"audit":audit,"trait_stop":res.get("trait_stop"),"sha256":sha((OUT/"result.json").read_bytes())},separators=(",",":"),allow_nan=False),flush=True)
