"""V9: conditional monthly reported-night counts, not occupancy."""
import os,io,re,json,hashlib,zipfile,calendar,itertools,collections,sys
from pathlib import Path
import numpy as np,pandas as pd,requests
from scipy.special import expit,log_expit,gammaln,betaln,digamma
from scipy.optimize import minimize
from scipy.optimize._numdiff import approx_derivative
from pyproj import Transformer

OUT=Path("v9_output");OUT.mkdir(exist_ok=True)
R={"status":"START","source_commit":"15e2bf60d63aea0246fcec178ebd152b4164f367","limitations":["monthly reported counts with upstream backfilled nondetections","not nightly histories or actual occupancy","centroid uncertainty","same BatAMP archive as previous tests","native forest context not microphone footprint"]}
def save():
    (OUT/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V9_STAGE",R["status"],flush=True)
def need(q,msg):
    if not q:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
PINS={"membership":(15431971976,"7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7"),"availability":(15396445256,"d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1"),"native":(15572586141,"843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7"),"traits":(15438654466,"f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b")}
def archives():
    z={}
    for tag,(i,h) in PINS.items():
        p=Path(tag+".zip")
        if not p.exists():
            with requests.get("https://api.github.com/repos/zuizui0223/batter/actions/artifacts/"+str(i)+"/zip",headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as res:
                res.raise_for_status()
                with p.open("wb") as f:
                    n=0
                    for c in res.iter_content(65536):
                        n+=len(c);need(n<64*1024**2,"archive cap");f.write(c)
        need(sha(p.read_bytes())==h,"source hash "+tag);z[tag]=zipfile.ZipFile(p);need(z[tag].testzip() is None,"CRC "+tag)
    R["source_archives"]={k:{"id":v[0],"sha256":v[1]} for k,v in PINS.items()}
    def npz(k,n):
        with np.load(io.BytesIO(z[k].read(n)),allow_pickle=False) as a:return {x:a[x].copy() for x in a.files}
    m=npz("membership","macro_fd_v51b_membership.npz");a=npz("availability","macro_fd_v51b_availability.npz");e=npz("native","native_environment_cache.npz")
    need(len(a["row"])==167361 and all(np.array_equal(a[k],e[k]) for k in ["row","col","region","regions"]),"grid alignment")
    need(sha(np.c_[a["row"],a["col"],a["region"]].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid hash")
    b=z["traits"].read("macro_fd_v55b_predictions.csv");need(sha(b)=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","trait file")
    tr=pd.read_csv(io.BytesIO(b));names=sorted(tr.loc[(tr.design=="primary24")&(tr.cohort=="full"),"species"].unique());need(len(names)==122,"trait roster")
    idx=[list(m["names"]).index(s) for s in names]
    return names,m["guard24"][idx],a,e["values"]
def source(names):
    p=Path("batamp");files={"ui/static/data/detectors.feather":(915034,"d7a8a122e47e2a116be975765760c8376a801b91"),"ui/static/data/spp_detections.feather":(2387282,"b293bacbd1c0eedf0be67231f982c6eb1fb41c47")}
    R["batamp_files"]={}
    for k,(n,h) in files.items():
        b=(p/k).read_bytes();need((len(b),blob(b))==(n,h),"batamp hash")
        R["batamp_files"][k]={"bytes":n,"sha256":sha(b),"git_blob":h}
    cfg=(p/"ui/src/config.js").read_text()
    aa=re.sub(r"(?m)^\s*//.*$","",cfg.split("export const SPECIES = {",1)[1].split("export const SPECIES_REMAP",1)[0])
    nn=dict(re.findall(r"(?m)^\s*([a-z]{4}):\s*\{\s*sciName:\s*'([^']+)'",aa))
    bb=cfg.split("export const SPECIES_ID = {",1)[1].split("export const METRICS",1)[0]
    ids={int(k):v for k,v in re.findall(r"(?m)^\s*'?([0-9]+)'?:\s*'([a-z]{4})'",bb)}
    need(len(ids)==45 and len(nn)==45 and set(ids.values())==set(nn),"dictionary")
    spec={i:nn[k].lower().replace(" ","_") for i,k in ids.items()}
    d=pd.read_feather(p/"ui/static/data/detectors.feather");s=pd.read_feather(p/"ui/static/data/spp_detections.feather")
    for x,cols in [(d,["id","siteId","micHt","lat","lon"]),(s,["detId","year","month","species","detections","detectionNights","detectorNights"])]:
        for c in cols:x[c]=pd.to_numeric(x[c].astype(object),errors="coerce")
    need(len(d)==9485 and len(s)==262107 and d.id.is_unique and s.detId.isin(d.id).all() and not s.duplicated(["detId","year","month","species"]).any() and s.detections.sum()==6982180,"raw census")
    need((s.detectionNights<=s.detectorNights).all() and (s.detectionNights>=0).all() and ((s.detections>0)==(s.detectionNights>0)).all(),"count validity")
    s["name"]=s.species.map(spec);need(s.name.notna().all(),"species mapping")
    for k in ("source","countType","dataset"):d[k]=d[k].astype(object).fillna("").astype(str).str.strip()
    d=d.loc[d.lon.between(-170,-50)&d.lat.between(15,51.6)&np.isfinite(d.micHt)&d.micHt.gt(0)&d.siteId.notna()&d.source.isin(["batamp","nabat"])&d.countType.isin(["a","p"])&d.dataset.ne(""),["id","siteId","micHt","lat","lon","source","countType","dataset"]]
    s=s.loc[s.name.isin(names)&s.year.between(2019,2022)&s.month.between(5,9)&s.detectorNights.ge(5),["detId","year","month","name","detectionNights","detectorNights"]].merge(d,left_on="detId",right_on="id",validate="many_to_one")
    need(all(k<=calendar.monthrange(int(y),int(m))[1] for k,y,m in zip(s.detectorNights,s.year,s.month)),"calendar")
    unit=["detId","year","month"];q=s.groupby(unit,as_index=False).agg(n=("name","size"),effort=("detectorNights","sum"))
    q=q.merge(d,left_on="detId",right_on="id",validate="many_to_one").sort_values(["n","effort","detId"],ascending=[False,False,True]).drop_duplicates(["siteId","source","countType","year","month"])
    q=q[unit].copy();q["unit"]=np.arange(len(q));s=s.merge(q,on=unit,validate="many_to_one")
    R["source_counts"]={"raw_detectors":9485,"raw_month_species_rows":262107,"dedup_units":len(q),"dedup_rows":len(s)}
    return s
def components(d):
    parent={}
    def root(x):
        parent.setdefault(x,x)
        while parent[x]!=x:parent[x]=parent[parent[x]];x=parent[x]
        return x
    def union(x,y):
        x=root(x);y=root(y);parent[max(x,y)]=min(x,y)
    ts=[]
    for a,b in zip(d.source,d.dataset):
        v=sorted({(a,t.strip()) for t in b.split(",") if t.strip()});need(bool(v),"dataset tokens")
        root(v[0])
        for w in v[1:]:union(v[0],w)
        ts.append(v[0])
    return [repr(root(v)) for v in ts]
def support(d):
    return {"rows":len(d),"units":d.unit.nunique(),"sites":d.siteId.nunique(),"blocks":d.block.nunique(),"sources":d.component.nunique(),"species":d.name.nunique(),"positive":int((d.detectionNights>0).sum()),"zero":int((d.detectionNights==0).sum()),"total_K":int(d.detectorNights.sum()),"total_Y":int(d.detectionNights.sum())}
def prepare(s,names,M,a,V,g):
    ri=list(a["regions"]).index("North_America");q=np.flatnonzero(a["region"]==ri)
    t=a["transform"];xy=Transformer.from_crs(4326,int(a["epsg"]),always_xy=True)
    x,y=xy.transform(s.lon.to_numpy(),s.lat.to_numpy())
    rc=np.c_[(y-t[5])/t[4],(x-t[2])/t[0]]
    cells=np.floor(rc/g).astype(int)
    clearance=np.min(np.minimum(rc%g,g-rc%g),axis=1)*12000
    tiles,inv=np.unique(np.c_[a["row"][q],a["col"][q]]//g,axis=0,return_inverse=True);inv=inv.ravel()
    n=np.bincount(inv);valid=n>=(16 if g==8 else 1);lookup={tuple(k):i for i,k in enumerate(tiles) if valid[i]}
    vals=np.column_stack([np.bincount(inv,weights=V[q,j])/n for j in range(V.shape[1])])
    m=M[:,q];known=np.array([np.bincount(inv,weights=z!=0) for z in m]);pos=np.array([np.bincount(inv,weights=z==1) for z in m]);sp=np.array([names.index(v) for v in s.name])
    tile=np.array([lookup.get(tuple(k),-1) for k in cells]);keep=(tile>=0)&(clearance>=(10000 if g==8 else 2000))
    keep &= known[sp,np.maximum(tile,0)]>=(4 if g==8 else 1)
    d=s.loc[keep].copy().reset_index(drop=True);tile=tile[keep];sp=sp[keep]
    d["prev"]=pos[sp,tile]/known[sp,tile];d["tile"]=tile
    d["row"]=tiles[tile,0]*g;d["col"]=tiles[tile,1]*g
    d["block"]=[str((int(r)//40,int(c)//40)) for r,c in zip(d.row,d.col)]
    d["component"]=components(d)
    for j,k in enumerate(["height","pavd","bio1","bio4","bio5","bio6","bio12","bio15","cover","pai","abslat"]):d[k]=vals[tile,j]
    d["sin"]=np.sin(2*np.pi*(d.month-1)/12);d["cos"]=np.cos(2*np.pi*(d.month-1)/12)
    d["mic"]=np.log1p(d.micHt);d["effort"]=np.log(d.detectorNights);d["nabat"]=(d.source=="nabat").astype(float);d["activity"]=(d.countType=="a").astype(float)
    census=[]
    for name,x in d.groupby("name"):
        z=support(x);ok=z["rows"]>=20 and min(z["positive"],z["zero"])>=5 and z["blocks"]>=3 and z["sources"]>=2;census.append({"taxon":name,**z,"admit":bool(ok)})
    keep={x["taxon"] for x in census if x["admit"]};d=d[d.name.isin(keep)].reset_index(drop=True)
    need(set(d.name.unique())==keep,"admitted roster identity")
    return d,{"candidate_species":census,"admitted":support(d)}
BASE=["row","col","bio1","bio4","bio5","bio6","bio12","bio15","cover","pai","abslat","height","prev","year","sin","cos","mic","effort","nabat","activity"]
MODELS={"N":("BB",False,False,True),"BB_B":("BB",False,False,False),"BB_D":("BB",False,True,False)}
for kind in ("ZIBB","ZIB"):
    for tag,oo,dd in [("B",False,False),("O",True,False),("D",False,True),("OD",True,True)]:MODELS[kind+"_"+tag]=(kind,oo,dd,False)
def weights(d):
    # Equal blocks, sites in blocks, units in sites, monitored rows in units.
    a=d.groupby(["block","siteId","unit"]).name.transform("size")
    b=d.groupby(["block","siteId"]).unit.transform("nunique")
    c=d.groupby("block").siteId.transform("nunique")
    w=(1/(d.block.nunique()*a*b*c)).to_numpy(float)
    need(abs(w.sum()-1)<1e-10,"weights")
    return w
def design(tr,te,w):
    names=sorted(tr.name.unique());ind={s:i for i,s in enumerate(names)}
    def hot(d):return np.eye(len(names))[np.array([ind[s] for s in d.name])]
    u=tr[BASE].to_numpy(float);v=te[BASE].to_numpy(float)
    mu=w@u;sd=np.sqrt(w@((u-mu)**2));zero=sd<1e-12;sd[zero]=1.
    u=(u-mu)/sd;v=(v-mu)/sd;u[:,zero]=0;v[:,zero]=0
    p=tr.pavd.to_numpy();q=te.pavd.to_numpy();m=w@p;scale=np.sqrt(w@((p-m)**2))
    p=(p-m)/scale if scale>1e-12 else np.zeros(len(p));q=(q-m)/scale if scale>1e-12 else np.zeros(len(q))
    h=hot(tr);j=hot(te)
    return (h,np.c_[h,u],h*p[:,None]),(j,np.c_[j,v],j*q[:,None]),len(names)
def mats(des,spec):
    h,b,s=des;kind,oo,dd,neutral=spec
    a=np.empty((len(h),0)) if kind=="BB" else np.c_[b,s] if oo else b
    p=h if neutral else np.c_[b,s] if dd else b
    return a,p
def likelihood(theta,a,x,k,y,kind,grad=False):
    na=a.shape[1];nx=x.shape[1];zi=na>0;bb=kind!="ZIB";ep=x@theta[na:na+nx];p=np.clip(expit(ep),1e-10,1-1e-10)
    comb=gammaln(k+1)-gammaln(y+1)-gammaln(k-y+1)
    if bb:
        c=np.exp(theta[-1]);al=c*p;be=c*(1-p)
        lf=comb+betaln(y+al,k-y+be)-betaln(al,be)
        l0=betaln(al,k+be)-betaln(al,be)
        if grad:
            da=digamma(y+al)-digamma(al);db=digamma(k-y+be)-digamma(be)
            dp=c*p*(1-p)*(da-db)
            dc=c*(p*da+(1-p)*db-digamma(k+c)+digamma(c))
    else:
        lf=comb+y*log_expit(ep)+(k-y)*log_expit(-ep);l0=k*log_expit(-ep)
        if grad:dp=y-k*p
    if zi:
        ez=a@theta[:na];psi=expit(ez);lpsi=log_expit(ez)
        log0=np.logaddexp(log_expit(-ez),lpsi+l0);ll=np.where(y==0,log0,lpsi+lf)
        if grad:r=np.where(y==0,np.exp(lpsi+l0-log0),1.)
    else:
        log0=l0;ll=lf
        if grad:r=np.ones(len(y))
    if grad:
        g=[(r-psi)[:,None]*a] if zi else []
        g.append((r*dp)[:,None]*x)
        if bb:g.append((r*dc)[:,None])
        return ll,np.concatenate(g,axis=1)
    event=np.where(y==0,log0,np.log(-np.expm1(np.minimum(log0,-1e-14))))
    positive=np.where(y>0,lf-np.log(-np.expm1(np.minimum(l0,-1e-14))),0.)
    return ll,event,positive
def fit(tr,te,w,spec,dd,ee,nsp):
    kind=spec[0];a,x=mats(dd,spec);at,xt=mats(ee,spec);na=a.shape[1];nx=x.shape[1];bb=kind!="ZIB"
    y=tr.detectionNights.to_numpy(float);k=tr.detectorNights.to_numpy(float)
    pen=np.full(na+nx+int(bb),.01)
    if na:pen[:nsp]=.001
    pen[na:na+nsp]=.001
    if bb:pen[-1]=.001
    def obj(t):
        l,g=likelihood(t,a,x,k,y,kind,True)
        return float(-w@l+np.sum(pen*t*t)),-w@g+2*pen*t
    opt=[]
    for start in ([0.,2.] if na else [0.]):
        theta=np.zeros(len(pen))
        if na:theta[:nsp]=start
        theta[na:na+nsp]=-1.
        if bb:theta[-1]=np.log(8.)
        bounds=[(None,None)]*(len(pen)-int(bb))+([(-4.,9.)] if bb else [])
        f=minimize(obj,theta,jac=True,method="L-BFGS-B",bounds=bounds,options={"maxiter":350,"ftol":1e-11,"gtol":1e-7})
        grad=f.jac.copy()
        if bb and ((f.x[-1]<=-4+1e-8 and grad[-1]>0) or (f.x[-1]>=9-1e-8 and grad[-1]<0)):grad[-1]=0.
        if np.isfinite(f.fun) and np.isfinite(f.x).all() and abs(grad).max()<2e-5:opt.append((f,float(abs(grad).max())))
    need(bool(opt),"optimizer convergence "+kind)
    f,g=min(opt,key=lambda v:v[0].fun)
    yy=te.detectionNights.to_numpy(float);kk=te.detectorNights.to_numpy(float)
    p=likelihood(f.x,at,xt,kk,yy,kind)
    need(np.isfinite(p).all(),"nonfinite score")
    return np.array(p).T,{"max_gradient":g,"objective":float(f.fun),"concentration":float(np.exp(f.x[-1])) if bb else None}
def selftest():
    rng=np.random.default_rng(8);n=8;a=rng.normal(size=(n,2));x=rng.normal(size=(n,3));k=np.full(n,7.);y=np.arange(n,dtype=float)
    for kind in ["BB","ZIBB","ZIB"]:
        aa=a if kind!="BB" else a[:,:0];theta=rng.normal(size=aa.shape[1]+3+int(kind!="ZIB"))
        l,g=likelihood(theta,aa,x,k,y,kind,True)
        fn=lambda t:likelihood(t,aa,x,k,y,kind,True)[0]
        need(np.max(abs(g-approx_derivative(fn,theta,method="3-point")))<2e-6,"gradient audit")
        z=np.stack([likelihood(theta,aa,x,k,np.full(n,i,dtype=float),kind)[0] for i in range(8)])
        need(np.max(abs(np.exp(z).sum(0)-1))<1e-10,"normalization")
def keyfold(v,k):
    keys=sorted(set(v),key=lambda x:(sha(str(x).encode()),str(x)));m={x:i%k for i,x in enumerate(keys)}
    return np.array([m[x] for x in v])
CONTRASTS=[("ZIBB_"+x,"ZIBB_"+y) for x,y in [("O","B"),("D","B"),("OD","B"),("D","O"),("OD","D"),("OD","O")]]+[("ZIB_"+x,"ZIB_"+y) for x,y in [("O","B"),("D","B"),("OD","B"),("D","O"),("OD","D"),("OD","O")]]+[("BB_D","BB_B"),("ZIBB_OD","BB_D"),("ZIBB_OD","N"),("ZIBB_D","N"),("ZIBB_O","N"),("ZIB_D","N"),("ZIB_O","N"),("ZIB_OD","N"),("BB_B","N"),("BB_D","N")]
def evaluate(d,strict,tag):
    bf=keyfold(d.block,5);sf=keyfold(d.component,3);models=list(MODELS);scores=np.full((len(d),len(models),3),np.nan);folds=[]
    for b,s in itertools.product(range(5),range(3) if strict else [None]):
        te=(bf==b)&(sf==s) if strict else bf==b;tr=(bf!=b)&(sf!=s) if strict else bf!=b
        if not te.any():continue
        tr&=~d.siteId.isin(d.loc[te,"siteId"]).to_numpy()
        train=d.loc[tr]
        ok=set()
        for n,q in train.groupby("name"):
            if min(int((q.detectionNights>0).sum()),int((q.detectionNights==0).sum()))>=5:ok.add(n)
        tr&=d.name.isin(ok).to_numpy();te&=d.name.isin(ok).to_numpy()
        a=d.loc[tr];btest=d.loc[te];st=support(a);se=support(btest)
        rec={"fold":[b,s],"train":st,"test":se}
        if len(btest)==0 or not(st["rows"]>=300 and st["sites"]>=40 and st["blocks"]>=8 and st["sources"]>=5 and st["species"]>=5):
            folds.append({**rec,"status":"SUPPORT_STOP"});continue
        need(not set(a.siteId)&set(btest.siteId) and not set(a.block)&set(btest.block),"spatial leakage")
        if strict:need(not set(a.component)&set(btest.component),"source leakage")
        w=weights(a);dd,ee,nsp=design(a,btest,w)
        rec["fits"]={}
        try:
            for j,name in enumerate(models):
                q,fitrec=fit(a,btest,w,MODELS[name],dd,ee,nsp);scores[te,j]=q;rec["fits"][name]=fitrec
        except ValueError as err:
            scores[te]=np.nan;folds.append({**rec,"status":"FIT_STOP","error":str(err)});continue
        folds.append({**rec,"status":"SCORED"});print("V9_FOLD",tag,strict,b,s,len(btest),flush=True)
    good=np.isfinite(scores).all((1,2));t=d.loc[good].reset_index(drop=True);z=scores[good]
    rr={"folds":folds,"scored":support(t),"scored_fraction":float(good.mean())}
    if not len(t):rr["status"]="NO_SCORE";return rr
    w=weights(t);p=t.detectionNights.to_numpy()>0
    rr["scores"]={name:{"count":float(w@z[:,j,0]),"zero_event":float(w@z[:,j,1]),"positive_conditional":float(w[p]@z[p,j,2]/w[p].sum()) if p.any() else None} for j,name in enumerate(models)}
    rr["contrasts"]={}
    rng=np.random.default_rng(20261202)
    for a,b in CONTRASTS:
        i,j=models.index(a),models.index(b);delta=z[:,i,0]-z[:,j,0]
        rec={"gain":float(w@delta)}
        for c in ["block","component"]:
            keys=sorted(t[c].unique());idx=np.array([keys.index(x) for x in t[c]]);mass=np.bincount(idx,weights=w);num=np.bincount(idx,weights=w*delta)
            draw=rng.multinomial(len(keys),np.ones(len(keys))/len(keys),size=9999)
            boot=(draw@num)/(draw@mass)
            rec[c]={"clusters":len(keys),"positive":int((num>0).sum()),"conditional95":np.quantile(boot,[.025,.975]).tolist(),"omit_one_range":[float(((num.sum()-num)/(1-mass)).min()),float(((num.sum()-num)/(1-mass)).max())] if len(keys)>1 else None}
            need(abs(num.sum()-rec["gain"])<1e-12,"aggregation")
        rr["contrasts"][a+"-"+b]=rec
    rows=[]
    for c in ["block","component"]:
        # Anonymize groups. No locations, source names, IDs or raw histories.
        for i,(_,q) in enumerate(t.groupby(c,sort=True)):
            ix=q.index.to_numpy();ww=w[ix];v=np.einsum("i,ij->j",ww/ww.sum(),z[ix,:,0])
            rows.append({"group_type":c,"group":i,"weight":ww.sum(),"rows":len(q),**dict(zip(models,v))})
    pd.DataFrame(rows).to_csv(OUT/(tag+("_joint" if strict else "_space")+"_scores.csv"),index=False)
    rr["status"]="COMPLETE" if rr["scored_fraction"]>=.8 and rr["scored"]["blocks"]>=12 and rr["scored"]["sources"]>=8 else "DESCRIPTIVE_SUPPORT_STOP"
    return rr
def main():
    selftest();R["status"]="ACQUIRE";save();names,M,a,V=archives();s=source(names)
    R["status"]="SUPPORT";R["analyses"]={};save()
    for tag,g in [("primary96",8),("native12",1)]:
        d,rec=prepare(s,names,M,a,V,g);R["analyses"][tag]=rec;save()
        z=rec["admitted"]
        if not(z["rows"]>=500 and z["sites"]>=60 and z["blocks"]>=12 and z["sources"]>=8 and z["species"]>=6):
            rec["status"]="PRE_FIT_SUPPORT_STOP";save();continue
        rec["joint"]=evaluate(d,True,tag);save()
        rec["spatial"]=evaluate(d,False,tag);save();rec["status"]="SCORED";save()
    R["status"]="COMPLETE";save()
    # compact summary in log for review even if artifact download is delayed
    print("V9_FINAL",json.dumps({k:{"support":v["admitted"],"status":v["status"],**{t:{"status":v[t]["status"],"scored":v[t]["scored"],"scores":v[t].get("scores"),"contrasts":v[t].get("contrasts")} for t in ["joint","spatial"] if t in v}} for k,v in R["analyses"].items()},default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:250]);save();raise
