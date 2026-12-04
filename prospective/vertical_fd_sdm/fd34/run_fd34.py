"""FD34 direct environmental vertical diversity vs mapped trait dispersion; no q."""
import pathlib,sys,json,io,hashlib,zipfile,importlib.util
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import xlogy
from scipy.stats import spearmanr
from scipy.ndimage import binary_dilation
from itertools import combinations
ROOT=pathlib.Path(__file__).resolve().parents[1];DATA=pathlib.Path(sys.argv[1]);OUT=pathlib.Path("fd34_out");OUT.mkdir(exist_ok=True)
PINS={"global-acoustic-traits-329.zip":"81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","fd12-elton-pinned.zip":"808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd","v83-environment.zip":"843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7"}
checks=0;maxerr=0.
def req(x,msg):
    global checks
    if not np.all(x):raise AssertionError(msg)
    checks+=np.asarray(x).size
def close(a,b,tol=1e-9):
    global maxerr
    a,b=np.asarray(a),np.asarray(b);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),"shape/missing")
    z=np.isfinite(a)&np.isfinite(b);e0=float(np.max(np.abs(a[z]-b[z]))) if z.any() else 0.
    req(e0<=tol,("numeric",e0));maxerr=max(maxerr,e0)
def sha(b):return hashlib.sha256(b).hexdigest()
def pin(name):
    p=DATA/name;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==PINS[name],"pin "+name)
    z=zipfile.ZipFile(p);req(z.testzip() is None,"CRC "+name);return z
def member(z,name):
    p=[k for k in z.namelist() if k==name or k.endswith("/"+name)];req(len(p)==1,"member "+name);return z.read(p[0])
spec=importlib.util.spec_from_file_location("fd2",ROOT/"fd2"/"run.py");m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,unused_obs=m.load_inputs(DATA);names,M,meta=m.membership(r,e,tr,tree)
req(len(names)==245 and len(meta)==5304 and int(M.sum())==93531,"FD2 membership")
# No call to fit(), evaluate(), coefficient archive or height profiles of animals.
del unused_obs
fx=np.log(tr[m.COLS]);F=(fx.loc[names].to_numpy()-fx.mean().to_numpy())/fx.std(ddof=0).to_numpy()
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
with pin("global-acoustic-traits-329.zip") as z:
    b=member(z,"candidate_table.csv");req(sha(b)=="69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74","acoustic member");ac=pd.read_csv(io.BytesIO(b))
ac["species"]=norm(ac.Species);ac=ac.set_index("species");req(len(ac)==329 and ac.index.is_unique,"acoustic roster")
ax=np.log(ac[["PF","Band","Call  Dur"]].to_numpy(float));A=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index)
with pin("fd12-elton-pinned.zip") as z:el=pd.read_csv(io.BytesIO(member(z,"MamFuncDat.txt")),sep="\t",encoding="latin1")
el=el[el.Scientific.notna()].copy();el["species"]=norm(el.Scientific);el=el.set_index("species");req(len(el)==5400 and el.index.is_unique,"Elton")
cols=["Diet-"+s for s in ["Inv","Vend","Vect","Vfish","Vunk","Scav","Fruit","Nect","Seed","PlantO"]]
ev=el[cols].apply(pd.to_numeric,errors="coerce");abc=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100)&el["Diet-Certainty"].eq("ABC")
sound=np.isin(names,ac.index);diet=np.isin(names,el.index[abc]);common=sound&diet
req((int(sound.sum()),int(diet.sum()),int(common.sum()))==(153,226,146),"trait roster")
sel=(M.sum(1)>=5)&(M[:,common].sum(1)>=5)&(M[:,common].sum(1)/M.sum(1)>=.5)
C=M[sel][:,common];f=meta.loc[sel].reset_index(drop=True);cn=names[common]
req(len(f)==4042 and C.any(0).sum()==145 and int(f.native_cells.sum())==134003,"FD16 support")
F0=cdist(F[common],F[common]);A0=cdist(A.loc[cn],A.loc[cn]);T0=cdist(np.sqrt(ev.loc[cn].to_numpy()/100)/np.sqrt(2),np.sqrt(ev.loc[cn].to_numpy()/100)/np.sqrt(2))
def dn(d):return d[np.triu_indices(len(d),1)].mean()
D=np.stack([F0/dn(F0),A0/dn(A0),T0/dn(T0)]);D=np.concatenate([D,D.mean(0,keepdims=True)])
domains=["F","A","T","I3"]
req(np.isfinite(D).all() and np.all(D>=0),"distances")
close(np.array([dn(d) for d in D]),np.ones(4))
genus=np.array([s.split("_")[0] for s in cn]);active=C.any(0);n=C.sum(1);X=C.astype(float);den=n*(n-1)
def mpd(x,d):return np.einsum("bi,kij,bj->bk",x,d,x,optimize=True)/(x.sum(1)*(x.sum(1)-1))[:,None]
def null_matrix(pool):
    # Pair expectation conditional on genus membership; same genus excludes identical taxon.
    out=np.zeros_like(D);ug=np.unique(genus[pool])
    for i,a in enumerate(ug):
        a0=np.flatnonzero(pool&(genus==a));ia=np.flatnonzero(genus==a)
        for b in ug[i:]:
            b0=np.flatnonzero(pool&(genus==b));ib=np.flatnonzero(genus==b)
            if a==b:
                if len(a0)>1:v=D[:,a0][:,:,a0].sum(axis=(1,2))/(len(a0)*(len(a0)-1))
                else:v=np.zeros(4)
            else:v=D[:,a0][:,:,b0].mean(axis=(1,2))
            out[:,ia[:,None],ib]=v[:,None,None];out[:,ib[:,None],ia]=v[:,None,None]
    for d in out:np.fill_diagonal(d,0.)
    return out
raw=mpd(X,D);Ng=null_matrix(active);eg=mpd(X,Ng)
er=np.empty_like(raw);singleton=np.empty(len(f));poolrows=[]
for reg in sorted(f.region.unique()):
    ix=np.flatnonzero(f.region.eq(reg));pool=C[ix].any(0);N=null_matrix(pool);er[ix]=mpd(X[ix],N)
    single=np.array([np.sum(pool&(genus==g))==1 for g in genus])
    singleton[ix]=(C[ix]&single).sum(1)/n[ix]
    poolrows.append(dict(region=reg,species=int(pool.sum()),genera=len(set(genus[pool])),singleton_genera=int(sum(np.sum(pool&(genus==g))==1 for g in set(genus[pool]))),cells=len(ix)))
    # Direct unordered pair expectation for a deterministic sample from each regional pool.
    for j in ix[::max(1,len(ix)//20)]:
        ids=np.flatnonzero(C[j]);oo=[];nn=[]
        for a,b in combinations(ids,2):
            ia=np.flatnonzero(pool&(genus==genus[a]));ib=np.flatnonzero(pool&(genus==genus[b]))
            if genus[a]==genus[b]:
                ii,jj=np.triu_indices(len(ia),1);v=D[:,ia[ii],ia[jj]].mean(1)
            else:v=D[:,ia][:,:,ib].mean((1,2))
            oo.append(D[:,a,b]);nn.append(v)
        close(np.mean(oo,0),raw[j]);close(np.mean(nn,0),er[j])
for arr0 in [raw,eg,er,raw-eg,raw-er]:close(arr0[:,:3].mean(1),arr0[:,3])
for k,d in enumerate(domains):
    f["raw_"+d]=raw[:,k];f["global_expected_"+d]=eg[:,k];f["regional_expected_"+d]=er[:,k]
    f["global_residual_"+d]=raw[:,k]-eg[:,k];f["regional_residual_"+d]=raw[:,k]-er[:,k]
f["singleton_fraction"]=singleton;f["n_common"]=n;f["coverage"]=n/f.n_species
# Pinned environment descriptors, no ecological q.
with pin("v83-environment.zip") as z:
    b=member(z,"native_environment_cache.npz");req(sha(b)=="6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf","environment member")
    with np.load(io.BytesIO(b),allow_pickle=False) as a:v={k:a[k] for k in ["row","col","region","regions","values"]}
for k in ["row","col","region","regions"]:req(np.array_equal(v[k],e[k]),"native key "+k)
req(v["values"].shape==(167361,11),"V83 schema")
V=np.asarray(v["values"],float);req(np.isfinite(V).all(),"env finite")
H=np.expm1(V[:,0]);req(H.min()>6 and H.max()<79,"RH98")
p=np.asarray(e["mean_PAVD"],float);req(p.shape==(167361,16) and np.isfinite(p).all() and np.all(p>=0) and np.all(p.sum(1)>0),"PAVD")
p=p/p.sum(1,keepdims=True);close(p.sum(1),np.ones(len(p)))
h=np.arange(16)*5.+2.5
ent=lambda z:-xlogy(z,z).sum(axis=-1)/np.log(16)
mu=p@h;vv=p@(h*h)-mu*mu
close(mu,np.asarray(e["foliage_center_m"]),1e-5)
close(np.exp(ent(p)*np.log(16)),np.asarray(e["effective_bins"]),1e-5)
er0=e["transform"];ra=r["transform"];xx=er0[2]+(e["col"]+.5)*er0[0];yy=er0[5]+(e["row"]+.5)*er0[4]
rr=np.floor((yy-ra[5])/ra[4]).astype(int);cc=np.floor((xx-ra[2])/ra[0]).astype(int)
key=rr*int(r["shape"][1])+cc
jj=np.flatnonzero(np.isin(key,f.cell));req(len(jj)==134003,"native support")
nat=pd.DataFrame(dict(cell=key[jj],r=e["region"][jj],logH=V[jj,0],H=H[jj],bottom=V[jj,1],cover=V[jj,8],logPAI=V[jj,9],logPAVD=np.log1p(e["integrated_density_index"][jj]),relcenter=mu[jj]/H[jj],ent=ent(p[jj]),vwithin=vv[jj],centroid=mu[jj]))
for k,name in enumerate(["bio1","bio4","bio5","bio6","bio12","bio15"],2):nat[name]=V[jj,k]
for k in range(16):nat[f"p{k}"]=p[jj,k]
agg=nat.groupby("cell",sort=True).mean(numeric_only=True).reindex(f.cell)
req(not agg.isna().any().any(),"aggregate finite")
sd=nat.groupby("cell").agg(H_sd=("H",lambda x:x.std(ddof=0)),bottom_sd=("bottom",lambda x:x.std(ddof=0)),Bv=("centroid",lambda x:x.var(ddof=0)),native_check=("H","size"),region_count=("r","nunique")).reindex(f.cell)
req(np.array_equal(sd.native_check.to_numpy(),f.native_cells),"native count exact")
P=agg[[f"p{k}" for k in range(16)]].to_numpy()
W=agg.ent.to_numpy();B=ent(P)-W
req(np.all(B>=-1e-12),"JS nonnegative");B=np.maximum(B,0)
close(W+B,ent(P));close(P.sum(1),np.ones(len(P)))
Wv=agg.vwithin.to_numpy();Bv=sd.Bv.to_numpy();close(Wv+Bv,P@(h*h)-(P@h)**2,1e-8)
f["W"]=W;f["B"]=B;f["total_entropy"]=W+B;f["Wv"]=Wv;f["Bv"]=Bv
for k in ["logH","H","bottom","cover","logPAI","logPAVD","relcenter","bio1","bio4","bio5","bio6","bio12","bio15"]:f[k]=agg[k].to_numpy()
for k in ["H_sd","bottom_sd","region_count"]:f[k]=sd[k].to_numpy()
f["abs_lat"]=abs(f.lat);f["sin_lon"]=np.sin(np.deg2rad(f.lon));f["cos_lon"]=np.cos(np.deg2rad(f.lon))
f["log_native"]=np.log(f.native_cells);f["log_richness"]=np.log(f.n_species);f["log_common"]=np.log(f.n_common)
f.to_csv(OUT/"cell_metrics.csv",index=False)
pd.DataFrame(poolrows).to_csv(OUT/"regional_genus_pools.csv",index=False)
print("FD34 direct roster and entropy complete",len(f),flush=True)
# Spatial holdouts: deterministic balanced region-specific block folds, buffer all adjacent coarse cells.
geo=["abs_lat","sin_lon","cos_lon","bio1","bio4","bio5","bio6","bio12","bio15","log_native","log_richness","log_common","coverage"]
conventional=["logH","bottom","cover","logPAI","logPAVD","relcenter","H_sd","bottom_sd"]
def design(z,grain):
    return np.array([f"{rg}:{i//grain}:{j//grain}" for rg,i,j in zip(z.region,z.row,z.col)])
def weights(z,idx,blocks):
    a=pd.DataFrame(dict(region=z.region.to_numpy()[idx],block=blocks[idx]))
    count=a.groupby("region").block.transform("nunique").to_numpy()
    nc=a.groupby(["region","block"]).block.transform("size").to_numpy()
    w=1/(a.region.nunique()*count*nc);close(np.array(w.sum()),np.array(1.))
    return w
def make_folds(z,grain,mode):
    blocks=design(z,grain);region=z.region.to_numpy();out=[]
    if mode=="spatial":
        fold=np.full(len(z),-1,int)
        for reg in sorted(set(region)):
            bs=sorted(set(blocks[region==reg]),key=lambda s:sha(("FD34|"+s).encode()))
            for i,b in enumerate(bs):fold[blocks==b]=i%5
        req(np.all(fold>=0),"fold assignment")
        for k in range(5):
            te=np.flatnonzero(fold==k)
            mask=np.zeros(tuple(r["shape"]),bool);mask[z.row.to_numpy()[te],z.col.to_numpy()[te]]=True
            buffer=binary_dilation(mask,structure=np.ones((3,3),bool))
            tr=np.flatnonzero((fold!=k)&~buffer[z.row.to_numpy(),z.col.to_numpy()])
            if len(tr)<300 or len(te)<20 or len(set(blocks[te]))<4 or set(region[tr])!=set(region) or set(region[te])!=set(region):return None,blocks
            req(not set(blocks[te])&set(blocks[tr]),"block leak")
            out.append((str(k),tr,te))
    else:
        for reg in sorted(set(region)):
            te=np.flatnonzero(region==reg);tr=np.flatnonzero(region!=reg)
            if len(tr)<300 or len(te)<20 or len(set(region[tr]))<3:return None,blocks
            out.append((reg,tr,te))
    req(np.array_equal(np.sort(np.concatenate([x[2] for x in out])),np.arange(len(z))),"test partition")
    return out,blocks
def fit(Z,y,tr,te,w,lam):
    ym=float(w@y[tr])
    if Z.shape[1]==0:return np.full(len(te),ym),np.empty(0)
    X=Z[tr];T=Z[te];mu=w@X;sd=np.sqrt(w@((X-mu)**2));sd[sd<1e-12]=1.
    A=(X-mu)/sd;B=(T-mu)/sd
    b=np.linalg.solve(A.T@(w[:,None]*A)+lam*np.eye(A.shape[1]),A.T@(w*(y[tr]-ym)))
    req(np.isfinite(b),"ridge")
    return ym+B@b,b
# Fit ridge independently by augmented least squares on synthetic input.
zr=np.arange(24,dtype=float).reshape(8,3);yr=np.sin(np.arange(8));tr0=np.arange(6);te0=np.arange(6,8);w=np.repeat(1/6,6);pr,bc=fit(zr,yr,tr0,te0,w,.1);xm=zr[tr0].mean(0);xs=zr[tr0].std(0);a0=(zr[tr0]-xm)/xs
bc2=np.linalg.lstsq(np.vstack([a0*np.sqrt(w[:,None]),np.sqrt(.1)*np.eye(3)]),np.r_[(yr[tr0]-yr[tr0].mean())*np.sqrt(w),np.zeros(3)],rcond=None)[0];close(bc,bc2)
predrows=[];scorerows=[];support=[];corrrows=[];coefrows=[]
modelnames=["N","D","C","W","J","WJ","V"];compare=[("WJ","C"),("WJ","N"),("WJ","W"),("WJ","J"),("W","C"),("J","C"),("V","C"),("C","D")]
def agg_loss(z,blocks,loss,mae):
    a=pd.DataFrame(dict(region=z.region,block=blocks,loss=loss,mae=mae))
    b=a.groupby(["region","block"],as_index=False)[["loss","mae"]].mean()
    c=b.groupby("region",as_index=False)[["loss","mae"]].mean()
    return float(c.loss.mean()),float(c.mae.mean()),b,c
def safe_rho(x,y):
    if len(x)<3 or np.ptp(x)<=1e-12 or np.ptp(y)<=1e-12:return None
    return float(spearmanr(x,y).statistic)
for threshold in [8,5,16]:
    z0=f[(f.native_cells>=threshold)&(f.region_count==1)].copy()
    eligible=[]
    for reg,sub in z0.groupby("region"):
        nb=len(set(design(sub,5)))
        ok=len(sub)>=80 and nb>=8
        support.append(dict(threshold=threshold,region=reg,cells=len(sub),blocks5=nb,admitted=bool(ok)))
        if ok:eligible.append(reg)
    z=z0[z0.region.isin(eligible)].reset_index(drop=True)
    if len(z)<1000 or len(eligible)<4:
        print("FD34 support stop",threshold,len(z),eligible,flush=True);continue
    regdummy=pd.get_dummies(z.region,dtype=float)
    for grain,mode in [(5,"spatial"),(10,"spatial"),(5,"region")]:
        folds,blocks=make_folds(z,grain,mode);name=f"{mode}_{grain}"
        if folds is None:
            support.append(dict(threshold=threshold,region="ALL",cells=len(z),blocks5=len(set(blocks)),admitted=False,design=name));continue
        support.append(dict(threshold=threshold,region="ALL",cells=len(z),blocks5=len(set(blocks)),admitted=True,design=name,folds=[dict(id=k,train=len(a),test=len(b)) for k,a,b in folds]))
        for domain in domains:
            # Same baseline fixed regional expectation for each estimand; raw and global residual sensitivity.
            dc=geo+["regional_expected_"+domain]
            bases={"N":[],"D":dc,"C":dc+conventional,"W":dc+conventional+["W"],"J":dc+conventional+["B"],"WJ":dc+conventional+["W","B"],"V":dc+conventional+["Wv","Bv"]}
            ZZ={k:np.column_stack([z[cols].to_numpy(float),regdummy.to_numpy()]) if k!="N" else np.empty((len(z),0)) for k,cols in bases.items()}
            for outcome in ["regional_residual","raw","global_residual"]:
                y=z[outcome+"_"+domain].to_numpy()
                for lam in [.1,.01,1.]:
                    # full factorial for primary support; sensitivities use same frozen comparison
                    pp=np.full((len(modelnames),len(z)),np.nan);fold_id=np.empty(len(z),object)
                    signs={"W":[],"B":[]}
                    for k,tr0,te0 in folds:
                        w=weights(z,tr0,blocks);fold_id[te0]=k
                        for m0,model in enumerate(modelnames):
                            p0,b=fit(ZZ[model],y,tr0,te0,w,lam);pp[m0,te0]=p0
                            if model=="WJ":
                                signs["W"].append(float(b[len(bases["WJ"])-2]));signs["B"].append(float(b[len(bases["WJ"])-1]))
                    req(np.isfinite(pp),"prediction finite")
                    loss=(pp-y[None,:])**2;ae=np.abs(pp-y[None,:])
                    info=dict(threshold=threshold,design=name,domain=domain,outcome=outcome,lam=lam,cells=len(z),regions=len(eligible))
                    for j,model in enumerate(modelnames):
                        mse,mae,bb,cc=agg_loss(z,blocks,loss[j],ae[j]);scorerows.append(info|dict(model=model,baseline=None,mse=mse,mae=mae))
                    for model,baseline in compare:
                        j=modelnames.index(model);k=modelnames.index(baseline)
                        gain=loss[k]-loss[j];d0,_,bb,cc=agg_loss(z,blocks,gain,np.abs(gain))
                        b0,_,_,_=agg_loss(z,blocks,loss[k],ae[k]);mse=b0-d0
                        fg=[]
                        for fold,tr0,te0 in folds:
                            wt=weights(z,te0,blocks);fg.append(float(wt@gain[te0]))
                        rg=cc.loss.to_numpy();loo=(rg.sum()-rg)/(len(rg)-1)
                        scorerows.append(info|dict(model=model,baseline=baseline,mse=mse,mae=None,baseline_mse=b0,gain=d0,relative_gain=d0/b0 if b0>1e-14 else None,positive_folds=int(np.sum(np.array(fg)>1e-12)),folds=len(fg),positive_blocks=int((bb.loss>1e-12).sum()),blocks=len(bb),positive_regions=int((rg>1e-12).sum()),loo_region_min=float(loo.min()),region_gains=dict(zip(cc.region,rg.tolist()))))
                    coefrows.append(info|dict(W_positive=int(np.sum(np.array(signs["W"])>1e-12)),B_positive=int(np.sum(np.array(signs["B"])>1e-12)),folds=len(folds),W_mean=float(np.mean(signs["W"])),B_mean=float(np.mean(signs["B"]))))
                    # Save cell predictions for primary rho/replay (other settings summarized in scores).
                    if threshold==8 and lam==.1 and outcome=="regional_residual":
                        for i0,row in enumerate(z.itertuples()):
                            predrows.append(info|dict(cell=int(row.cell),region=row.region,block=blocks[i0],fold=fold_id[i0],actual=float(y[i0]),**{m:float(pp[j,i0]) for j,m in enumerate(modelnames)}))
                    # Cross-fitted association using same baseline design, no tuning. Only primary ridge and residual response.
                    if lam==.1 and outcome=="regional_residual":
                        for feat in ["W","B"]:
                            vx=z[feat].to_numpy();pv=np.empty(len(z))
                            for _,tr0,te0 in folds:pv[te0]=fit(ZZ["C"],vx,tr0,te0,weights(z,tr0,blocks),lam)[0]
                            for reg in eligible:
                                use=z.region.eq(reg).to_numpy()
                                corrrows.append(info|dict(feature=feat,region=reg,raw_rho=safe_rho(vx[use],y[use]),crossfit_rho=safe_rho(vx[use]-pv[use],y[use]-pp[modelnames.index("C"),use])))
        print("FD34 design complete",threshold,name,len(z),flush=True)
S=pd.DataFrame(scorerows);S.to_csv(OUT/"scores.csv",index=False);pd.DataFrame(predrows).to_csv(OUT/"primary_predictions.csv",index=False);pd.DataFrame(coefrows).to_csv(OUT/"coefficient_summary.csv",index=False);CR=pd.DataFrame(corrrows);CR.to_csv(OUT/"correlations.csv",index=False);pd.DataFrame(support).to_csv(OUT/"support.csv",index=False)
def clean(x):return json.loads(x.to_json(orient="records"))
def decision(domain):
    if not len(S):return False
    a=S[(S.domain==domain)&(S.outcome=="regional_residual")&(S.model=="WJ")&S.baseline.isin(["C","N"])]
    p=a[(a.threshold==8)&(a.lam==.1)]
    if len(p)!=6 or not (p.gain>0).all():return False
    sp=p[p.design.str.startswith("spatial")];re=p[p.design.str.startswith("region")]
    robust=(sp.positive_folds>=4).all() and (sp.positive_blocks/sp.blocks>=.6).all() and (re.positive_regions>=4).all() and (p.loo_region_min>0).all()
    return bool(robust and len(a)==54 and (a.gain>0).all())
# compact JSON; exact rows remain CSV.
primary=S.query("threshold==8 and outcome=='regional_residual' and lam==.1 and baseline in ['C','N','W','J']") if len(S) else S
sens=[]
if len(S):
 for (domain,outcome,model,baseline),z0 in S[S.baseline.notna()].groupby(["domain","outcome","model","baseline"]):
    if model!="WJ":continue
    sens.append(dict(domain=domain,outcome=outcome,model=model,baseline=baseline,rows=len(z0),positive=int((z0.gain>1e-12).sum()),min_relative_gain=float(z0.relative_gain.min()) if z0.relative_gain.notna().any() else None,max_relative_gain=float(z0.relative_gain.max()) if z0.relative_gain.notna().any() else None))
r0=f.groupby("region").agg(cells=("cell","size"),native=("native_cells","sum"),W=("W","mean"),B=("B","mean"),Wv=("Wv","mean"),Bv=("Bv","mean"),mean_singleton=("singleton_fraction","mean"),mean_coverage=("coverage","mean")).reset_index()
res=dict(status="COMPLETE_DIRECT_MAPPED_FD_NO_HEIGHT_MODEL",nominal_species=len(cn),active_species=int(active.sum()),cells=len(f),native_profiles=int(f.native_cells.sum()),checks=checks,max_error=maxerr,regional_profile_summary=clean(r0),regional_pools=poolrows,support=support,primary=clean(primary),sensitivity=sens,correlations=clean(CR.query("threshold==8 and design=='spatial_5'")) if len(CR) else [],gate={d:decision(d) for d in domains},score_rows=len(S),prediction_rows=len(predrows),limits="Potential mapped composition, not observed abundance or heights. Native mean-PAVD profile entropy and JS, not habitat volume. No causal partition or calibrated ecology.")
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("FD34_RESULT "+json.dumps(res,allow_nan=False),flush=True)
