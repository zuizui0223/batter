"""B58B outcome-blind support preparation and fixed H1/H2 scoring.
Usage: python stage_b58b_score.py ROOT OUT prepare|score|selftest
Score requires completed MODIS receipt and immutable prepared support plan.
"""
import collections, hashlib, io, json, math, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

ROOT,OUT=map(Path,sys.argv[1:3]); OUT.mkdir(parents=True,exist_ok=True)
MODE=sys.argv[3]; SEED=20261206; NBOOT=1999; NNULL=1999
STRATA=["A","Ar","G","S"]
REGIONS=["Europe","North_America","East_Asia","South_America","Africa","Australasia"]
F="within_entropy"; J="between_js"; H="horizontal_entropy"
BASE=["RH98","cover","log1p_PAI","mean_foliage_height","log_integrated_pavd","log_native_count",
      "land_fraction","land_area_m2","bio1","bio4","bio5","bio6","bio12","bio15",
      "npp","forest_fraction","x","y","abs_latitude"]
ADDED=[J,H,F]; DES=BASE+ADDED
BREADTH=DES+["log_all_richness","log_known_richness","known_coverage"]
AUDIT_PIN="334c44dfb3d0f0199d8429826347eb33890a30f41dd064f806758ccf755ebe6c"
B55_BLOB="00f6df7d4ce397914da189aee0b7ae0585417b61"
def sha(b):return hashlib.sha256(b).hexdigest()
def require(ok,msg):
    if not bool(ok):raise ValueError(msg)
def dump(p,x):
    p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def finite(x):return np.isfinite(np.asarray(x)).all()
def unarchive(p,pin,names):
    b=p.read_bytes()
    require(sha(b)==pin,p.name+" hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        require(z.testzip() is None,p.name+" CRC")
        result={}
        for name in names:
            matches=[n for n in z.namelist() if n.endswith(name)]
            require(len(matches)==1,"unique "+name)
            result[name]=z.read(matches[0])
        return result
def blocks(d,g):
    return d.row.to_numpy(int)//g*1000+d.col.to_numpy(int)//g
def weight(d,g=5):
    _,i,k=np.unique(blocks(d,g),return_inverse=True,return_counts=True)
    return 1/(len(k)*k[i])
def moments(x,w):
    m=w@x; s=np.sqrt(np.maximum(w@((x-m)**2),0.))
    return m,s
def clean(d,cols,w,required=(F,J,H)):
    x=d[cols].to_numpy(float); require(finite(x),"finite design")
    mu,sd=moments(x,w); keep=[]; removed=[];zs=[]
    for j,name in enumerate(cols):
        if sd[j]<=1e-12:
            removed.append([name,"constant"]);continue
        z=(x[:,j]-mu[j])/sd[j]
        hit=next((cols[k] for k,v in zip(keep,zs) if min(np.max(abs(z-v)),np.max(abs(z+v)))<=1e-12),None)
        if hit is not None:removed.append([name,"affine_duplicate:"+hit]);continue
        keep.append(j);zs.append(z)
    names=[cols[j] for j in keep]
    if not keep:return {"status":"STOP","reason":"no design","columns":names,"removed":removed}
    A=np.c_[np.ones(len(d)),np.column_stack(zs)]
    aw=A*np.sqrt(w)[:,None];sing=np.linalg.svd(aw,compute_uv=False)
    rank=int(np.linalg.matrix_rank(aw))
    ok=rank==A.shape[1] and all(n in names for n in required)
    return {"status":"PASS" if ok else "STOP","columns":names,"removed":removed,"rank":rank,
            "design_columns":A.shape[1],"condition_number":float(sing[0]/sing[-1]) if sing[-1]>0 else None,
            "reason":None if ok else "rank deficiency or required term absent"}
def spatial_admission(d):
    return len(d)>=100 and len(np.unique(blocks(d,5)))>=10 and len(np.unique(blocks(d,10)))>=8
def regime(d,cols,g=5):
    s={}
    for r in REGIONS:
        a=d[d.region==r].copy()
        z={"parents":len(a),"blocks5":len(np.unique(blocks(a,5))),"blocks10":len(np.unique(blocks(a,10))),
           "parent_ids":a.parent_id.astype(int).tolist()}
        if not spatial_admission(a):
            z.update(status="STOP",reason="regional support")
        else:z.update(clean(a,cols,weight(a,g)))
        s[r]=z
    return s
def support_regions(s):return [r for r in REGIONS if s[r]["status"]=="PASS"]
def load_sources():
    # The complete aggregation archive is supplied together with its independently
    # recorded outer SHA256; require exact source receipt and environment CSV pin.
    outer=(ROOT/"full_modis.sha256").read_text().strip()
    require(len(outer)==64,"full MODIS artifact pin")
    raw=unarchive(ROOT/"full_modis.zip",outer,["full_modis_receipt.json","environment_full_modis.csv"])
    receipt=json.loads(raw["full_modis_receipt.json"])
    require(receipt["stage"]=="B58A full MODIS" and receipt["status"]=="PASS" and receipt["effect_scoring"] is False,"full MODIS gate")
    require(len(receipt["source_shards"])==12 and all(x["status"]=="PASS" for x in receipt["source_shards"]),"all shards")
    require(sha(raw["environment_full_modis.csv"])==receipt["environment_sha256"],"environment member hash")
    d=pd.read_csv(io.BytesIO(raw["environment_full_modis.csv"])).sort_values("parent_id").reset_index(drop=True)
    require(len(d)==3825 and d.parent_id.is_unique,"exact environment roster")
    audit=unarchive(ROOT/"audit.zip",AUDIT_PIN,["source_audit.json","environment_parent_pre_modis.csv","mapped_richness_separate.csv"])
    e=pd.read_csv(io.BytesIO(audit["environment_parent_pre_modis.csv"]))
    e=e[e.pre_modis_support].sort_values("parent_id")
    require(np.array_equal(d.parent_id,e.parent_id),"full environment exact support")
    for k in ["row","col","native_count","within_entropy","between_js","RH98","x","y","abs_latitude"]:
        require(np.allclose(d[k],e[k],rtol=1e-12,atol=1e-10),"environment replay "+k)
    require(np.array_equal(d.region,e.region),"region replay")
    # Reuse only the original pinned B55 loader, NOT its analysis.
    p=Path(__file__).with_name("stage_b55_global_lineage_turnover.py")
    b=p.read_bytes();require(hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==B55_BLOB,"B55 loader pin")
    head,sep,_=b.decode().partition("# all native coarse range cells")
    require(bool(sep),"loader boundary")
    env={"__name__":"b58_source_loader"}
    # B55 accepts input/output CLI paths; its prefix stops before all effects.
    exec(compile(head,str(p),"exec"),env)
    names,fam,gen,M0,Z0,known,nos,exact=(env[k] for k in ["names","fam","gen","M0","Z0","known","nos","exact"])
    require(int(known.sum())==1035 and M0.shape==(1141,51120),"source roster")
    M=sparse.csr_matrix(M0[:,d.parent_id.to_numpy(int)].T.astype(np.float64))
    richness=np.asarray(M.sum(1)).ravel().astype(int)
    rr=pd.read_csv(io.BytesIO(audit["mapped_richness_separate.csv"])).set_index("parent_id")
    require(np.array_equal(rr.loc[d.parent_id,"mapped_richness"],richness),"independent B58 richness replay")
    label=np.full(len(names),-1,dtype=int)
    label[known]=Z0[known].reshape(-1,4,3).sum(2).argmax(1)
    require(np.allclose(Z0[known].sum(1),1),"strategy profiles")
    d["richness"]=richness
    d["log_all_richness"]=np.log1p(richness)
    d["horizontal_entropy"]=d.lc_entropy
    d["forest_fraction"]=d.lc_forest_fraction
    d["npp"]=d.npp_mean_2019_2021
    pins={"full_modis_archive":outer,"environment":receipt["environment_sha256"],"range_loader":B55_BLOB,
          "range_archive":sha((ROOT/"b54.zip").read_bytes()),"combine_reported":sha((ROOT/"combine_reported.csv").read_bytes()),
          "combine_sources":sha((ROOT/"combine_sources.csv").read_bytes()),"taxonomy":sha((ROOT/"taxonomy.csv").read_bytes()),
          "audit":AUDIT_PIN}
    return d,M,names,fam,gen,Z0,label,known,nos,exact,pins
def composition(d,M,Z0,label,known):
    n=np.asarray(M[:,known].sum(1)).ravel().astype(int)
    counts=np.column_stack([np.asarray(M[:,known&(label==j)].sum(1)).ravel().astype(int) for j in range(4)])
    require(np.array_equal(counts.sum(1),n),"category closure")
    require((n<=d.richness.to_numpy()).all(),"known subset")
    cov=np.divide(n,d.richness.to_numpy(),out=np.zeros(len(n)),where=d.richness.to_numpy()>0)
    den=n*(n-1);breadth=np.divide(den-(counts*(counts-1)).sum(1),den,out=np.zeros(len(n),float),where=den>0)
    require(((breadth>=-1e-12)&(breadth<=1+1e-12)).all(),"breadth bounds")
    d=d.copy();d["known_richness"]=n;d["unknown_richness"]=d.richness-n;d["known_coverage"]=cov
    d["log_known_richness"]=np.log(np.maximum(n,1));d["breadth"]=np.where(n>=2,breadth,np.nan)
    for j,k in enumerate(STRATA):d["count_"+k]=counts[:,j]
    P=np.divide(counts,n[:,None],out=np.zeros_like(counts,dtype=float),where=n[:,None]>0)
    lp=np.zeros_like(P);np.log(P,out=lp,where=P>0);d["stratum_entropy"]=np.where(n>0,-(P*lp).sum(1),np.nan)
    z=Z0[known];m=M[:,known];mu=(m@z)/np.maximum(n,1)[:,None]
    q=2*((m@(z*z).sum(1))/np.maximum(n,1)-(mu*mu).sum(1))/12
    d["joint_rao_Q"]=np.where(n>0,np.maximum(0,q),np.nan)
    return d
def variants(d,known,nos,exact):
    core=d.modis_primary.astype(bool).to_numpy()
    variants=[("primary",core,5,known,.8),
       ("block10",core,10,known,.8),
       ("native20",core&(d.native_count.to_numpy()>=20),5,known,.8),
       ("mask95",d.modis_mask95.astype(bool).to_numpy(),5,known,.8),
       ("strict_qc",d.modis_strict_qc.astype(bool).to_numpy(),5,known,.8),
       ("coverage50",core,5,known,.5),
       ("coverage90",core,5,known,.9),
       ("exact_iucn",core,5,known&exact,.8),
       ("no_split",core,5,known&nos,.8)]
    return variants
def make_plan(data):
    d,M,names,fam,gen,Z0,label,known,nos,exact,pins=data
    plan={"stage":"B58B support freeze","effect_scoring":False,"pins":pins,
          "range_species":len(names),"classified_species":int(known.sum()),
          "pending":["native5 requires added MODIS parents","full containment needs recalculated GEDI covariates",
                     "Jung and Crane secondary domains","MDD map sensitivity","H3 calibrated heights"],"arms":{}}
    frames={}
    for arm,mask,g,k,cov in variants(d,known,nos,exact):
        dd=composition(d,M,Z0,label,k)
        if arm=="strict_qc":
            dd["horizontal_entropy"]=dd.lc_strict_entropy
            dd["forest_fraction"]=dd.lc_strict_forest_fraction
            dd["npp"]=dd.npp_strict_mean_2019_2021
        a=dd[mask].copy();b=a[(a.known_richness>=5)&(a.known_coverage>=cov)].copy()
        h1=regime(a,DES,g);h2=regime(b,BREADTH,g)
        # Category models share the H2 breadth roster, use base predictors only.
        cat=regime(b[b.region.isin(support_regions(h2))],DES,g)
        h1match=regime(b[b.region.isin(support_regions(h2))],DES,g)
        plan["arms"][arm]={"grain":g,"known_coverage_threshold":cov,"known_source_taxa":int(k.sum()),
          "h1":h1,"h2":h2,"category":cat,"h1_matched_h2":h1match}
        frames[arm]=(a,b,k,g)
    return plan,frames
def fit(d,y,cols,g=5):
    w=weight(d,g);x=d[cols].to_numpy(float);y=np.asarray(y,float)
    require(finite(x) and finite(y),"finite fit")
    xm,xs=moments(x,w);ym,ys=moments(y,w)
    if ys<=1e-12:return None
    if np.any(xs<=1e-12):return None
    A=np.c_[np.ones(len(d)),(x-xm)/xs]
    Aw=A*np.sqrt(w)[:,None]
    if np.linalg.matrix_rank(Aw)!=A.shape[1]:return None
    coef=np.linalg.lstsq(Aw,(y-ym)/ys*np.sqrt(w),rcond=None)[0]
    pred=A@coef
    return {"std":dict(zip(cols,coef[1:].tolist())),"raw":dict(zip(cols,(coef[1:]*ys/xs).tolist())),
        "r2":float(1-w@((y-ym)/ys-pred)**2),"n":len(d)}
def boot_region(d,y,cols,g,draws=NBOOT):
    # Weighted moments of the fixed standardized design, one sufficient-statistic
    # matrix per spatial block. Refit and restandardize both axes in each draw.
    w=weight(d,g);x=d[cols].to_numpy(float);y=np.asarray(y,float)
    xm,xs=moments(x,w);ym,ys=moments(y,w)
    if ys<=1e-12 or np.any(xs<=1e-12):return np.full(draws,np.nan)
    a=np.c_[np.ones(len(d)),(x-xm)/xs,(y-ym)/ys]
    ids,inv=np.unique(blocks(d,10),return_inverse=True)
    mats=np.stack([a[inv==j].T@(w[inv==j,None]*a[inv==j]) for j in range(len(ids))])
    rng=np.random.default_rng(np.random.SeedSequence([SEED,REGIONS.index(d.region.iloc[0])]))
    counts=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=draws)
    zz=np.einsum("bi,ijk->bjk",counts,mats)
    zz=zz/zz[:,0,0,None,None]
    mu=zz[:,0,1:];cov=zz[:,1:,1:]-mu[:,:,None]*mu[:,None,:]
    X=cov[:,:-1,:-1];Y=cov[:,:-1,-1];sd=np.sqrt(np.maximum(np.diagonal(cov,axis1=1,axis2=2),0))
    j=cols.index(F);out=np.full(draws,np.nan)
    for b in range(draws):
        if np.any(sd[b]<=1e-12):continue
        # Same numerical rank criterion as weighted design, via Gram eigenvalues.
        eig=np.linalg.eigvalsh(X[b]);tol=(max(len(d),len(cols)+1)*np.finfo(float).eps)**2*max(1.,eig[-1])
        if eig[0]<=max(tol,eig[-1]*1e-13):
            # Direct row-level SVD handles cancellation in the sufficient-statistic matrix.
            wb=w*counts[b,inv]; keep=wb>0
            xb=x[keep];yb=y[keep];wb=wb[keep]/wb[keep].sum()
            bm,bs=moments(xb,wb);by,sy=moments(yb,wb)
            if sy<=1e-12 or np.any(bs<=1e-12):continue
            Ab=np.c_[np.ones(len(xb)),(xb-bm)/bs]*np.sqrt(wb)[:,None]
            if np.linalg.matrix_rank(Ab)!=Ab.shape[1]:continue
            out[b]=np.linalg.lstsq(Ab,(yb-by)/sy*np.sqrt(wb),rcond=None)[0][j+1]
            continue
        try:out[b]=np.linalg.solve(X[b],Y[b])[j]*sd[b,j]/sd[b,-1]
        except np.linalg.LinAlgError:continue
    return out
def interval(v):
    v=np.asarray(v);q=v[np.isfinite(v)]
    if len(q)<.95*len(v):return {"valid":len(q),"draws":len(v),"ci95":None,"tail_two_sided":None}
    p=min(1.,2*min((1+(q<=0).sum())/(len(q)+1),(1+(q>=0).sum())/(len(q)+1)))
    return {"valid":len(q),"draws":len(v),"ci95":np.quantile(q,[.025,.975]).tolist(),"tail_two_sided":float(p)}
def combine_effect(d,info,ycol,grain=5,bootstrap=True):
    regs={};draw=[]
    for r in support_regions(info):
        a=d[d.region==r];y=a[ycol].to_numpy(float);cols=info[r]["columns"]
        v=fit(a,y,cols,grain)
        if v is None:
            regs[r]={"status":"STOP","reason":"constant response or rank"};continue
        regs[r]={"status":"PASS",**v,"F":v["std"][F],"F_raw":v["raw"][F]}
        if bootstrap:
            q=boot_region(a,y,cols,grain);draw.append(q)
            regs[r]["bootstrap"]=interval(q)
    passed=[r for r in regs if regs[r]["status"]=="PASS"]
    v=np.array([regs[r]["F"] for r in passed]);raw=np.array([regs[r]["F_raw"] for r in passed])
    if not len(v):return {"status":"STOP","regions":regs},None
    out={"status":"PASS" if len(passed)>=4 and len(passed)==len(support_regions(info)) else "SUPPORT_STOP",
        "regions":regs,"mean_F":float(v.mean()),"mean_raw_F":float(raw.mean()),"positive_regions":int((v>0).sum()),
        "omit_region":{r:float(np.delete(v,j).mean()) for j,r in enumerate(passed)} if len(v)>1 else {}}
    q=np.mean(np.stack(draw),axis=0) if draw else None
    if q is not None:out["bootstrap"]=interval(q)
    return out,q
def ridge_predict(X,Y,test,w,pen=.05):
    mu,sd=moments(X,w);ym,ys=moments(Y,w)
    if ys<=1e-12:return None
    keep=sd>1e-12
    A=np.c_[np.ones(len(Y)),(X[:,keep]-mu[keep])/sd[keep]]
    B=np.c_[np.ones(len(test)),(test[:,keep]-mu[keep])/sd[keep]]
    reg=np.r_[0,np.full(keep.sum(),pen)]
    coef=np.linalg.solve(A.T@(w[:,None]*A)+np.diag(reg),A.T@(w*(Y-ym)/ys))
    return B@coef,ym,ys
def designs(cols):
    c=[n for n in cols if n not in ADDED]
    return {"M0":c,"M1":c+[n for n in [J,H] if n in cols],"M2":cols,"M0F":c+[F]}
def blocked_cv(d,info,ycol):
    reg={};folds=[]
    for r in support_regions(info):
        a=d[d.region==r].reset_index(drop=True); y=a[ycol].to_numpy(float)
        bid=blocks(a,10);r5=a.row.to_numpy()//5;c5=a.col.to_numpy()//5
        ms=designs(info[r]["columns"]);covered=0;loc=[]
        for b in np.unique(bid):
            br,bc=int(b)//1000,int(b)%1000
            te=bid==b
            rlo,rhi=2*br,2*br+1;clo,chi=2*bc,2*bc+1
            buffer=(((r5==rlo-1)|(r5==rhi+1))&(c5>=clo)&(c5<=chi))|(((c5==clo-1)|(c5==chi+1))&(r5>=rlo)&(r5<=rhi))
            tr=~(te|buffer)
            if tr.sum()<100 or len(np.unique(bid[tr]))<5:continue
            wt=weight(a[tr],5);we=weight(a[te],5);loss={}
            for key,cols in ms.items():
                x=a[cols].to_numpy(float)
                v=ridge_predict(x[tr],y[tr],x[te],wt)
                if v is None:break
                p,mu,sd=v;loss[key]=float(we@(((y[te]-mu)/sd-p)**2))
            if len(loss)!=4:continue
            require(not set(bid[tr])&set(bid[te]),"holdout disjoint")
            covered+=int(te.sum())
            row={"region":r,"block":int(b),"test":int(te.sum()),"train":int(tr.sum()),**loss,"gain":loss["M1"]-loss["M2"]}
            loc.append(row);folds.append(row)
        reg[r]={"parents":len(a),"covered":covered,"retention":covered/len(a),"blocks":len(loc),
                "gain":float(np.mean([v["gain"] for v in loc])) if loc else None,
                "loss":{k:float(np.mean([v[k] for v in loc])) for k in ms} if loc else {}}
    valid=[v["gain"] for v in reg.values() if v["gain"] is not None and v["retention"]>=.8]
    return {"regions":reg,"mean_gain":float(np.mean(valid)) if valid else None,
            "positive_regions":sum(v>0 for v in valid),"valid_regions":len(valid),"folds":folds}
def leave_region_out(d,info,ycol):
    # Descriptive pooled continuous-predictor transfer; no region indicators.
    rr=support_regions(info)
    if len(rr)<4:return {"status":"SUPPORT_STOP"}
    dd=d[d.region.isin(rr)].copy(); rows=[]
    for held in rr:
        train=dd[dd.region!=held];test=dd[dd.region==held]
        w=np.zeros(len(train))
        for r in rr:
            if r==held:continue
            z=train.region.to_numpy()==r;w[z]=weight(train[z],5)/(len(rr)-1)
        # Only exact duplicates/constants in train are removed; no outcome-based selection.
        design=clean(train,DES,w)
        if design["status"]!="PASS":
            rows.append({"region":held,"status":"STOP","design":design});continue
        models=designs(design["columns"]); y=train[ycol].to_numpy(float); q=test[ycol].to_numpy(float);we=weight(test,5);loss={}
        for key,cols in models.items():
            v=ridge_predict(train[cols].to_numpy(float),y,test[cols].to_numpy(float),w)
            if v is None:break
            p,m,s=v;loss[key]=float(we@(((q-m)/s-p)**2))
        if len(loss)!=4:rows.append({"region":held,"status":"STOP"});continue
        rows.append({"region":held,"status":"PASS","gain":loss["M1"]-loss["M2"],**loss})
    valid=[v["gain"] for v in rows if v["status"]=="PASS"]
    return {"status":"PASS" if len(valid)==len(rr) else "SUPPORT_STOP","regions":rows,"mean_gain":float(np.mean(valid)) if valid else None}

def model_fits(d,info,ycol):
    out={}
    for r in support_regions(info):
        a=d[d.region==r]
        out[r]={k:fit(a,a[ycol],cols) for k,cols in designs(info[r]["columns"]).items()}
    return out

def neighborhood(d,info,ycol):
    result={}
    for r in support_regions(info):
        a=d[d.region==r].copy();cols=info[r]["columns"];w=weight(a,5)
        x=a[cols].to_numpy(float);y=a[ycol].to_numpy(float);bid=blocks(a,10)
        for b in np.unique(bid):
            k=bid==b;v=w[k]/w[k].sum()
            x[k]-=v@x[k];y[k]-=v@y[k]
        a[cols]=x
        c=clean(a,cols,w,required=(F,))
        result[r]=fit(a,y,c["columns"],5) if c["status"]=="PASS" else c
    return result
def family_counts(d,info,M,fam,parent_index):
    ans={}
    for r in support_regions(info):
        a=d[d.region==r].copy();mat=M[[parent_index[int(v)] for v in a.parent_id]]
        cols=info[r]["columns"]; rr={}
        other=np.zeros(len(a))
        for name in sorted(set(fam)):
            n=np.asarray(mat[:,fam==name].sum(1)).ravel()
            if (n>0).mean()>=.05:rr[name]=fit(a,np.log1p(n),cols)
            else:other+=n
        rr["other_families_pooled"]=fit(a,np.log1p(other),cols)
        ans[r]=rr
    return ans
def restricted_null(d,info,M,labels,known,groups,parent_index,grain=5):
    vals=[];details={}
    for r in support_regions(info):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,REGIONS.index(r)]))
        a=d[d.region==r].copy();cols=info[r]["columns"];w=weight(a,grain)
        mat=M[[parent_index[int(v)] for v in a.parent_id]][:,known].tocsr()
        active=np.asarray(mat.sum(0)).ravel()>0
        mat=mat[:,active]; lab=labels[known][active];grp=groups[known][active]
        n=np.asarray(mat.sum(1)).ravel()
        pools=[np.flatnonzero(grp==k) for k in sorted(set(grp))]
        pools=[p for p in pools if len(set(lab[p]))>1]
        x=a[cols].to_numpy(float);mu,sd=moments(x,w)
        A=np.c_[np.ones(len(a)),(x-mu)/sd]; Aw=A*np.sqrt(w)[:,None]
        L=np.linalg.pinv(Aw)[cols.index(F)+1]*np.sqrt(w)
        require((n>=5).all(),"null fixed known support")
        denom=n*(n-1);y=a.breadth.to_numpy()
        def value(y):
            ym,ys=moments(y,w)
            return float(L@y/ys) if ys>1e-12 else np.nan
        obs=value(y)
        direct=fit(a,y,cols,grain)
        if direct is None:
            return {"status":"STOP","reason":"constant observed breadth or rank","region":r,"regions":details},None
        require(np.isclose(obs,direct["std"][F],rtol=1e-7,atol=1e-9),"null observed replay")
        scores=[];seen=set()
        for start in range(0,NNULL,32):
            k=min(32,NNULL-start);z=np.tile(lab[:,None],(1,k))
            for j in range(k):
                for p in pools:z[p,j]=lab[rng.permutation(p)]
                seen.add(sha(z[:,j].astype(np.int8).tobytes()))
                require(np.array_equal(np.bincount(z[:,j],minlength=4),np.bincount(lab,minlength=4)),"label counts")
            counts=np.stack([mat@(z==v).astype(float) for v in range(4)],axis=2)
            y=1-(counts*(counts-1)).sum(2)/denom[:,None]
            mu=w@y;sd=np.sqrt(np.maximum(w@((y-mu)**2),0))
            slopes=np.divide(L@y,sd,out=np.full(k,np.nan),where=sd>1e-12)
            scores.extend(slopes.tolist())
        q=np.asarray(scores);vals.append(q)
        details[r]={"observed":obs,"active_taxa":len(lab),"movable_taxa":sum(map(len,pools)),
                    "distinct_draws":len(seen),"valid_draws":int(np.isfinite(q).sum()),
                    "null_sd":float(np.nanstd(q)) if np.isfinite(q).any() else None,
                    "degenerate":len(seen)<2 or not np.isfinite(q).all() or np.nanstd(q)<=1e-12}
    if not vals:return {"status":"STOP","regions":details},None
    a=np.mean(vals,axis=0);obs=float(np.mean([v["observed"] for v in details.values()]))
    ok=np.isfinite(a).all() and np.std(a)>1e-12 and all(not v["degenerate"] for v in details.values())
    return {"status":"PASS" if ok else "DEGENERATE","regions":details,"observed":obs,
            "null_mean":float(np.mean(a)) if np.isfinite(a).all() else None,
            "null_ci95":np.quantile(a,[.025,.975]).tolist() if np.isfinite(a).all() else None,
            "upper_rank":float((1+(a>=obs).sum())/(NNULL+1)) if ok else None},a
def holm(p):
    valid=sorted([(v,k) for k,v in p.items() if v is not None]);out={k:None for k in p};prev=0.
    for j,(v,k) in enumerate(valid):
        prev=max(prev,min(1.,v*(len(p)-j)));out[k]=prev
    return out
def selftest():
    rng=np.random.default_rng(17)
    # 24 10x10 blocks, 12 cells per block, two regions; four predictors.
    rows=[]
    for bi in range(24):
        for j in range(12):
            row=(bi//6)*10+j//4; col=(bi%6)*10+j%4
            rows.append((row,col))
    d=pd.DataFrame(rows,columns=["row","col"])
    d["region"]="Europe";d["parent_id"]=np.arange(len(d))
    for c in ["base",F,J,H]:d[c]=rng.normal(size=len(d))
    d["base_duplicate"]=d.base*100.
    d["outcome"]=.9*d[F]-.4*d[H]+rng.normal(0,.4,len(d))
    d["constant"]=1.
    cols=["base","base_duplicate","constant",J,H,F]
    info=regime(d,cols)
    require(info["Europe"]["status"]=="PASS","synthetic support")
    require(info["Europe"]["columns"]==["base",J,H,F],"synthetic duplicate/constant rule")
    f=fit(d,d.outcome,info["Europe"]["columns"]);require(f["std"][F]>.7,"synthetic positive effect")
    q=boot_region(d,d.outcome,info["Europe"]["columns"],5,199)
    require(interval(q)["ci95"][0]>0,"synthetic bootstrap")
    cv=blocked_cv(d,info,"outcome");require(cv["mean_gain"]>0 and cv["regions"]["Europe"]["retention"]==1.,"synthetic spatial CV")
    # Exact distinct-species breadth and zero richness handling.
    mat=sparse.csr_matrix(np.array([[1,1,1,0],[0,0,0,0],[1,1,0,1]],float))
    labels=np.array([0,0,1,2]);known=np.array([1,1,1,1],bool)
    z=np.zeros((4,12));z[np.arange(4),labels*3]=1
    e=pd.DataFrame({"richness":[3,0,3]});e=composition(e,mat,z,labels,known)
    require(np.isclose(e.breadth.iloc[0],2/3) and np.isnan(e.breadth.iloc[1]) and np.isclose(e.breadth.iloc[2],2/3),"synthetic breadth")
    require(holm({"a":.01,"b":.04,"c":.02,"d":None})=={"a":.04,"b":.08,"c":.06,"d":None},"Holm")
    # Direct bootstrap replay for one draw, using the identical block multiplicities.
    w=weight(d,5);ids,inv=np.unique(blocks(d,10),return_inverse=True)
    rr=np.random.default_rng(np.random.SeedSequence([SEED,0]))
    cnt=rr.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=199)[0]
    wb=w*cnt[inv];mask=wb>0;wb=wb[mask]/wb[mask].sum()
    cc=info["Europe"]["columns"];xx=d.loc[mask,cc].to_numpy(float);yy=d.loc[mask,"outcome"].to_numpy()
    xm,xs=moments(xx,wb);ym,ys=moments(yy,wb)
    A=np.c_[np.ones(len(yy)),(xx-xm)/xs]*np.sqrt(wb)[:,None]
    direct=np.linalg.lstsq(A,(yy-ym)/ys*np.sqrt(wb),rcond=None)[0][cc.index(F)+1]
    require(np.isclose(q[0],direct,rtol=1e-9,atol=1e-10),"bootstrap sufficient statistics replay")
    dump(OUT/"selftest.json",{"status":"PASS","empirical":False,"slope":f["std"][F],
         "bootstrap":interval(q),"cv_gain":cv["mean_gain"],"tests":["design","WLS","bootstrap","blocked CV","breadth","Holm"]})
    print("B58B_SELFTEST_PASS",flush=True)
def score(data,plan,frames):
    d,M,names,fam,gen,Z0,labels,known,nos,exact,pins=data
    ix={int(p):j for j,p in enumerate(d.parent_id)}
    result={"stage":"B58B H1/H2","support_plan_sha256":sha((ROOT/"support_plan.json").read_bytes()),
            "pending":plan["pending"],"arms":{}}
    for arm,(a,b,k,grain) in frames.items():
        z=plan["arms"][arm]
        h1,q=combine_effect(a,z["h1"],"log_all_richness",grain)
        h2,p=combine_effect(b,z["h2"],"breadth",grain)
        match,_=combine_effect(b,z["h1_matched_h2"],"log_all_richness",grain,False)
        ans={"h1":h1,"h2":h2,"h1_matched_h2":match}
        for name,v in [("h1",q),("h2",p)]:
            if v is not None:pd.DataFrame({"draw":np.arange(len(v)),"slope":v}).to_csv(OUT/f"{arm}_{name}_bootstrap.csv",index=False)
        if arm=="primary":
            ans["h1_cv"]=blocked_cv(a,z["h1"],"log_all_richness")
            ans["h1_leave_region_out"]=leave_region_out(a,z["h1"],"log_all_richness")
            ans["h1_model_fits"]=model_fits(a,z["h1"],"log_all_richness")
            ans["h1_neighborhood"]=neighborhood(a,z["h1"],"log_all_richness")
            ans["family_counts"]=family_counts(a,z["h1"],M,fam,ix)
            category={};ps={}
            for s in STRATA:
                b["log_count_"+s]=np.log1p(b["count_"+s])
                c,v=combine_effect(b,z["category"],"log_count_"+s,grain)
                category[s]=c;ps[s]=c.get("bootstrap",{}).get("tail_two_sided")
                if v is not None:pd.DataFrame({"draw":np.arange(len(v)),"slope":v}).to_csv(OUT/f"category_{s}_bootstrap.csv",index=False)
            ans["categories"]=category;ans["category_holm"]=holm(ps)
            for key,groups in [("family",fam),("genus",gen)]:
                nn,v=restricted_null(b,z["h2"],M,labels,k,groups,ix,grain)
                ans["h2_"+key+"_null"]=nn
                if v is not None:pd.DataFrame({"draw":np.arange(len(v)),"slope":v}).to_csv(OUT/f"h2_{key}_null.csv",index=False)
            # Preserve every support row, including eight zero-map parents when eligible.
            a.to_csv(OUT/"h1_parent_results.csv",index=False);b.to_csv(OUT/"h2_parent_results.csv",index=False)
        result["arms"][arm]=ans
        print("B58B_ARM",arm,json.dumps({k:{"status":ans[k].get("status"),"mean_F":ans[k].get("mean_F")} for k in ["h1","h2"]}),flush=True)
    p=result["arms"]["primary"]
    def signs(x):
        return x.get("status")=="PASS" and x.get("mean_F",0)>0 and x.get("positive_regions",0)>=math.ceil(2*len(x.get("regions",{}))/3) and all(v>0 for v in x.get("omit_region",{}).values())
    def ci(x):
        q=x.get("bootstrap",{}).get("ci95");return q is not None and q[0]>0
    h1=p["h1"];h2=p["h2"];cv=p["h1_cv"];null=p["h2_family_null"];gn=p["h2_genus_null"]
    tests={
      "H1_primary_direction":signs(h1),"H1_primary_CI":ci(h1),
      "H1_supported_sensitivity_directions":all(v["h1"].get("mean_F",0)>0 for k,v in result["arms"].items() if k in ["block10","native20","mask95","strict_qc"] and v["h1"].get("status")=="PASS"),
      "H1_cv":cv["mean_gain"] is not None and cv["mean_gain"]>0 and cv["valid_regions"]==len(support_regions(plan["arms"]["primary"]["h1"])) and cv["positive_regions"]>=math.ceil(2*cv["valid_regions"]/3),
      "H2_primary_direction":signs(h2),"H2_primary_CI":ci(h2),
      "H2_family_null":null["status"]=="PASS" and null["upper_rank"]<=.05,
      "H2_genus_nondegenerate":gn["status"]=="PASS",
      "H2_block10":result["arms"]["block10"]["h2"].get("mean_F",0)>0,
      "H2_two_categories":sum(p["category_holm"][s] is not None and p["category_holm"][s]<=.05 and p["categories"][s].get("mean_F",0)>0 for s in STRATA)>=2}
    result["gates"]={"tests":tests,
        "H1_available_arms":all(v for k,v in tests.items() if k.startswith("H1")),
        "H1_complete":False,"H2_available_breadth":all(v for k,v in tests.items() if k.startswith("H2") and k!="H2_two_categories"),
        "combined_H1_H2_complete":False,"reason":"original native5/full-containment and map sensitivity pending"}
    dump(OUT/"result.json",result)
    print("B58B_GATES",json.dumps(result["gates"]),flush=True)
if __name__=="__main__":
    if MODE=="selftest":selftest()
    else:
        data=load_sources();plan,frames=make_plan(data)
        if MODE=="prepare":
            dump(OUT/"support_plan.json",plan)
            print("B58B_SUPPORT",json.dumps({a:{k:len(support_regions(x[k])) for k in ["h1","h2"]} for a,x in plan["arms"].items()}),flush=True)
        elif MODE=="score":
            b=(ROOT/"support_plan.json").read_bytes()
            require(sha(b)==(ROOT/"support_plan.sha256").read_text().strip(),"prepared support pin")
            require(json.loads(b)==plan,"exact support and rank replay")
            score(data,plan,frames)
        else:raise ValueError("mode")
