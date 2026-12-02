"""Original seasonal detection-rate macro comparison; not a static PAVD rescue."""
import calendar,collections,hashlib,io,itertools,json,math,re,subprocess,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from scipy import sparse
from scipy.sparse.linalg import lsqr
OUT=Path("monitoring_seasonal_results");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"456f74a42711833537a932112d32d5cb4c5de53f","source_commit":"15e2bf60d63aea0246fcec178ebd152b4164f367","scope":"within-detector seasonal difference in reported detection-night rates, forest landscape context","limits":["Reported monitoring nights include upstream imputation of zeros, not verified daily histories.","Published merged networks can contain overlapping data; dataset tokens are working source units.","Nominal coarse grid margin does not establish true location precision; forest-only landscape mean is not detector habitat.","Not true occupancy, actual altitude, causal migration, or individual movements."]}
MODELS=["N","H","B","V","T","VT"]
CONTRAST={"B_H":("B","H"),"V_B":("V","B"),"V_N":("V","N"),"V_VT":("V","VT"),"B_T":("B","T")}
NUM=["log_micHt","year","log_nE","log_nL","mE","mL","bio1","bio4","bio5","bio6","bio12","bio15","cover","logPAI","lat","lon","forest_cells","height"]
def sha(b):return hashlib.sha256(b.encode() if isinstance(b,str) else b).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("SEASONAL_STAGE",R["status"],flush=True)
def member(path,zh,name,mh):
    b=Path(path).read_bytes();need(sha(b)==zh,"archive hash")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        need(z.testzip() is None,"CRC");v=z.read(name);need(sha(v)==mh,"member hash")
    return v
def arr(b):
    with np.load(io.BytesIO(b),allow_pickle=False) as a:return {k:a[k].copy() for k in a.files}
def source():
    root=Path("batamp");need(subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD"]).decode().strip()==R["source_commit"],"source commit")
    R["source_files"]={}
    for fn,expected in {"ui/static/data/detectors.feather":(915034,"d7a8a122e47e2a116be975765760c8376a801b91"),"ui/static/data/spp_detections.feather":(2387282,"b293bacbd1c0eedf0be67231f982c6eb1fb41c47"),"analysis/README.md":None,"analysis/merge.py":None,"ui/src/config.js":None}.items():
        b=(root/fn).read_bytes();blob=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
        need(blob==subprocess.check_output(["git","-C",str(root),"rev-parse","HEAD:"+fn]).decode().strip(),"source blob")
        if expected:need((len(b),blob)==expected,"pinned file")
        R["source_files"][fn]={"bytes":len(b),"blob":blob,"sha256":sha(b)}
    text=(root/"ui/src/config.js").read_text()
    a=text.split("export const SPECIES = {",1)[1].split("export const SPECIES_REMAP",1)[0];a=re.sub(r"(?m)^\s*//.*$","",a)
    names=dict(re.findall(r"(?m)^\s*([a-z]{4}):\s*\{\s*sciName:\s*'([^']+)'",a))
    b=text.split("export const SPECIES_ID = {",1)[1].split("export const METRICS",1)[0]
    ids={int(k):v for k,v in re.findall(r"(?m)^\s*'?([0-9]+)'?:\s*'([a-z]{4})'",b)}
    need(len(ids)==len(names)==45 and set(ids.values())==set(names),"source dictionary")
    dic={i:names[k].lower().replace(" ","_") for i,k in ids.items()}
    d=pd.read_feather(root/"ui/static/data/detectors.feather")
    s=pd.read_feather(root/"ui/static/data/spp_detections.feather")
    dc=["id","siteId","micHt","lat","lon","source","countType","dataset"]
    sc=["detId","year","month","species","detections","detectionNights","detectorNights"]
    need(set(dc)<=set(d) and set(sc)<=set(s),"source schema")
    for k in dc[:5]:d[k]=pd.to_numeric(d[k].astype(object),errors="coerce")
    for k in sc:s[k]=pd.to_numeric(s[k].astype(object),errors="coerce")
    need(len(d)==9485 and len(s)==262107 and s.detections.sum()==6982180,"source census")
    need(d.id.is_unique and d.id.notna().all() and s[sc].notna().all().all() and s.detId.isin(d.id).all() and not s.duplicated(["detId","year","month","species"]).any(),"source keys")
    need(s.month.between(1,12).all() and (s.detectionNights>=0).all() and (s.detectorNights>=s.detectionNights).all() and (s.detections>=0).all(),"count bounds")
    days=np.array([calendar.monthrange(int(y),int(m))[1] for y,m in zip(s.year,s.month)])
    need((s.detectorNights<=days).all() and ((s.detections>0)==(s.detectionNights>0)).all(),"night bounds")
    s["name"]=s.species.map(dic);need(s.name.notna().all(),"label match")
    R["source_census"]={"detectors":len(d),"sites":d.siteId.nunique(),"rows":len(s),"detections":int(s.detections.sum()),"coordinate_precision_fields":[k for k in d.columns if re.search("precision|centroid|grts",k,re.I)]}
    for k in ["source","countType","dataset"]:d[k]=d[k].astype(object).fillna("").astype(str).str.strip()
    return d[dc].copy(),s[sc+["name"]].copy()
def inputs():
    A=arr(member("inputs/availability.zip","d08b963326e449f8121be3edfb1370f6a270637f2efb5edf7848acd5600308d1","macro_fd_v51b_availability.npz","885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f"))
    E=arr(member("inputs/environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"))
    need(all(np.array_equal(A[k],E[k]) for k in ["row","col","region","regions"]),"grid alignment")
    need(sha(np.c_[A["row"],A["col"],A["region"]].astype("<i4").tobytes())=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f","grid hash")
    need(E["values"].shape==(167361,11) and np.isfinite(E["values"]).all(),"environment")
    b=member("inputs/traits.zip","f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b","macro_fd_v55b_predictions.csv","f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf")
    t=pd.read_csv(io.BytesIO(b));t=t[(t.design=="primary24")&(t.cohort=="full")]
    cols=["log_BM","log_AR","log_WL","log_PF","log_duration","log_band"]
    need((t.groupby("species")[cols].nunique()==1).all().all(),"trait invariance")
    t=t.drop_duplicates("species").sort_values("species").set_index("species")[cols]
    need(len(t)==122 and np.isfinite(t).all().all(),"trait roster")
    z=(t-t.mean())/t.std(ddof=0);z.iloc[:,1:3]/=np.sqrt(2);z.iloc[:,3:]/=np.sqrt(3)
    return A,E,z
def landscape(d,A,E):
    q=d[d.lon.between(-170,-50)&d.lat.between(15,51.6)&d.micHt.gt(0)&d.micHt.le(5)&d.siteId.notna()&d.source.isin(["batamp","nabat"])&d.countType.isin(["a","p"])&d.dataset.ne("")].copy()
    t=A["transform"];need(t[0]==12000 and t[4]==-12000,"transform")
    f=Transformer.from_crs(4326,6933,always_xy=True);inv=Transformer.from_crs(6933,4326,always_xy=True)
    x,y=f.transform(q.lon.to_numpy(),q.lat.to_numpy());fx=(x-t[2])/96000;fy=(t[5]-y)/96000
    q["tc"]=np.floor(fx).astype(int);q["tr"]=np.floor(fy).astype(int)
    mar=np.minimum(np.minimum(fx%1,1-fx%1),np.minimum(fy%1,1-fy%1))*96000
    _,la=inv.transform(np.zeros(len(q)),t[5]-q.tr.to_numpy()*96000)
    _,lb=inv.transform(np.zeros(len(q)),t[5]-(q.tr.to_numpy()+1)*96000)
    interior=(mar>=15000)&(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    i=A["regions"].tolist().index("North_America");ix=A["region"]==i
    e=pd.DataFrame(E["values"][ix],columns=["height","pavd","bio1","bio4","bio5","bio6","bio12","bio15","cover","logPAI","abs_lat"])
    e["tr"]=A["row"][ix]//8;e["tc"]=A["col"][ix]//8
    g=e.groupby(["tr","tc"]);tile=g.mean().join(g.size().rename("forest_cells")).reset_index()
    tile=tile[tile.forest_cells>=8]
    a=q.loc[interior].merge(tile,on=["tr","tc"],validate="many_to_one")
    a["block"]=[f"{r//5}:{c//5}" for r,c in zip(a.tr,a.tc)]
    a["tile"]=[f"{r}:{c}" for r,c in zip(a.tr,a.tc)]
    R["landscape_support"]={"regional_detectors":len(q),"interior_detectors":int(interior.sum()),"joined_detectors":len(a),"forest_tiles_available":len(tile),"joined_tiles":a.tile.nunique(),"joined_sites":a.siteId.nunique(),"source_detectors":a.groupby("source").size().to_dict()}
    return a
def components(d):
    # Connect all chosen rows through same site and any shared published dataset token.
    parent={}
    def root(x):
        parent.setdefault(x,x)
        if parent[x]!=x:parent[x]=root(parent[x])
        return parent[x]
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    for x in d.itertuples():
        site="site:"+str(x.siteId);root(site)
        for token in sorted({t.strip() for t in x.dataset.split(",") if t.strip()}):union(site,"dataset:"+token)
    return np.array([sha(root("site:"+str(x)))[:20] for x in d.siteId])
def cohort(s,d,traits,tag):
    early=[6] if tag=="june_august" else [5,6];late=[8] if tag=="june_august" else [8,9]
    m=s[s.year.between(2019,2022)&s.month.isin(early+late)&s.detectorNights.ge(5)&s.name.isin(traits.index)&s.detId.isin(d.id)].copy()
    m["phase"]=np.where(m.month.isin(early),"E","L");m["month_n"]=m.month*m.detectorNights
    a=m.groupby(["detId","name","year","phase"],as_index=False)[["detectorNights","detectionNights","month_n"]].sum()
    p=a.pivot(index=["detId","name","year"],columns="phase",values=["detectorNights","detectionNights","month_n"]).dropna()
    p.columns=["_".join(v) for v in p.columns];p=p.reset_index()
    if not len(p):return pd.DataFrame()
    p=p.rename(columns={"detectorNights_E":"nE","detectorNights_L":"nL","detectionNights_E":"kE","detectionNights_L":"kL"})
    p["mE"]=p.month_n_E/p.nE;p["mL"]=p.month_n_L/p.nL
    p["min_n"]=p[["nE","nL"]].min(1);p["sum_n"]=p.nE+p.nL
    p=p.merge(d,left_on="detId",right_on="id",validate="many_to_one")
    p=p.sort_values(["min_n","sum_n","detId"],ascending=[False,False,True]).drop_duplicates(["siteId","name","year"]).reset_index(drop=True)
    p["component"]=components(p);p["log_micHt"]=np.log1p(p.micHt);p["log_nE"]=np.log(p.nE);p["log_nL"]=np.log(p.nL)
    p["y"]=p.kL/p.nL-p.kE/p.nE
    need(p.y.between(-1,1).all() and not p.duplicated(["siteId","name","year"]).any(),"seasonal rows")
    if tag=="both_positive":p=p[(p.kE>0)&(p.kL>0)].copy()
    return p.reset_index(drop=True)
def support(d):
    if not len(d):return {"rows":0,"sites":0,"blocks":0,"components":0,"taxa":0,"systems":0}
    return {"rows":len(d),"sites":d.siteId.nunique(),"blocks":d.block.nunique(),"components":d.component.nunique(),"taxa":d.name.nunique(),"systems":d.source.nunique(),"detectors":d.detId.nunique(),"tiles":d.tile.nunique()}
def system_pass(a):return a["sites"]>=20 and a["blocks"]>=5 and a["components"]>=3 and a["taxa"]>=5
def pool_pass(a):return a["sites"]>=60 and a["blocks"]>=12 and a["components"]>=8 and a["taxa"]>=8 and a["systems"]==2
def train_pass(a):return a["sites"]>=30 and a["blocks"]>=6 and a["components"]>=4 and a["taxa"]>=5 and a["systems"]==2
def weights(d):
    nb=d.groupby("source").block.transform("nunique").to_numpy(float)
    ns=d.groupby(["source","block"]).siteId.transform("nunique").to_numpy(float)
    nr=d.groupby(["source","block","siteId"]).name.transform("size").to_numpy(float)
    w=1/(d.source.nunique()*nb*ns*nr);need(abs(w.sum()-1)<1e-10,"weights")
    return w
def splits(d):
    b={v:i%3 for i,v in enumerate(sorted(d.block.unique(),key=sha))}
    bf=d.block.map(b).to_numpy();src=d.component.to_numpy()
    plan={};audit={};mask={}
    for kind in ["block","strict"]:
        plan[kind]=[];audit[kind]=[];seen=np.zeros(len(d),bool)
        for k,c in (itertools.product(range(3),sorted(set(src))) if kind=="strict" else [(i,None) for i in range(3)]):
            tr=(bf!=k)&((src!=c) if c is not None else True);te=(bf==k)&((src==c) if c is not None else True)
            a=support(d[tr]);z=support(d[te]);ok=te.any() and train_pass(a)
            audit[kind].append({"block_fold":k,"component":c,"train":a,"test":z,"scored":bool(ok)})
            if not ok:continue
            need(not set(d.loc[tr,"siteId"])&set(d.loc[te,"siteId"]),"site leak")
            need(not set(d.loc[tr,"block"])&set(d.loc[te,"block"]),"block leak")
            if c is not None:need(not set(d.loc[tr,"component"])&set(d.loc[te,"component"]),"source leak")
            need(not (seen&te).any(),"duplicate score");seen|=te;plan[kind].append((tr,te))
        mask[kind]=seen
    common=mask["block"]&mask["strict"];w=weights(d)
    cv={s:float(w[common&(d.source==s)].sum()/w[d.source==s].sum()) for s in sorted(d.source.unique())}
    rec={"folds":audit,"common_coverage":float(w[common].sum()),"system_coverage":cv,"common_support":support(d[common])}
    rec["pass"]=rec["common_coverage"]>=.7 and all(v>=.7 for v in cv.values()) and pool_pass(rec["common_support"])
    return plan,common,rec
def matrices(d,traits,tr,te,model,w):
    # Training-only numeric standardization, fixed global taxon descriptors.
    names=traits.index.tolist();ni={s:i for i,s in enumerate(names)}
    code=np.array([ni[s] for s in d.name])
    sp=sparse.csr_matrix((np.ones(len(d)),(np.arange(len(d)),code)),shape=(len(d),len(names)))
    tx=traits.loc[d.name].to_numpy()
    cat=np.c_[d.source.eq("nabat").to_numpy(float),d.countType.eq("a").to_numpy(float)]
    if model=="N":X=sp
    else:
        cols=NUM.copy()
        if model=="H":cols=cols[:-1]
        if model in ["V","VT"]:cols=cols+["pavd"]
        raw=d[cols].to_numpy(float);mu=w@raw[tr];sd=np.sqrt(w@((raw[tr]-mu)**2));live=sd>1e-12;sd[~live]=1
        z=(raw-mu)/sd;z[:,~live]=0
        t=tx[:,:1] if model in ["T","VT"] else tx
        X=sparse.hstack([sp,sparse.csr_matrix(cat),sparse.csr_matrix(z)]+[sp.multiply(z[:,i,None]) for i in range(z.shape[1])]+[sparse.csr_matrix(t*z[:,i,None]) for i in range(z.shape[1])],format="csr")
    return X[tr],X[te]
def fit(X,Z,y,w):
    # Minimize weighted square error + .1 ||beta||²; intercept not penalized.
    n,p=X.shape;X=sparse.hstack([np.ones((n,1)),X],format="csr");Z=sparse.hstack([np.ones((Z.shape[0],1)),Z],format="csr")
    aug=sparse.vstack([X.multiply(np.sqrt(w)[:,None]),sparse.hstack([sparse.csr_matrix((p,1)),np.sqrt(.1)*sparse.eye(p)])],format="csr")
    rhs=np.r_[np.sqrt(w)*y,np.zeros(p)]
    sol=lsqr(aug,rhs,atol=1e-11,btol=1e-11,iter_lim=2000);b=sol[0];res=X@b-y;g=np.asarray(X.T@(w*res)).ravel();g[1:]+=.1*b[1:]
    err=float(np.max(np.abs(g)));need(err<1e-6,"ridge optimum");return Z@b,err
def summarize(d,boot=True):
    if not len(d):return None
    cols=MODELS
    g=d.groupby(["source","block","site"])[cols].mean().groupby(level=[0,1]).mean()
    sm=g.groupby(level=0).mean();z=sm.mean()
    gain=lambda x:{k:float(x[a]-x[b]) for k,(b,a) in CONTRAST.items()}
    out={"mse":z.to_dict(),"gains":gain(z),"system_mse":{k:v.to_dict() for k,v in sm.iterrows()},"system_gains":{k:gain(v) for k,v in sm.iterrows()},"rows":len(d),"blocks":d.block.nunique(),"sites":d.site.nunique(),"species":d.name.nunique()}
    if boot:
        blocks=sorted(d.block.unique());rng=np.random.default_rng(20261202);draw=rng.multinomial(len(blocks),np.ones(len(blocks))/len(blocks),9999)
        vals=[];good=np.ones(len(draw),bool)
        for s in sorted(d.source.unique()):
            h=g.loc[s].reindex(blocks);ok=h.notna().all(1).to_numpy();den=draw@ok.astype(int);good&=den>0
            vals.append((draw@h.fillna(0).to_numpy())/np.maximum(den[:,None],1))
        a=np.mean(vals,axis=0)[good];out["valid_bootstrap"]=len(a)
        out["conditional_block_reference_95"]={k:np.quantile(a[:,cols.index(old)]-a[:,cols.index(new)],[.025,.975]).tolist() for k,(new,old) in CONTRAST.items()}
    return out
def run_models(d,traits,plan,common,tag):
    predictions=[];maxerr=0.
    for kind,sp in plan.items():
        sc=np.full((len(d),len(MODELS)),np.nan)
        for tr,te in sp:
            w=weights(d[tr]);y=d.loc[tr,"y"].to_numpy()
            for j,model in enumerate(MODELS):
                x,z=matrices(d,traits,tr,te,model,w);pred,err=fit(x,z,y,w);maxerr=max(maxerr,err);sc[te,j]=(pred-d.loc[te,"y"].to_numpy())**2
        need(np.isfinite(sc[common]).all(),"missing common scores")
        z=d.loc[common,["source","block","siteId","name","component"]].copy();z["site"]=z.siteId.map(lambda x:sha("site"+str(x))[:16]);z=z.drop(columns="siteId")
        for j,m in enumerate(MODELS):z[m]=sc[common,j]
        z["validation"]=kind;z["design"]=tag;predictions.append(z)
    out=pd.concat(predictions,ignore_index=True);rec={}
    for kind,z in out.groupby("validation"):
        rec[kind]=summarize(z)
        rec[kind]["leave_component_out"]={c:summarize(z[z.component!=c],False) for c in sorted(z.component.unique())}
    out["block"]=out.block.map(lambda x:sha("block"+x)[:16])
    return rec,out,maxerr
def main():
    R["status"]="SOURCE_AUDIT";save();d,s=source();A,E,t=inputs();d=landscape(d,A,E);save()
    R["analyses"]={};rows=[];scores=[]
    for tag in ["primary","june_august","both_positive"]:
        R["status"]="SUPPORT_"+tag;save();p=cohort(s,d,t,tag);a=support(p)
        rec={"status":"SUPPORT_STOP","all_support":a}
        by={k:support(p[p.source==k]) if len(p) else support(p) for k in ["batamp","nabat"]}
        rec["systems"]=by;R["analyses"][tag]=rec
        for k,z in by.items():rows.append({"design":tag,"source":k,**z,"admitted":system_pass(z)})
        pd.DataFrame(rows).to_csv(OUT/"support.csv",index=False)
        if len(p):
            rec["positive_support"]={"early_zero":int((p.kE==0).sum()),"late_zero":int((p.kL==0).sum()),"both_zero":int(((p.kE==0)&(p.kL==0)).sum()),"both_positive":int(((p.kE>0)&(p.kL>0)).sum()),"reported_early_nights":int(p.nE.sum()),"reported_late_nights":int(p.nL.sum())}
            w=weights(p);rec["source_concentration"]={}
            for k in sorted(p.source.unique()):
                q=p[p.source==k].copy();q["w"]=w[p.source==k];z=q.groupby("component").w.sum();z=z/z.sum()
                rec["source_concentration"][k]={"largest":float(z.max()),"effective":float(1/(z*z).sum())}
        save()
        if not (all(system_pass(z) for z in by.values()) and pool_pass(a)):continue
        # Site could be present in different cells/blocks because published coordinates differ.
        # Stop, rather than reassign a site to one block after observing its outcome.
        if p.groupby("siteId").block.nunique().max()>1:rec["status"]="SITE_BLOCK_AMBIGUITY_STOP";save();continue
        plan,common,diag=splits(p);rec["split_support"]=diag;rec["status"]="STRICT_SUPPORT_STOP";save()
        if not diag["pass"]:continue
        R["status"]="FIT_"+tag;save()
        sc,z,err=run_models(p,t,plan,common,tag);rec.update(status="SCORED",scores=sc,max_gradient=err)
        scores.append(z);pd.concat(scores,ignore_index=True).to_csv(OUT/"row_scores.csv",index=False);save()
    R["status"]=R["analyses"]["primary"]["status"]
    R["primary_pass"]=False
    a=R["analyses"]["primary"];b=R["analyses"]["june_august"]
    if a["status"]=="SCORED" and b["status"]=="SCORED":
        R["primary_pass"]=all(v["gains"]["V_B"]>0 and v["gains"]["V_N"]>0 and v["conditional_block_reference_95"]["V_B"][0]>0 and all(x["V_B"]>0 for x in v["system_gains"].values()) for v in a["scores"].values()) and all(v["gains"]["V_B"]>0 for v in b["scores"].values())
    save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,(AssertionError,ValueError)) else None);save();raise
