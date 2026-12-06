"""B58Y — Congeneric wing and ecological disparity on fixed mapped pair support.
No height prediction, no local coexistence inference, no refit of prior models.
"""
import hashlib,io,json,sys,zipfile,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
NNULL=1999;SEED=20261206
receipts={};audit={}
def req(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
def load(f,pin,members):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in members:
            h=[x for x in z.namelist() if x.endswith(n)];req(len(h)==1,n+" member")
            out[n]=z.read(h[0])
    receipts[f]={"archive_sha256":pin,"members":{n:sha(v) for n,v in out.items()}}
    return out
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def close(k,a,b,tol=1e-9):
    a,b=np.asarray(a,float),np.asarray(b,float)
    req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),k+" shape/NA")
    ok=~np.isnan(a);req(np.isfinite(a[ok]).all() and np.isfinite(b[ok]).all(),k+" finite")
    e=float(np.max(np.abs(a[ok]-b[ok]),initial=0))
    req(e<=tol,k+" error "+str(e));audit[k]=max(e,audit.get(k,0.))
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def ratio(a,b):return float(a/b) if b>1e-14 else None
X=load("b58x.zip","0531285f1c007f6a0c00564903fc8e78baed24446da4268348b4941542a78c5d",["global_cell_pair_FD.csv.gz","primary_cell_pair_FD.csv.gz","support_plan.json","result.json"])
R=load("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz","source_mapping.csv"])
T=load("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv","sensory_source_rows.csv","result.json"])
S=load("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])
A=load("afro_artifact.zip","1341e3f9c6a47673439d03f8e56251e41dac711e6de93a14464e4ed3b5c23240",["41975886_AfroBaT pre-imputation dataset.zip"])
C=load("combine.zip","95a23348f439c8dff9545427509653e19a1bc6092b0e4ff8b4830f51e7b86b91",["combine_reported.csv","combine_sources.csv"])
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as r:
    allnames=r["names"];allfam=r["family"];allgen=r["genus"];shape=tuple(r["shape"])
    req(shape==(142,360) and int(r["epsg"])==6933,"range grid")
    M0=np.unpackbits(r["packed"],axis=1,count=51120).astype(bool)
req(len(allnames)==1141 and len(set(allnames))==1141 and M0.sum()==335117 and M0.any(0).sum()==15206,"range counts")
v=csv(T["fine_trait_mapping.csv"]).set_index("species").loc[allnames]
req(np.array_equal(v.family,allfam) and np.array_equal(v.genus,allgen),"B57 taxonomy")
sc=json.loads(T["result.json"])["source"]["scales"]
def standardize(raw,tag,expected):
    raw=np.asarray(raw,float);known=np.isfinite(raw).all(1)&(raw>0).all(1);req(known.sum()==expected,tag+" roster")
    x=np.log(raw[known]);close(tag+" mean",x.mean(0),sc[tag]["mean_log"]);close(tag+" sd",x.std(0),sc[tag]["sd_log"])
    z=np.full_like(raw,np.nan);z[known]=(x-x.mean(0))/x.std(0)
    return z,known
Z,wing=standardize(v[["AR","WL_N_m2"]],"physical",264)
Ac,ac=standardize(v[["EO","CD"]],"sensory",105)
names=allnames[wing];fam=allfam[wing];gen=allgen[wing];Z=Z[wing];M=M0[wing]
req(len(names)==264 and all(len(set(fam[gen==g]))==1 for g in set(gen)),"wing roster and taxonomy")
wingD=cdist(Z,Z,"sqeuclidean");wingAxis=[cdist(Z[:,j:j+1],Z[:,j:j+1],"sqeuclidean") for j in range(2)]
same=gen[:,None]==gen[None,:]
ii,jj=np.triu_indices(len(names),1);keep=same[ii,jj];ii,jj=ii[keep],jj[keep]
# Source strategy profiles; never convert a stratum to a numeric altitude.
loc={s:i for i,s in enumerate(allnames)};codes=["A","Ar","G","S"]
stratum=np.full((len(allnames),4),np.nan);diet=np.full((len(allnames),3),np.nan);strat_code=np.full(len(allnames),"",dtype="U2")
records=json.loads(S["strategy_source_mapping.json"]);req(len(records)==1035,"strategy census")
for q in records:
    i=loc[q["species"]];req(strat_code[i]=="" and q["family"]==allfam[i] and q["genus"]==allgen[i],"strategy exact names")
    a=np.asarray(q["diet"],float);req((a>=0).all() and abs(a.sum()-1)<1e-10,"diet simplex")
    strat_code[i]=q["stratum"];stratum[i]=0.;stratum[i,codes.index(q["stratum"])]=1.;diet[i]=a
req(np.isfinite(diet).all(1).sum()==1035,"strategy coverage")
# Acoustic reference strings: exact original reported field, not inferred measurement equivalence.
sr=csv(T["sensory_source_rows.csv"],dtype={"species":str,"references":str},keep_default_na=False)
req(sr.species.is_unique,"acoustic source key");sr=sr.set_index("species")
for k in allnames[ac]:
    req(k in sr.index and str(sr.loc[k,"references"]).strip(),"acoustic provenance")
    close("acoustic source rows",v.loc[k,["EO","CD"]].to_numpy(float),sr.loc[k,["EO","CD"]].to_numpy(float))
refstr=np.array([str(sr.loc[k,"references"]).strip() if k in sr.index else "" for k in names])
# Replay only immutable B54 original AfroBaT parser, not model or range loader.
af=A["41975886_AfroBaT pre-imputation dataset.zip"];req(sha(af)=="1635591523c08c3560bf5f2f81d0f7184c8ae7dcb54552601bbc709ae820e7d1","AfroBaT original")
(ROOT/"afro.zip").write_bytes(af)
p=Path(__file__).with_name("stage_b54_afrobat_full_macro.py");b=p.read_bytes();req(blob(b)=="b105de586a20d079b7c0c518f53518ecab067fd6","original B54 source parser")
s=b.decode().split("# Original AfroBaT archive and complete cross-table audit.",1)[1].split("# Source range and observed vegetation-profile alignment.",1)[0]
env={"root":ROOT,"Path":Path,"hashlib":hashlib,"io":io,"zipfile":zipfile,"np":np,"pd":pd,"sha":sha,"norm":norm,"names":allnames}
exec(compile(s,str(p),"exec"),env)
valid=env["validname"];ai=env["ai"];ar=env["ref"];labs=env["labels"]
a0=csv(R["source_mapping.csv"],dtype={"species":str,"code":str},keep_default_na=False).set_index("species").loc[allnames]
req(np.array_equal(a0.primary_match,valid["primary"]) and np.array_equal(a0.strict_match,valid["strict"]),"AfroBaT old mapping replay")
for i in np.flatnonzero(ai>=0):req(a0.iloc[i].code==ar.index[ai[i]],"Afro source code replay")
def afro(dom,arm="primary"):
    a,complete=labs[dom];idx=np.maximum(ai,0)
    ok=valid[arm]&complete[idx]
    z=np.full((len(allnames),a.shape[1]),np.nan);z[ok]=a[ai[ok]]
    return z[wing]
# Exact body-mass source sensitivity, not a new causal null.
req(sha(C["combine_reported.csv"])=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","reported mass source")
req(sha(C["combine_sources.csv"])=="f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","mass source references")
a=csv(C["combine_reported.csv"],dtype=str,keep_default_na=False);b=csv(C["combine_sources.csv"],dtype=str,keep_default_na=False)
key=["order","iucn2020_binomial","phylacine_binomial"]
req(len(a)==len(b)==6263 and not a.duplicated(key).any() and not b.duplicated(key).any(),"COMBINE keys")
a=a[key+["adult_mass_g"]].merge(b[key+["adult_mass_g"]],on=key,suffixes=("","_source"),validate="one_to_one")
a=a[a.order.str.casefold()=="chiroptera"].copy();a["name"]=a.iucn2020_binomial.map(norm);a["mass"]=pd.to_numeric(a.adult_mass_g,errors="coerce")
q=a.adult_mass_g_source.str.casefold().str.strip()
ok=(a.name==a.phylacine_binomial.map(norm))&~a.name.duplicated(keep=False)&np.isfinite(a.mass)&(a.mass>0)&~q.isin(["","na","nan","unknown"])&~q.str.contains("imput|split from",regex=True)
mass=a[ok].set_index("name").mass;req(len(mass)==1110 and mass.index.is_unique,"mass exact source roster")
mass=np.log(mass);mass=(mass-mass.mean())/mass.std(ddof=0);mz=mass.reindex(names).to_numpy(float);massD=(mz[:,None]-mz[None,:])**2
# Distances have fixed scales; one whole species profile is permuted, not independent pair rows.
specs={
    "stratum":(stratum[wing],.5),
    "diet":(np.sqrt(diet[wing]),.5),
    "acoustic":(Ac[wing],1.),
    "afro_habitat":(afro("habitat"),1/3),
    "EO":(Ac[wing,0:1],1.),
    "CD":(Ac[wing,1:2],1.),
    "afro_space":(afro("space"),1/4),
    "afro_method":(afro("method"),1/6),
    "afro_trophic":(afro("trophic"),1/4),
    "afro_habitat_strict":(afro("habitat","strict"),1/3)}
dom={}
for k,(profile,scale0) in specs.items():
    ok=np.isfinite(profile).all(1);d=np.full((len(names),len(names)),np.nan);d[np.ix_(ok,ok)]=cdist(profile[ok],profile[ok],"sqeuclidean")*scale0
    dom[k]={"profile":profile,"known":ok,"distance":d}
req(dom["stratum"]["known"].sum()==dom["diet"]["known"].sum()==234,"strategy wing intersection")
req(np.array_equal(dom["stratum"]["known"],dom["diet"]["known"]),"same strategy roster")
print("B58Y_SOURCE",dump({"wing":len(names),"known_domains":{k:int(v0["known"].sum()) for k,v0 in dom.items()},"mass_wing":int(np.isfinite(mz).sum()),"acoustic_reference_strings":len(set(refstr[refstr!=""])),"Afro_primary_names":int(valid["primary"].sum()),"Afro_strict_names":int(valid["strict"].sum())}),flush=True)
# Rebuild pair mass on exact B58X cells and weights. Old Q used only for audit.
old=json.loads(X["result.json"]);plans=json.loads(X["support_plan.json"]);scopes={}
def make_scope(tag,region,d):
    p=d.parent_id.to_numpy(int);w=d.weight.to_numpy(float);w=w/w.sum()
    req(len(set(p))==len(p) and (w>0).all(),"cell support")
    v=M[:,p].T.astype(float);n=v.sum(1);close("known count",n,d.known_wing)
    P=v/n[:,None];G=P.T@(w[:,None]*P);pair=2*G[ii,jj]
    active=v.any(0);q=pair@wingD[ii,jj];o=pair.sum()
    prev=old["arms"][tag]["summary"]["categories"]["WG"] if region=="all" else old["arms"][tag]["regions"][region]["categories"]["WG"]
    close("B58X WG Q",np.array([q]),np.array([prev["Q"]]))
    close("B58X WG opportunity",np.array([o]),np.array([prev["opportunity"]]))
    return {"tag":tag,"region":region,"cells":len(d),"active":active,"pair":pair,"Q":float(q),"O":float(o)}
for tag in ["global","primary"]:
    d=csv(X[tag+"_cell_pair_FD.csv.gz"],compression="gzip")
    req(len(d)==plans["arms"][tag]["cells"] and d.parent_id.is_unique,"exact B58X cell count")
    req(sha(d[["parent_id","region"]].to_csv(index=False).encode())==plans["arms"][tag]["identity_sha256"],"exact B58X key hash")
    close("B58X weights",np.array([d.weight.sum()]),np.array([1.]))
    scopes[tag+"_all"]=make_scope(tag,"all",d)
    for g,q in d.groupby("region"):scopes[tag+"_"+g]=make_scope(tag,g,q)
# Pair coverage and all genus-level summaries remain on original wing FD weights.
pairrows=[];genusrows=[]
def analysis(scope,key,axis="joint",weightmode="original",massonly=False,sameref=False,do_null=False,record=False,seed=0):
    d=dom[key];y=d["distance"];known=d["known"].copy()
    if massonly:known&=np.isfinite(mz)
    x=wingD if axis=="joint" else wingAxis[["AR","WL"].index(axis)]
    active=scope["active"];q=scope["pair"];positive=q>0.
    match=positive&known[ii]&known[jj]
    if sameref:match&=(refstr[ii]==refstr[jj])&(refstr[ii]!="")
    orig=positive
    cov_q=float(q[match]@wingD[ii[match],jj[match]])
    cov_o=float(q[match].sum())
    allrows={"original_pairs":int(orig.sum()),"matched_pairs":int(match.sum()),"matched_species":len(set(ii[match])|set(jj[match])),
             "matched_genus":len(set(gen[ii[match]])),"original_WG_Q":scope["Q"],"matched_WG_Q":cov_q,
             "Q_coverage":ratio(cov_q,scope["Q"]),"opportunity_coverage":ratio(cov_o,scope["O"]),"source_known_active_species":int((known&active).sum())}
    stats=[];parts=[];nulls=[];inform=[];perm_chunks=[];rng=np.random.default_rng([SEED,seed])
    for g in sorted(set(gen[ii[orig]])):
        oo=orig&(gen[ii]==g);mk=match&(gen[ii]==g)
        a,b=ii[mk],jj[mk];raw=q[mk];fullQ=float(q[oo]@wingD[ii[oo],jj[oo]]);mq=float(raw@wingD[a,b])
        row={"scope":scope["tag"]+"_"+scope["region"],"domain":key,"genus":str(g),"family":str(fam[ii[oo][0]]),
             "original_pairs":int(oo.sum()),"matched_pairs":len(a),"original_Q":fullQ,"matched_Q":mq,"Q_coverage":ratio(mq,fullQ),
             "original_opportunity":float(q[oo].sum()),"matched_opportunity":float(raw.sum()),"active_matched_species":int((active&known&(gen==g)).sum())}
        donors=np.flatnonzero(active&known&(gen==g));Y=y[np.ix_(donors,donors)]
        row["association_eligible"]=False
        if len(a):
            w=np.ones(len(a))/len(a) if weightmode=="equal_pair" else raw/raw.sum()
            vx=x[a,b];vy=y[a,b]
            row["mean_wing_distance"]=float(w@vx);row["mean_outcome_distance"]=float(w@vy)
            idx0=int(np.argmax(raw*wingD[a,b]));row["top_matched_pair"]={"a":str(names[a[idx0]]),"b":str(names[b[idx0]]),"wing_distance":float(wingD[a[idx0],b[idx0]]),"outcome_distance":float(vy[idx0]),"WG_Q":float(raw[idx0]*wingD[a[idx0],b[idx0]])}
            xc=vx-w@vx;yc=vy-w@vy;xx=float(w@(xc*xc));yy=float(w@(yc*yc));xy=float(w@(xc*yc))
            can=len(donors)>=3 and len(a)>=3 and xx>1e-12 and np.ptp(Y[np.triu_indices(len(donors),1)])>1e-12
            row["association_eligible"]=bool(can)
            row["within_genus_r"]=float(xy/math.sqrt(xx*yy)) if xx>1e-12 and yy>1e-12 else None
            if can:
                ms=[xx,yy,xy]
                if massonly:
                    m=massD[a,b];m=m-w@m;ms.extend([float(w@(m*m)),float(w@(xc*m)),float(w@(yc*m))])
                stats.append(ms);parts.append((str(g),xy))
                if do_null:
                    di={k:i for i,k in enumerate(donors)};aa=np.array([di[k] for k in a]);bb=np.array([di[k] for k in b])
                    p=np.stack([rng.permutation(len(donors)) for _ in range(NNULL)])
                    # Check permutation-invariant known repertoire, and exact expected covariance zero.
                    coef=w*xc
                    close("within-genus centered weights",np.array([coef.sum()]),np.array([0.]))
                    expected=float(Y[np.triu_indices(len(donors),1)].mean()*coef.sum())
                    close("analytic covariance expectation",np.array([expected]),np.array([0.]))
                    null=Y[p[:,aa],p[:,bb]]@coef
                    close("direct observed covariance",np.array([coef@vy]),np.array([xy]))
                    nulls.append(null);perm_chunks.append(p)
                    sd=float(null.std());row["null_covariance_sd"]=sd
                    if sd>1e-12:inform.append((len(donors),len(a),str(g)))
            if record:
                for j in range(len(a)):
                    pairrows.append({"scope":scope["tag"]+"_"+scope["region"],"domain":key,"genus":str(g),"species_a":str(names[a[j]]),"species_b":str(names[b[j]]),
                        "pair_mass":float(raw[j]),"original_WG_Q_contribution":float(raw[j]*wingD[a[j],b[j]]),
                        "wing_distance":float(vx[j]),"outcome_distance":float(vy[j]),"stratum_a":str(strat_code[wing][a[j]]),"stratum_b":str(strat_code[wing][b[j]]),
                        "same_acoustic_reference_string":bool(refstr[a[j]]!="" and refstr[a[j]]==refstr[b[j]])})
        if record:genusrows.append(row)
    ans={**allrows,"association_genera":len(stats),"positive_genus_covariances":sum(x[1]>1e-12 for x in parts),"negative_genus_covariances":sum(x[1]<-1e-12 for x in parts),"r":None,"covariance":None}
    if stats:
        m=np.array(stats);vx,vy,xy=m.mean(0)[:3];ans.update(covariance=float(xy),within_genus_variance_wing=float(vx),within_genus_variance_outcome=float(vy),
            r=float(xy/math.sqrt(vx*vy)) if vx>1e-12 and vy>1e-12 else None)
        if len(stats)>=2:
            loo=[]
            for j,g in enumerate(parts):
                a,b,c=(m.sum(0)-m[j])[:3]/(len(m)-1)
                loo.append({"omitted":g[0],"r":float(c/math.sqrt(a*b)) if a>1e-12 and b>1e-12 else None})
            vv=[t["r"] for t in loo if t["r"] is not None]
            ans["leave_one_genus_out_r_range"]=[min(vv),max(vv)] if vv else None
            if record:ans["leave_one_genus_out"]=loo
        if massonly:
            vm,cxm,cym=m.mean(0)[3:];xres=vx-cxm*cxm/vm if vm>1e-12 else vx;yres=vy-cym*cym/vm if vm>1e-12 else vy
            c=xy-cxm*cym/vm if vm>1e-12 else xy
            ans["mass_partial_r"]=float(c/math.sqrt(xres*yres)) if xres>1e-12 and yres>1e-12 else None
            ans["mass_covariate_nonconstant"]=bool(vm>1e-12)
    if do_null:
        ninf=len(inform);sinf=sum(v[0] for v in inform);pinf=sum(v[1] for v in inform)
        supported=ninf>=5 and sinf>=20 and pinf>=30 and ans["r"] is not None
        ans["null"]={"status":"SUPPORT_STOP","informative_genera":ninf,"informative_species":sinf,"informative_pairs":pinf,"genus_names":[v[2] for v in inform],"p_two_sided":None}
        if nulls:
            draw=np.mean(nulls,axis=0);obs=ans["covariance"]
            req(np.isfinite(draw).all(),"null draws")
            assigns=np.concatenate(perm_chunks,axis=1)
            ans["null"].update(draws=NNULL,distinct_assignments=len({a.tobytes() for a in assigns}),null_mean=float(draw.mean()),null_sd=float(draw.std()),
                               null_interval=np.quantile(draw,[.025,.975]).tolist(),observed_covariance=obs)
            if supported and draw.std()>1e-12:
                ans["null"]["status"]="COMPUTED";ans["null"]["p_two_sided"]=float((1+np.sum(abs(draw)>=abs(obs)-1e-12))/(NNULL+1))
            pd.DataFrame({"covariance":draw}).to_csv(OUT/(key+"_primary_null.csv"),index=False)
    return ans
primary=["stratum","diet","acoustic","afro_habitat"]
out={"stage":"B58Y congeneric functional matching","height_calibrated":False,"original_H1_H2_supported":False,"sources":receipts,"primary":{},"sensitivity":{},"regional":{},"secondary":{}}
# Fixed primary geographic scopes; same species profiles across all geographic cells.
for j,k in enumerate(primary):
    name="global_Africa" if k.startswith("afro_") else "global_all";s=scopes[name]
    out["primary"][k]={"scope":name,**analysis(s,k,do_null=True,record=True,seed=j)}
    out["sensitivity"][k]={
        "forest":analysis(scopes["primary_Africa" if k.startswith("afro_") else "primary_all"],k),
        "equal_pairs":analysis(s,k,weightmode="equal_pair"),
        "mass_common_roster":analysis(s,k,massonly=True),
        "AR_only":analysis(s,k,axis="AR"),"WL_only":analysis(s,k,axis="WL")}
    if k=="acoustic":out["sensitivity"][k]["same_reference_string"]=analysis(s,k,sameref=True)
    for scope,ss in scopes.items():
        if scope.endswith("_all"):continue
        if k.startswith("afro_") and ss["region"]!="Africa":continue
        out["regional"].setdefault(scope,{})[k]=analysis(ss,k,record=True)
for k in ["EO","CD","afro_space","afro_method","afro_trophic","afro_habitat_strict"]:
    name="global_Africa" if k.startswith("afro_") else "global_all"
    out["secondary"][k]={"scope":name,**analysis(scopes[name],k,record=True)}
# Holm correction across the four predeclared endpoints; unavailable ranks not invented.
pvals={k:v["null"]["p_two_sided"] for k,v in out["primary"].items()};prev=0.
for j,(p,k) in enumerate(sorted((1. if p is None else p,k) for k,p in pvals.items())):
    prev=max(prev,min(1.,p*(len(primary)-j)));out["primary"][k]["null"]["holm_p"]=None if pvals[k] is None else prev
# Pair-level source coverage and focal genus readout, not selected by association.
pr=pd.DataFrame(pairrows);gr=pd.DataFrame(genusrows)
pr.to_csv(OUT/"matched_congeneric_pairs.csv.gz",index=False,compression={"method":"gzip","mtime":0})
gr.to_csv(OUT/"genus_functional_matching.csv",index=False)
out["focal"]={}
for scope,g in [("global_East_Asia","Rhinolophus"),("primary_East_Asia","Rhinolophus"),("global_Europe","Myotis"),("primary_Europe","Myotis")]:
    rows=gr[(gr.scope==scope)&(gr.genus==g)&gr.domain.isin(primary)]
    # Some domains may have no matched pairs; preserve exact missingness.
    res=[]
    for a in rows.to_dict("records"):
        res.append({k:(None if isinstance(v,float) and not np.isfinite(v) else v) for k,v in a.items()})
    out["focal"][scope+"_"+g]=res
# Fixed species source ledger for replication; no raw range masks.
tab=pd.DataFrame({"species":names,"family":fam,"genus":gen,"AR":v.loc[names,"AR"].to_numpy() if False else np.exp(Z[:,0]*sc["physical"]["sd_log"][0]+sc["physical"]["mean_log"][0]),
    "WL":np.exp(Z[:,1]*sc["physical"]["sd_log"][1]+sc["physical"]["mean_log"][1]),"stratum":strat_code[wing],"diet_plant":diet[wing,0],"diet_vertebrate":diet[wing,1],"diet_invertebrate":diet[wing,2],
    "EO":Ac[wing,0],"CD":Ac[wing,1],"acoustic_reference_string":refstr,"log_mass_z":mz})
tab=tab.rename(columns={"EO":"log_EO_z","CD":"log_CD_z"})
for k,v0 in dom.items():tab[k+"_known"]=v0["known"]
tab.to_csv(OUT/"matched_source_catalogue.csv",index=False)
out["audit"]=audit;out["limitations"]="Measured/compiled traits and mapped range overlap only; no actual height, observed local coexistence, causal selection, or guarantee of independent underlying trait references."
save(OUT/"result.json",out)
for k,v0 in out["primary"].items():
    print("B58Y_PRIMARY",k,dump({a:b for a,b in v0.items() if a!="leave_one_genus_out"}),flush=True)
    print("B58Y_SENSITIVITY",k,dump(out["sensitivity"][k]),flush=True)
for k,v0 in out["secondary"].items():print("B58Y_SECONDARY",k,dump(v0),flush=True)
for k,v0 in out["focal"].items():print("B58Y_FOCAL",k,dump(v0),flush=True)
for scope,vals in out["regional"].items():
    print("B58Y_REGION",scope,dump({k:{j:v0.get(j) for j in ["matched_pairs","matched_species","Q_coverage","association_genera","r"]} for k,v0 in vals.items()}),flush=True)
print("B58Y_AUDIT",dump(audit),flush=True);print("B58Y_DONE",flush=True)
