"""Frozen paired comparison: R50 beyond leaf composition and topography."""
import hashlib,itertools,json,math,pathlib,sys
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
ALT=True
OUT=pathlib.Path("r50_common_support_decomposition");OUT.mkdir(exist_ok=True)
SRC=pathlib.Path("pilot/species_cell_source_year_environment.csv.gz")
PIN="5bd65cd8c56bac84c033a4972064622c172554a676d198868ef0776c49a2786b"
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
assert sha(SRC)==PIN
K=["cell_x","cell_y"];G=["dataset_key","year","bx","by"]
roster=sorted(["5218524","5218507","2432439","5218522","2432359","5218471","5218464","2432389","2432416","2432655","2432614","2432470","9754263","2432564"])
base=["bio1","bio4","bio5","bio6","bio12","bio15",*[f"worldcover_class_{v}_fraction" for v in [10,20,30,40,50]],"GVSM_area_mean_RH98_m"]
terrain=["surface_elev_mean_m","surface_elev_sd_m"];leaf=["lc100_broadleaf_class_fraction","lc100_needleleaf_class_fraction","lc100_mixed_class_fraction","lc100_other_forest_class_fraction"] if ALT else ["broadleaf_fraction","conifer_fraction"]
features=base+["R50"]
d=pd.read_csv(SRC,dtype={"species_key":str,"dataset_key":str,"year":str,"license":str},keep_default_na=False,low_memory=False)
yes=lambda x:x.astype(str).str.lower().eq("true")
f=d[yes(d.forest_profile_support)&d.species_key.isin(roster)&d.dataset_key.ne("")&d.year.str.fullmatch(r"20[0-9]{2}")].copy()
f[features+["AR"]]=f[features+["AR"]].apply(pd.to_numeric,errors="raise")
assert np.isfinite(f[features+["AR"]].to_numpy()).all()
ct=f[K+features].drop_duplicates().sort_values(K).reset_index(drop=True)
assert len(ct)==1796 and not ct.duplicated(K).any() and len(f[G].drop_duplicates())==491
ar=f[["species_key","AR"]].drop_duplicates().set_index("species_key").loc[roster,"AR"].to_numpy(float)
az=(ar-ar.mean())/ar.std();nsp=len(roster)
P=np.eye(nsp)-np.ones((nsp,nsp))/nsp-np.outer(az,az)/nsp
assert np.max(np.abs(P@az))<1e-10
ct["cell_index"]=np.arange(len(ct));idx={k:i for i,k in enumerate(roster)}
f=f.merge(ct[K+["cell_index"]],on=K,validate="many_to_one").drop_duplicates(["species_key","cell_index",*G]).sort_values([*G,"species_key","cell_index"])
rng=np.random.default_rng(20261125);rows=[];gb=[];gs=[]
for key,part in f.groupby(G,sort=True):
    by={s:np.sort(v.cell_index.unique()) for s,v in part.groupby("species_key",sort=True)}
    for s,t in itertools.combinations(sorted(by),2):
        a,b=by[s],by[t];ca=np.repeat(a,len(b));cb=np.tile(b,len(a));ok=ca!=cb;ca,cb=ca[ok],cb[ok]
        if not len(ca):continue
        if len(ca)>128:
            take=np.sort(rng.choice(len(ca),128,replace=False));ca,cb=ca[take],cb[take]
        group=len(gb);gb.append((int(key[2]),int(key[3])));gs.append(str(key[0]))
        rows.extend((idx[s],idx[t],int(x),int(y),group) for x,y in zip(ca,cb))
z=np.asarray(rows,dtype=int);sa,sb,ca,cb,gi=z.T
blocks=sorted(set(gb),key=lambda b:hashlib.sha256(f"{b[0]},{b[1]}".encode()).hexdigest())
bi={b:i for i,b in enumerate(blocks)};gbi=np.array([bi[b] for b in gb]);block=gbi[gi];fold=block%5
assert (len(z),len(gb),len(blocks))==(31601,1626,51)
assert [int((fold==k).sum()) for k in range(5)]==[12867,2315,6228,450,9741]
# New measured-profile sensitivity, frozen before source access.
report={"status":"START","original_comparisons":len(z),"original_blocks":len(blocks),"source_doi":"10.3334/ORNLDAAC/2339","main_sdm_admitted":False}
def save():
    # JSON conversion only; retain the original numeric arrays and fit settings.
    def scalar(v):
        if isinstance(v,np.generic):return v.item()
        if isinstance(v,np.ndarray):return v.tolist()
        raise TypeError(type(v).__name__)
    raw=json.dumps(report,indent=2,allow_nan=False,default=scalar)
    (OUT/"report.json").write_text(raw+"\n")
    print("GEDI_MATCHED_FIT",report["status"],flush=True)
    print("R50_COMMON_SUPPORT_STATUS="+report["status"],flush=True)
for mode,cols in [("terrain",terrain),("leaf",leaf)]:
    p=pathlib.Path(("baseline_lc100" if mode=="leaf" else "baseline_terrain")+"/report.json")
    a=json.loads(p.read_text());q=p.parent/"cell_covariates.csv.gz"
    assert sha(q)==a["output_sha256"]
    if mode=="terrain":assert a["output_sha256"]=="0b24b047ad6ce0209b0de93dc3e8fa3aae4c78078d69d40d9a6991530ed65d43"
    else:assert a["source_variant"]=="LC100_2019_DISCRETE_NOT_DLT"
    v=pd.read_csv(q);assert len(v)==1796 and not v.duplicated(K).any()
    ct=ct.merge(v[K+cols+[mode+"_support"]],on=K,validate="one_to_one",how="left")
    ct[mode+"_support"]=yes(ct[mode+"_support"])&np.isfinite(ct[cols]).all(1)
p=pathlib.Path("gedi_grid/cell_gedi_profiles.csv.gz");receipt=json.loads(p.with_name("receipt.json").read_text())
assert receipt["status"]=="GRID_PROFILE_SUPPORT_READY" and sha(p)==receipt["output_sha256"]
v=pd.read_csv(p);assert len(v)==1796 and not v.duplicated(K).any()
extra=["rh-98-a0","pai-a0","cover-a0"];profile="PAVD_lower_fraction"
ct=ct.merge(v[K+extra+[profile,"gedi_support"]],on=K,validate="one_to_one",how="left")
assert ct.cell_index.tolist()==list(range(1796))
raw_names=base+terrain+leaf+extra+["R50",profile]
raw=ct[raw_names].to_numpy(float)
valid=ct.terrain_support&ct.leaf_support&yes(ct.gedi_support)&np.isfinite(raw).all(1)
mask=valid.to_numpy()[ca]&valid.to_numpy()[cb];live=sorted(set(block[mask]))
def taxa(m):return set(np.r_[sa[m],sb[m]])
tax=taxa(mask);report.update(eligible_cells=int(valid.sum()),matched_pairs=int(mask.sum()),blocks=len(live),taxa=len(tax),fold_blocks=[int(sum(b%5==k for b in live)) for k in range(5)])
if len(live)<20 or min(report["fold_blocks"])<4 or len(tax)<10 or any(taxa(mask&(fold!=k))!=tax for k in range(5)):
    report["status"]="STOP_INSUFFICIENT_MATCHED_SUPPORT";save();sys.exit(0)
A=np.eye(nsp)[sa]-np.eye(nsp)[sb];D=A@P;trait=A@az
def weights(m):
    gn=np.bincount(gi[m],minlength=len(gb));bc=np.bincount(gbi[gn>0],minlength=len(blocks));return 1/(bc[block[m]]*gn[gi[m]]*len(np.unique(block[m])))
def objective(b,X,w):
    h=X@b;return float(w@np.logaddexp(0,-h)+.1*(b@b)),X.T@(-w*expit(-h))+.2*b
# Fixed support and strict source-by-geography transfer. No refitting of shape axes.
R=pathlib.Path(__file__).resolve().parent
prior=json.loads((R/"GEDI_AUTHENTICATED_MEASURED_RECEIPT_V1.json").read_text())
assert sha(pathlib.Path("gedi_grid/cell_gedi_profiles.csv.gz"))==prior["grid"]["output_sha256"]
assert (int(valid.sum()),int(mask.sum()),len(live),len(tax))==(1587,28284,48,14)
legacy=json.loads((R/"ADJUSTED_SOURCE_BLOCK_HOLDOUT_RECEIPT_V1.json").read_text())
assert legacy["status"]=="ADJUSTED_STRICT_COMPLETE_DESCRIPTIVE_ONLY"
expected={v["fold"]:v for v in legacy["intersections"]};assert len(expected)==15
source_names=sorted(set(gs),key=lambda s:hashlib.sha256(s.encode()).hexdigest());si={s:i for i,s in enumerate(source_names)}
src=np.array([si[s] for s in gs])[gi];sf=src%5
names=["neutral","TLG","TLG+R50","TLG+PAVD","TLG+R50+PAVD"]

# The same GVSM R50 is used throughout; G adds measured RH98, PAI and cover.
# Exact original script prefix retained, including pair ordering and fold hashing.
report["contract"]="366f33a32fa699a1016ec28afbd9fc75f6fa362b"
report["scope"]="Retrospective common-support decomposition; no new independent ecological test"
report["stage_definitions"]={"A":"TL, original train/test","B":"A predictions on common measured-complete test subset","C":"TL, measured-complete train/test","D":"TLG, same train/test as C"}
strictold=json.loads((R/"GEDI_STRICT_SOURCE_BLOCK_RECEIPT_V1.json").read_text())
assert strictold["status"]=="COMPLETE_DESCRIPTIVE_ONLY"
assert sha(pathlib.Path("gedi_grid/cell_gedi_profiles.csv.gz"))=="35fd3897562e9b8a6ee909d86b3d36c429098d939ace120016d76f1815a6fa7c"
# The original artifact contains unabridged strict split scores; not all are in the repository receipt.
full=pathlib.Path("prior_strict/gedi_strict_source_block/report.json")
fullold=json.loads(full.read_text())
assert fullold["status"]=="COMPLETE_DESCRIPTIVE_ONLY"
oldsplit={x["fold"]:x for x in fullold["strict"]["splits"]}
assert len(oldsplit)==strictold["strict_admitted_splits"]==13
assert fullold["strict"]["comparisons"]==20327
assert set(oldsplit)==set(expected)-{x["fold"] for x in strictold["omitted"]}
TL=base+terrain+leaf
TLG=TL+extra
assert np.isfinite(raw[:,[raw_names.index(c) for c in TL+["R50"]]]).all()

def fit_stage(tr,te,cols):
    assert not np.any(tr&te)
    assert not(set(src[tr])&set(src[te]))
    assert not(set(block[tr])&set(block[te]))
    used=np.unique(np.r_[ca[tr],cb[tr]])
    used_test=np.unique(np.r_[ca[te],cb[te]])
    x=raw[:,[raw_names.index(c) for c in cols+["R50"]]]
    assert np.isfinite(x[used]).all() and np.isfinite(x[used_test]).all()
    mu=x[used].mean(0);sd=x[used].std(0);zero=sd<=1e-12;sd[zero]=1
    x=(x-mu)/sd;x[:,zero]=0
    diff=x[ca]-x[cb];b=diff[:,:-1]
    Y=np.column_stack([(D[:,:,None]*b[:,None,:]).reshape(len(z),-1),trait[:,None]*b])
    r=A*diff[:,-1,None]
    w=weights(tr);assert abs(w.sum()-1)<1e-10
    out=[];opts=[]
    for xx in (Y,np.column_stack([Y,r])):
        xt=np.ascontiguousarray(xx[tr]);xe=np.ascontiguousarray(xx[te])
        sol=minimize(objective,np.zeros(xt.shape[1]),args=(xt,w),jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        assert sol.success and np.isfinite(sol.x).all(),"optimizer failure"
        out.append(-np.logaddexp(0,-xe@sol.x));opts.append({"iterations":int(sol.nit),"max_abs_gradient":float(np.abs(sol.jac).max())})
    return np.column_stack(out),opts

def metric(sc,te):
    v=weights(te)@sc
    return {"baseline":float(v[0]),"with_R50":float(v[1]),"gain":float(v[1]-v[0])}

def summary(sc,te):
    assert np.isfinite(sc[te]).all()
    w=weights(te);bw=np.bincount(block[te],weights=w,minlength=len(blocks));ids=np.flatnonzero(bw>0)
    bs=np.column_stack([np.bincount(block[te],weights=w*sc[te,j],minlength=len(blocks)) for j in range(2)])[ids]/bw[ids,None]
    m=metric(sc[te],te);g=bs[:,1]-bs[:,0];assert abs(g.mean()-m["gain"])<1e-12
    m.update(comparisons=int(te.sum()),blocks=len(ids),providers=len(np.unique(src[te])),taxa=len(taxa(te)),positive_blocks=int((g>0).sum()),block_ids=(ids+1).tolist(),block_gains=g.tolist())
    return m,g

sa_all=np.full((len(z),2),np.nan);sc_common=sa_all.copy();sd_common=sa_all.copy()
folds=[];omitted=[];errors=[]
try:
    for k in range(5):
        for h in range(5):
            tag=f"block{k+1}_source{h+1}"
            if tag not in expected:continue
            te=(fold==k)&(sf==h);tr=(fold!=k)&(sf!=h)
            v=expected[tag]
            assert (int(te.sum()),len(np.unique(block[te])),len(np.unique(src[te])))==(v["comparisons"],v["blocks"],v["sources"])
            assert tr.sum()>=300 and te.sum()>=10 and len(np.unique(block[tr]))>=10 and len(np.unique(block[te]))>=3 and taxa(te)<=taxa(tr)
            s,opt=fit_stage(tr,te,TL);assert not np.isfinite(sa_all[te]).any()
            sa_all[te]=s
            m=metric(s,te)
            errors.extend([abs(m["baseline"]-v["scores"]["TL"]),abs(m["with_R50"]-v["scores"]["TL+R50"])])
            assert max(errors)<1e-7
            row={"fold":tag,"A":m,"A_train_pairs":int(tr.sum()),"A_test_pairs":int(te.sum()),"A_optimizers":opt}
            tr2=mask&tr;te2=mask&te
            admitted=tr2.sum()>=300 and te2.sum()>=10 and len(np.unique(block[tr2]))>=10 and len(np.unique(block[te2]))>=3 and taxa(te2)<=taxa(tr2)
            assert admitted==(tag in oldsplit)
            if not admitted:
                omitted.append(tag);folds.append(row);continue
            v2=oldsplit[tag]
            assert (int(tr2.sum()),int(te2.sum()),len(np.unique(block[tr2])),len(np.unique(block[te2])),len(np.unique(src[te2])))==(v2["train_pairs"],v2["test_pairs"],v2["train_blocks"],v2["test_blocks"],v2["test_providers"])
            c,oc=fit_stage(tr2,te2,TL);d,od=fit_stage(tr2,te2,TLG)
            assert not np.isfinite(sc_common[te2]).any() and not np.isfinite(sd_common[te2]).any()
            sc_common[te2]=c;sd_common[te2]=d
            row.update(B=metric(sa_all[te2],te2),C=metric(c,te2),D=metric(d,te2),common_train_pairs=int(tr2.sum()),common_test_pairs=int(te2.sum()),C_optimizers=oc,D_optimizers=od)
            errors.extend([abs(row["D"]["baseline"]-v2["scores"]["TLG"]),abs(row["D"]["with_R50"]-v2["scores"]["TLG+R50"])])
            assert max(errors)<1e-7
            folds.append(row);print("R50_FOLD_COMPLETE",tag,flush=True)
    fullmask=np.isfinite(sa_all).all(1);common=np.isfinite(sc_common).all(1)
    assert np.array_equal(common,np.isfinite(sd_common).all(1))
    assert (fullmask.sum(),len(np.unique(block[fullmask])),len(np.unique(src[fullmask])))==(29247,48,30)
    assert (common.sum(),len(np.unique(block[common])),len(np.unique(src[common])))==(20327,44,28)
    assert (common<=fullmask).all() and len(folds)==15 and len(omitted)==2
    stages={};bg={}
    for key,s,m in [("A",sa_all,fullmask),("B",sa_all,common),("C",sc_common,common),("D",sd_common,common)]:
        stages[key],bg[key]=summary(s,m)
    for m,key,orig in [(stages["A"],"TL",legacy["scores"]),(stages["D"],"TLG",strictold["strict"]["scores"])]:
        errors.extend([abs(m["baseline"]-orig[key]),abs(m["with_R50"]-orig[key+"+R50"])])
    assert max(errors)<1e-7
    boot=np.random.default_rng(20261202).integers(0,44,size=(10000,44))
    for key in "BCD":stages[key]["conditional_block_bootstrap_95"]=np.quantile(bg[key][boot].mean(1),[.025,.975]).tolist()
    delta={k:stages[k[1]]["gain"]-stages[k[0]]["gain"] for k in ("AB","BC","CD","AD")}
    assert abs(delta["AD"]-delta["AB"]-delta["BC"]-delta["CD"])<1e-14
    intervals={k:np.quantile((bg[k[1]]-bg[k[0]])[boot].mean(1),[.025,.975]).tolist() for k in ("BC","CD")}
    report.update(status="COMPLETE_DESCRIPTIVE_ONLY",stages=stages,delta=delta,paired_conditional_block_bootstrap_95=intervals,folds=folds,omitted=omitted,replay_max_abs_error=float(max(errors)),limits=["Same modeled R50 throughout, not measured versus modeled R50.","Evaluation support/weight effect includes two omitted intersections.","Order-specific arithmetic, not causal mediation.","Same source, not independent biological validation or actual flight height."])
    save()
except Exception as e:
    report.update(status="STOP",error=type(e).__name__+":"+str(e)[:180],completed_folds=folds);save();raise
