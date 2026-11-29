"""V31: within-100km species-label sorting on fixed European occurrence archives."""
import collections as C,hashlib,itertools,json,math
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
OUT=Path("macro_fd_v31_result.json")
ROOT=Path(__file__).resolve().parent.parent/"gedi_trait_macro_sdm"
K=["cell_x","cell_y"]
G=["dataset_key","year","bx","by"]
BASE=["bio1","bio4","bio5","bio6","bio12","bio15",*[f"worldcover_class_{i}_fraction" for i in [10,20,30,40,50]],"GVSM_area_mean_RH98_m"]
FEAT=BASE+["R50"]
ROSTER=sorted(["5218524","5218507","2432439","5218522","2432359","5218471","5218464","2432389","2432416","2432655","2432614","2432470","9754263","2432564"])
PIN="5bd65cd8c56bac84c033a4972064622c172554a676d198868ef0776c49a2786b"
EPIN="85ad737229aa7b10720a8d5c8bd0ea389f63f908c37871c7ce46ae87c9bed1d6"
FPIN="de971292065a8aee3491880adb00a5623efae61bc83b2bd2ae4d663b45edf0f0"
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("GLOBAL_V31_REPORT="+json.dumps(o,allow_nan=False),flush=True)
def load(p):return json.loads(Path(p).read_text())
def read(p,pin):
    p=Path(p);assert hashlib.sha256(p.read_bytes()).hexdigest()==pin
    return pd.read_csv(p,dtype={"species_key":str,"snapshot_species_key":str,"dataset_key":str,"year":str,"license":str},keep_default_na=False,low_memory=False)
def yes(x):return x.astype(str).str.lower().eq("true")
def keyhash(b):return hashlib.sha256(f"{b[0]},{b[1]}".encode()).hexdigest()
def src_hash(x):return hashlib.sha256(x.encode()).hexdigest()
def coverage(d):
    rec=[];keep=[]
    for s,v in d[["label",*K]].drop_duplicates().groupby("label",sort=True):
        n=v.groupby([v.cell_x//200,v.cell_y//200]).size()
        ok=bool(len(v)>=30 and (n>=5).sum()>=4)
        rec.append({"label":str(s),"cells":len(v),"blocks_ge5":int((n>=5).sum()),"pass":ok})
        if ok:keep.append(s)
    return keep,rec
def broad(o):
    d=read("environment/all_bat_species_cell_source_year_environment.csv.gz",EPIN)
    f=read("audit/source_cell_year_observation_flags.csv.gz",FPIN)
    assert int(d.records.sum())==219960 and len(d[["snapshot_species_key",*K]].drop_duplicates())==23489
    keys=["species","snapshot_species_key",*K,"dataset_key","year","license"]
    assert not d.duplicated(keys).any() and not f.duplicated(keys).any()
    d=d.merge(f,on=keys,how="outer",suffixes=("","_audit"),validate="one_to_one",indicator=True)
    assert d._merge.eq("both").all() and d.records.eq(d.records_audit).all()
    assert int(d.flag_explicit_captive.sum())==0 and int(d.flag_roost_context.sum())==684 and (d.flag_roost_context<=d.records).all()
    d["clean_records"]=d.records-d.flag_roost_context
    d["label"]=d.species.astype(str).str.strip().str.replace(r"\s+"," ",regex=True).str.casefold()
    names=d.groupby("label").snapshot_species_key.nunique()
    keys=d.groupby("snapshot_species_key").label.nunique()
    m=d.label.str.fullmatch(r"[a-z-]+ [a-z-]+")&d.snapshot_species_key.ne("")&d.label.isin(names[names==1].index)&d.snapshot_species_key.isin(keys[keys==1].index)
    out={"raw_records":int(d.records.sum()),"raw_labels":int(d.label.nunique()),"raw_species_cells":len(d[["snapshot_species_key",*K]].drop_duplicates()),"explicit_roost_records":int(d.flag_roost_context.sum()),"attrition":{}}
    for key,gate in [
        ("exact_name_and_key",m),
        ("source_year_license",d.dataset_key.ne("")&d.year.str.fullmatch(r"20[0-9]{2}")&d.license.isin(["CC_BY_4_0","CC0_1_0","CC_BY_NC_4_0"])),
        ("positive_clean_records",d.clean_records.gt(0)),
        ("forest_training_latitude",yes(d.forest_profile_support)&yes(d.training_latitude_support)&~yes(d.north_extrapolation)&~yes(d.latitude_boundary_cell))
    ]:
        m=m&gate
        out["attrition"][key]={"records":int(d.loc[m,"clean_records"].sum()),"labels":int(d.loc[m,"label"].nunique()),"cells":len(d.loc[m,K].drop_duplicates())}
    d=d[m].copy();d[FEAT]=d[FEAT].apply(pd.to_numeric,errors="raise");assert np.isfinite(d[FEAT].to_numpy()).all()
    keep,rec=coverage(d);out["species_geographic_screen"]=rec
    d=d[d.label.isin(keep)].copy()
    out["geographic_eligible_species"]=len(keep);out["geographic_eligible_records"]=int(d.clean_records.sum())
    out["geographic_eligible_cells"]=len(d[K].drop_duplicates())
    o["broad_input"]=out
    return d,sorted(keep),BASE,None
def pilot(o):
    d=read("pilot/species_cell_source_year_environment.csv.gz",PIN)
    assert int(d.records.sum())==20784 and len(d[["species_key",*K]].drop_duplicates())==4854
    d=d[yes(d.forest_profile_support)].copy()
    assert int(d.records.sum())==8811 and len(d[["species_key",*K]].drop_duplicates())==2977
    d["label"]=d.species_key;roster,_=coverage(d);assert sorted(roster)==ROSTER
    d=d[d.label.isin(ROSTER)&d.dataset_key.ne("")&d.year.str.fullmatch(r"20[0-9]{2}")].copy()
    d[FEAT+["AR"]]=d[FEAT+["AR"]].apply(pd.to_numeric,errors="raise")
    ar=d[["label","AR"]].drop_duplicates().set_index("label").loc[ROSTER,"AR"].to_numpy(float)
    assert len(ar)==14 and np.std(ar)>0
    az=(ar-ar.mean())/ar.std();P=np.eye(len(ar))-np.ones((len(ar),len(ar)))/len(ar)-np.outer(az,az)/len(ar)
    assert np.allclose(P@az,0) and np.allclose(P@P,P)
    return d,ROSTER,BASE,(P,az)
def construct(d,roster,base,trait,is_pilot):
    assert len(roster)>0
    assert (d.bx==d.cell_x//200).all() and (d.by==d.cell_y//200).all()
    ct=d[K+FEAT].drop_duplicates().sort_values(K).reset_index(drop=True)
    assert not ct.duplicated(K).any();ct["cell_index"]=np.arange(len(ct))
    d=d.merge(ct[K+["cell_index"]],on=K,validate="many_to_one")
    d["cx"]=d.cell_x//100;d["cy"]=d.cell_y//100
    groupby=G if is_pilot else G+["cx","cy"]
    f=d.drop_duplicates(["label","cell_index",*groupby]).sort_values([*groupby,"label","cell_index"])
    rng=np.random.default_rng(20261125);rows=[];gb=[];gs=[]
    ids={s:i for i,s in enumerate(roster)}
    for key,part in f.groupby(groupby,sort=True):
        by={s:np.sort(v.cell_index.unique()) for s,v in part.groupby("label",sort=True)}
        for s,t in itertools.combinations(sorted(by),2):
            a,b=by[s],by[t]
            ca=np.repeat(a,len(b));cb=np.tile(b,len(a));valid=ca!=cb;ca,cb=ca[valid],cb[valid]
            if not len(ca):continue
            if len(ca)>128:
                sel=np.sort(rng.choice(len(ca),128,replace=False));ca,cb=ca[sel],cb[sel]
            g=len(gb);gb.append((int(key[2]),int(key[3])));gs.append(str(key[0]))
            rows.extend((ids[s],ids[t],int(x),int(y),g) for x,y in zip(ca,cb))
    if not rows:return None,{"pairs":0}
    z=np.array(rows,int);sa,sb,ca,cb,gi=z.T
    blocks=sorted(set(gb),key=keyhash);providers=sorted(set(gs),key=src_hash)
    bi={v:i for i,v in enumerate(blocks)};si={v:i for i,v in enumerate(providers)}
    b0=np.array([bi[v] for v in gb])[gi];s0=np.array([si[v] for v in gs])[gi]
    xy=ct[K].to_numpy(int);same=np.all(xy[ca]//100==xy[cb]//100,axis=1)
    if is_pilot:
        assert len(z)==31601 and len(blocks)==51 and len(providers)==40 and len(ct)==1796 and len(gb)==1626
        receipt=load(ROOT/"BASELINE_LC100_ALTERNATIVE_RECEIPT_V1.json")
        for mode,cols,p in [("terrain",["surface_elev_mean_m","surface_elev_sd_m"],"prior_terrain/cell_covariates.csv.gz"),("leaf",["lc100_broadleaf_class_fraction","lc100_needleleaf_class_fraction","lc100_mixed_class_fraction","lc100_other_forest_class_fraction"],"prior_alternative/baseline_lc100/cell_covariates.csv.gz")]:
            v=read(p,receipt["source_reports"][mode]["output_sha256"]);assert len(v)==1796 and not v.duplicated(K).any() and yes(v[mode+"_support"]).all()
            ct=ct.merge(v[K+cols],on=K,how="left",validate="one_to_one");base=base+cols
        assert ct.cell_index.tolist()==list(range(1796))
    else:assert same.all()
    z=z[same];b=b0[same];src=s0[same]
    if not len(z):return None,{"pairs":0}
    sa,sb,ca,cb,gi=z.T
    coarse=xy[ca]//100;assert np.array_equal(coarse,xy[cb]//100)
    # Nested block/square/group units, splitting old groups by square after fixed-pair selection.
    _,sq=np.unique(coarse,axis=0,return_inverse=True)
    _,group=np.unique(np.c_[gi,sq],axis=0,return_inverse=True)
    gb2=np.full(group.max()+1,-1,int);gsq=np.full(group.max()+1,-1,int);gb2[group]=b;gsq[group]=sq
    sqb=np.full(sq.max()+1,-1,int);sqb[sq]=b
    assert np.array_equal(gb2[group],b) and np.array_equal(gsq[group],sq) and np.array_equal(sqb[sq],b)
    raw=ct[base+["R50"]].to_numpy(float);assert np.isfinite(raw).all()
    A=np.eye(len(roster))[sa]-np.eye(len(roster))[sb]
    D=A if trait is None else A@trait[0];T=None if trait is None else A@trait[1]
    report={"pairs":len(z),"species":len(set(np.r_[sa,sb])),"candidate_species":len(roster),"blocks":len(set(b)),"providers":len(set(src)),"squares100":len(set(sq)),"endpoint_cells":len(set(np.r_[ca,cb])),"pair_groups":len(set(group)),"pairs50":int(np.all(xy[ca]//50==xy[cb]//50,axis=1).sum()),"pairs10":int(np.all(xy[ca]//10==xy[cb]//10,axis=1).sum())}
    q={"sa":sa,"sb":sb,"ca":ca,"cb":cb,"block":b,"src":src,"sq":sq,"group":group,"gb":gb2,"gsq":gsq,"sqb":sqb,"raw":raw,"A":A,"D":D,"T":T,"xy":xy,"nb":len(blocks),"ns":len(providers)}
    return q,report
def weights(q,mask):
    gi=q["group"];sq=q["sq"];b=q["block"]
    gn=np.bincount(gi[mask],minlength=len(q["gb"]));live=gn>0
    ngrp=np.bincount(q["gsq"][live],minlength=len(q["sqb"]))
    nsq=np.bincount(q["sqb"][ngrp>0],minlength=q["nb"])
    w=1/(gn[gi[mask]]*ngrp[sq[mask]]*nsq[b[mask]]*len(np.unique(b[mask])))
    assert np.isclose(w.sum(),1)
    return w
def objective(b,X,w):
    h=X@b
    return float(w@np.logaddexp(0,-h)+.1*(b@b)),X.T@(-w*expit(-h))+.2*b
def fit(q,tr,te):
    ca,cb=q["ca"],q["cb"];used=np.unique(np.r_[ca[tr],cb[tr]])
    raw=q["raw"];mu=raw[used].mean(0);sd=raw[used].std(0);zero=sd<1e-12;sd[zero]=1
    X=(raw-mu)/sd;X[:,zero]=0
    def build(mask,prof):
        diff=X[ca[mask]]-X[cb[mask]];B=diff[:,:-1];r=diff[:,-1]
        v=(q["D"][mask,:,None]*B[:,None,:]).reshape(mask.sum(),-1)
        if q["T"] is not None:v=np.column_stack([v,q["T"][mask,None]*B])
        if prof:v=np.column_stack([v,q["A"][mask]*r[:,None]])
        return np.ascontiguousarray(v)
    w=weights(q,tr);scores=[np.full(te.sum(),-math.log(2))]
    for prof in (False,True):
        a=build(tr,prof);b=build(te,prof)
        sol=minimize(objective,np.zeros(a.shape[1]),args=(a,w),method="L-BFGS-B",jac=True,options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        assert sol.success and np.isfinite(sol.x).all() and np.max(np.abs(sol.jac))<1e-5
        scores.append(-np.logaddexp(0,-b@sol.x))
    return np.stack(scores,axis=1)
def summary(q,sc,valid,fs=None):
    w=weights(q,valid);m=w@sc[valid]
    b=q["block"][valid];bw=np.bincount(b,weights=w,minlength=q["nb"]);live=bw>0
    bs=np.column_stack([np.bincount(b,weights=w*sc[valid,k],minlength=q["nb"]) for k in range(3)])[live]/bw[live,None]
    assert np.allclose(bs.mean(0),m)
    g=bs[:,2]-bs[:,1];loo=(g.sum()-g)/(len(g)-1)
    out={"pairs":int(valid.sum()),"blocks":int(live.sum()),"providers":len(set(q["src"][valid])),"species":len(set(np.r_[q["sa"][valid],q["sb"][valid]])),"scores":dict(zip(["N","B","F"],m.tolist())),"F_B":float(m[2]-m[1]),"F_N":float(m[2]-m[0]),"positive_blocks":int((g>0).sum()),"delete_one_block_range":[float(loo.min()),float(loo.max())]}
    if fs is not None:
        out["positive_folds"]=sum(x["F_B"]>0 for x in fs)
        out["primary_pass"]=bool(out["F_B"]>0 and out["F_N"]>0 and out["positive_folds"]>=math.ceil(.8*len(fs)) and out["positive_blocks"]/out["blocks"]>=.6 and loo.min()>0)
    return out
def evaluate(q,is_pilot,kind):
    b=q["block"];src=q["src"];fold=b%5;sf=src%5;sa,sb=q["sa"],q["sb"];ca,cb=q["ca"],q["cb"]
    allowed=None
    if is_pilot:
        old=load(ROOT/"OBSERVED_LABEL_TRANSFER_RECEIPT_V1.json")["source_and_block_transfer"]["folds"]
        allowed={v["fold"] for v in old};assert len(allowed)==15
    sc=np.full((len(b),3),np.nan);fs=[];skips=[]
    for k in range(5):
        for h in ([None] if kind=="spatial" else range(5)):
            label=f"block{k+1}" if h is None else f"block{k+1}_source{h+1}"
            if h is not None and allowed is not None and label not in allowed:continue
            te=fold==k;tr=fold!=k
            if h is not None:te&=sf==h;tr&=sf!=h
            known=not (set(np.r_[sa[te],sb[te]])-set(np.r_[sa[tr],sb[tr]]))
            if te.sum()<10 or tr.sum()<300 or len(set(b[te]))<3 or len(set(b[tr]))<10 or not known:
                skips.append({"fold":label,"training_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"training_blocks":len(set(b[tr])),"test_blocks":len(set(b[te])),"known_taxa":known});continue
            assert not set(b[tr])&set(b[te]) and not set(np.r_[ca[tr],cb[tr]])&set(np.r_[ca[te],cb[te]])
            if h is not None:assert not set(src[tr])&set(src[te])
            assert not np.isfinite(sc[te]).any()
            x=fit(q,tr,te);sc[te]=x;v=weights(q,te)@x
            fs.append({"fold":label,"pairs":int(te.sum()),"blocks":len(set(b[te])),"F_B":float(v[2]-v[1]),"F_N":float(v[2]-v[0])})
            print("V31_FOLD",kind,label,flush=True)
    valid=np.isfinite(sc).all(1)
    out={"status":"FOLD_SUPPORT_STOP","scored_pairs":int(valid.sum()),"scored_fraction":float(valid.mean()),"scored_blocks":len(set(b[valid])),"scored_providers":len(set(src[valid])),"folds":fs,"skipped":skips}
    if len(fs)<(5 if kind=="spatial" else 12) or valid.mean()<(1 if kind=="spatial" else .8) or len(set(b[valid]))<30 or len(set(src[valid]))<10:return out
    out.update(status="scored",**summary(q,sc,valid,fs))
    out["nested_subsets"]={}
    for g in (50,10):
        m=valid&np.all(q["xy"][ca]//g==q["xy"][cb]//g,axis=1)
        out["nested_subsets"][str(g)]={"pairs":int(m.sum()),"blocks":len(set(b[m]))}
        if m.sum()>=200 and len(set(b[m]))>=10:out["nested_subsets"][str(g)].update(summary(q,sc,m))
    return out
def main():
    o={"stage":"continental within-100km structural information","status":"START","limits":["fixed occurrence snapshot, not independent biological replicate of pilot","conditional recorded-label comparisons not common survey effort or occupancy","same coarse square implies any coarse-constant species-specific structural contrast cancels","not whole-model spatial aggregation or actual flight height","broad primary conventional baseline lacks DSM/LC100; adjusted pilot sensitivity","constructed pairs nonindependent, block-balanced scoring"]}
    o["cohorts"]={}
    for tag,fn in (("broad",broad),("adjusted_pilot",pilot)):
        r={};o["cohorts"][tag]=r
        try:
            d,nm,base,trait=fn(o)
            q,s=construct(d,nm,base,trait,tag=="adjusted_pilot")
            r["support"]=s
            if q is None or s["species"]<10 or s["pairs"]<5000 or s["blocks"]<30 or s["squares100"]<30 or s["providers"]<10:r["status"]="PAIR_SUPPORT_STOP"
            else:
                r["status"]="ADMITTED";r["baseline_features"]=base;save(o)
                r["tests"]={}
                for kind in ("spatial","strict_source_block"):
                    r["tests"][kind]=evaluate(q,tag=="adjusted_pilot",kind);save(o)
                r["primary_pass"]=all(x.get("primary_pass",False) for x in r["tests"].values());r["status"]="COMPLETE"
        except Exception as e:r["status"]="STOP";r["error_type"]=type(e).__name__
        save(o)
    o["primary_pass"]=o["cohorts"]["broad"].get("primary_pass",False)
    o["adjusted_pilot_sensitivity_pass"]=o["cohorts"]["adjusted_pilot"].get("primary_pass",False)
    o["status"]="COMPLETE";save(o)
if __name__=="__main__":main()
