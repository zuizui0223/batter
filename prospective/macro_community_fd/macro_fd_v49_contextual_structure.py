"""V49 fixed European snapshot: climate-context moderation of recorded-label R50 slopes."""
from pathlib import Path
from collections import Counter
import itertools,hashlib,json,math
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from scipy.special import expit
from scipy.optimize import minimize

OUT=Path("macro_fd_v49_result.json")
PINS={
 "fixed_environment/all_bat_species_cell_source_year_environment.csv.gz":"85ad737229aa7b10720a8d5c8bd0ea389f63f908c37871c7ce46ae87c9bed1d6",
 "holdout/fixed_source_cell_year_holdout_masks.csv.gz":"6796dcc358dd1990cb3cca25b95fe068b52cce7a979ff8602ce639c5708e4b96",
 "observation/source_cell_year_observation_flags.csv.gz":"de971292065a8aee3491880adb00a5623efae61bc83b2bd2ae4d663b45edf0f0"}
K=["cell_x","cell_y"];G=["dataset_key","year","bx","by"]
JOIN=["species","snapshot_species_key",*K,"dataset_key","year","license"]
BASE=["bio1","bio4","bio5","bio6","bio12","bio15",*[f"worldcover_class_{i}_fraction" for i in [10,20,30,40,50]],"GVSM_area_mean_RH98_m"]
FEAT=BASE+["R50"]
CONTEXT=["bio1","bio12"]
MODELS=["N","B","V","C","F","M"]
NBASE=len(BASE)
NF=3*len(FEAT)
# Features per species: local baseline, R50, baseline*context1,
# baseline*context2, R50*context1 and R50*context2.
BC=list(range(NBASE))
VC=list(range(NBASE+1))
CC=BC+list(range(NBASE+1,3*NBASE+1))
FC=VC+list(range(NBASE+1,3*NBASE+1))
MC=list(range(NF))
COLS={"B":BC,"V":VC,"C":CC,"F":FC,"M":MC}
SEED=20261125

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist() if isinstance(x,np.ndarray) else str(x))+"\n")
    print("V49_STAGE",o["status"],flush=True)

def read(p):
    return pd.read_csv(p,dtype={k:str for k in ["species","species_key","snapshot_species_key","legacy_gbif_species_key","dataset_key","year","license"]},keep_default_na=False,low_memory=False)

def boolcol(d,k):
    x=d[k].astype(str).str.lower();assert x.isin(["true","false"]).all(),k
    return x.eq("true")

def prepare(o):
    for p,h in PINS.items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h,p
    o["input_sha256"]=PINS
    env,mask,flags=[read(p) for p in PINS]
    assert env.records.sum()==mask.records.sum()==flags.records.sum()==219960
    for d in (env,mask,flags):assert not d.duplicated(JOIN).any()
    mask=mask[JOIN+["records","trait_match","training_latitude","north_extrapolation"]].rename(columns={"records":"mask_records","trait_match":"mask_trait_match","training_latitude":"mask_training_latitude","north_extrapolation":"mask_north_extrapolation"})
    flags=flags[JOIN+["records","flag_explicit_captive","flag_roost_context"]].rename(columns={"records":"flag_records"})
    q=env.merge(mask,on=JOIN,validate="one_to_one").merge(flags,on=JOIN,validate="one_to_one")
    assert len(q)==len(env) and q.records.eq(q.mask_records).all() and q.records.eq(q.flag_records).all()
    assert q.flag_explicit_captive.sum()==0 and q.flag_roost_context.sum()==684
    assert q.flag_roost_context.between(0,q.records).all()
    q["screened_records"]=q.records-q.flag_roost_context
    q["species_key"]=q.legacy_gbif_species_key
    match=boolcol(q,"provisional_trait_match")&q.species_key.ne("")
    assert boolcol(q,"mask_trait_match").equals(boolcol(q,"provisional_trait_match"))
    south=boolcol(q,"training_latitude_support");north=boolcol(q,"north_extrapolation")
    assert boolcol(q,"mask_training_latitude").equals(south) and boolcol(q,"mask_north_extrapolation").equals(north)
    assert not (south&north).any()
    assert (q.bx==q.cell_x//200).all() and (q.by==q.cell_y//200).all()
    forest=boolcol(q,"forest_profile_support")
    # Context uses all available forest cells, including labels outside roster.
    c=q.loc[forest,K+["bx","by",*FEAT]].copy();c[FEAT]=c[FEAT].apply(pd.to_numeric,errors="raise")
    assert np.isfinite(c[FEAT]).all().all()
    c=c.drop_duplicates();assert not c.duplicated(K).any()
    ctx=c.groupby(["bx","by"])[CONTEXT].mean()
    common=match&forest&q.screened_records.gt(0)&q.dataset_key.ne("")&q.year.str.fullmatch(r"20[0-9]{2}")
    support=q.loc[match&forest&south&q.screened_records.gt(0),["species_key",*K,"bx","by"]].drop_duplicates()
    sp=[]
    for k,v in support.groupby("species_key",sort=True):
        n=len(v);nb=int(v.groupby(["bx","by"]).size().ge(5).sum())
        sp.append({"species_key":k,"cells":n,"blocks_ge5":nb,"pass":bool(n>=30 and nb>=4)})
    roster=sorted(x["species_key"] for x in sp if x["pass"])
    assert len(roster)==16,("fixed south roster",len(roster))
    a=q.loc[common&south&q.species_key.isin(roster)].copy()
    forbidden_sources=set(a.dataset_key)
    forbidden_blocks=set(zip(a.bx,a.by))
    north_known=q.loc[common&north&q.species_key.isin(roster)].copy()
    external=north_known.loc[~north_known.dataset_key.isin(forbidden_sources)&~pd.Series(list(zip(north_known.bx,north_known.by)),index=north_known.index).isin(forbidden_blocks)].copy()
    assert not set(external.dataset_key)&forbidden_sources and not set(zip(external.bx,external.by))&forbidden_blocks
    o["source_support"]={"snapshot_records":int(q.records.sum()),"roost_flags":int(q.flag_roost_context.sum()),"forest_context_cells":len(c),"context_blocks":len(ctx),"southern_roster":sp,"roster":roster,
        "primary_rows":len(a),"primary_screened_records":int(a.screened_records.sum()),"primary_cells":int(a[K].drop_duplicates().shape[0]),"primary_sources":len(forbidden_sources),"primary_blocks":len(forbidden_blocks),
        "north_known_rows":len(north_known),"external_rows":len(external),"external_screened_records":int(external.screened_records.sum()),"external_cells":int(external[K].drop_duplicates().shape[0]),"external_sources":int(external.dataset_key.nunique()),"external_blocks":len(set(zip(external.bx,external.by)))}
    return a,external,roster,ctx

def pairs(d,roster,ctx):
    ix={s:i for i,s in enumerate(roster)}
    d=d.copy();d[FEAT]=d[FEAT].apply(pd.to_numeric,errors="raise")
    assert np.isfinite(d[FEAT]).all().all()
    cells=d[K+FEAT].drop_duplicates().sort_values(K).reset_index(drop=True)
    assert not cells.duplicated(K).any()
    cells["cell_index"]=np.arange(len(cells))
    d=d.merge(cells[K+["cell_index"]],on=K,validate="many_to_one").drop_duplicates(["species_key","cell_index",*G]).sort_values([*G,"species_key","cell_index"])
    rng=np.random.default_rng(SEED);z=[];gb=[];sources=[]
    for key,v in d.groupby(G,sort=True):
        by={s:np.sort(w.cell_index.unique()) for s,w in v.groupby("species_key",sort=True)}
        for s,t in itertools.combinations(sorted(by),2):
            a,b=by[s],by[t];ca=np.repeat(a,len(b));cb=np.tile(b,len(a))
            keep=ca!=cb;ca,cb=ca[keep],cb[keep]
            if not len(ca):continue
            if len(ca)>128:
                sel=np.sort(rng.choice(len(ca),128,replace=False));ca,cb=ca[sel],cb[sel]
            group=len(gb);gb.append((int(key[2]),int(key[3])));sources.append(str(key[0]))
            z.extend((ix[s],ix[t],int(x),int(y),group) for x,y in zip(ca,cb))
    z=np.asarray(z,int).reshape(-1,5);sa,sb,ca,cb,gi=z.T
    blocks=sorted(set(gb));bm={v:k for k,v in enumerate(blocks)};group_block=np.array([bm[b] for b in gb],int)
    context=np.array([ctx.loc[b].to_numpy(float) for b in blocks],float).reshape(-1,2)
    assert np.isfinite(context).all()
    return {"sa":sa,"sb":sb,"ca":ca,"cb":cb,"gi":gi,"block":group_block[gi],"gb":group_block,"blocks":np.array(blocks,int).reshape(-1,2),"sources":np.array(sources,str)[gi],"nb":len(blocks),"ng":len(gb),"raw":cells[FEAT].to_numpy(float),"context":context,"n":len(z),"ns":len(roster)}

def taxa(d,m):return set(np.r_[d["sa"][m],d["sb"][m]].tolist())
def support(d,m):
    return {"pairs":int(np.sum(m)),"blocks":int(np.unique(d["block"][m]).size),"providers":int(np.unique(d["sources"][m]).size),"taxa":len(taxa(d,m)),"cells":int(np.unique(np.r_[d["ca"][m],d["cb"][m]]).size)}
def allm(d):return np.ones(d["n"],bool)
def weights(d,m,tile=None):
    gn=np.bincount(d["gi"][m],minlength=d["ng"]);bc=np.bincount(d["gb"][gn>0],minlength=d["nb"])
    live=np.flatnonzero(bc>0);bb=d["block"][m]
    w=1/(bc[bb]*gn[d["gi"][m]])
    if tile is None:w/=len(live)
    else:
        n=np.bincount(tile[live]);nt=int(np.count_nonzero(n));w/=nt*n[tile[bb]]
    assert np.isclose(w.sum(),1)
    return w
def transform(d,m):
    x=d["raw"][np.unique(np.r_[d["ca"][m],d["cb"][m]])]
    c=d["context"][np.unique(d["block"][m])]
    xm=x.mean(0);xs=x.std(0);cm=c.mean(0);cs=c.std(0)
    x0=xs<=1e-12;c0=cs<=1e-12;xs[x0]=1;cs[c0]=1
    return xm,xs,x0,cm,cs,c0,c.min(0),c.max(0)
def design(d,m,t):
    xm,xs,x0,cm,cs,c0,_,_=t
    diff=(d["raw"][d["ca"][m]]-d["raw"][d["cb"][m]])/xs;diff[:,x0]=0
    context=(d["context"][d["block"][m]]-cm)/cs;context[:,c0]=0
    V=np.column_stack([diff,context[:,0,None]*diff[:,:NBASE],context[:,1,None]*diff[:,:NBASE],context*diff[:,-1,None]])
    assert V.shape[1]==NF and np.isfinite(V).all()
    n=len(V);j=np.arange(NF)[None,:]
    cols=np.column_stack([d["sa"][m,None]*NF+j,d["sb"][m,None]*NF+j])
    rows=np.repeat(np.arange(n),2*NF)
    return csr_matrix((np.column_stack([V,-V]).ravel(),(rows,cols.ravel())),shape=(n,NF*d["ns"]))
def score_fit(X,Y,w):
    def objective(b):
        h=X@b
        return float(w@np.logaddexp(0,-h)+.1*(b@b)),np.asarray(X.T@(-w*expit(-h))).ravel()+.2*b
    f=minimize(objective,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-8})
    assert f.success and np.linalg.norm(objective(f.x)[1],ord=np.inf)<1e-5,str(f.message)
    return -np.logaddexp(0,-Y@f.x)
def fit(d,tr,e,te):
    t=transform(d,tr);X=design(d,tr,t);Y=design(e,te,t);w=weights(d,tr)
    assert X.shape[0]==int(tr.sum()) and Y.shape[0]==int(te.sum())
    score=[np.full(Y.shape[0],-np.log(2))]
    for k in MODELS[1:]:
        col=(np.arange(d["ns"])[:,None]*NF+np.array(COLS[k])[None,:]).ravel()
        score.append(score_fit(X[:,col],Y[:,col],w))
    c=e["context"][e["block"][te]];extra=((c<t[-2])|(c>t[-1])).any(1)
    return np.column_stack(score),extra
def tiles(d,grain):
    v=d["blocks"]//grain
    _,inv=np.unique(v,axis=0,return_inverse=True)
    return inv
def evaluate(d,grain,strict=False):
    tile=tiles(d,grain);r=tile[d["block"]];sources=sorted(set(d["sources"]),key=lambda s:hashlib.sha256(s.encode()).hexdigest())
    mp={s:i%5 for i,s in enumerate(sources)};sf=np.array([mp[x] for x in d["sources"]])
    o={"grain_km":grain*200,"strict":strict,"attempted":[]}
    admitted=[];covered=np.zeros(d["n"],bool)
    for reg in sorted(set(r)):
        for f in (range(5) if strict else [None]):
            te0=(r==reg)&((sf==f) if strict else True);tr=(r!=reg)&((sf!=f) if strict else True)
            used=taxa(d,tr)
            te=te0&np.isin(d["sa"],list(used))&np.isin(d["sb"],list(used))
            a,b,c=support(d,tr),support(d,te0),support(d,te)
            retain=c["pairs"]/b["pairs"] if b["pairs"] else 0.
            ok=(a["pairs"]>=1000 and a["blocks"]>=10 and a["taxa"]>=8 and c["pairs"]>=(50 if strict else 100) and c["blocks"]>=(2 if strict else 3) and c["taxa"]>=(3 if strict else 5) and retain>=.8)
            info={"tile":int(reg),"source_fold":f,"train":a,"test_before":b,"test":c,"retained":retain,"admitted":bool(ok)};o["attempted"].append(info)
            if not ok:continue
            assert not set(d["block"][tr])&set(d["block"][te])
            assert not set(np.r_[d["ca"][tr],d["cb"][tr]])&set(np.r_[d["ca"][te],d["cb"][te]])
            if strict:assert not set(d["sources"][tr])&set(d["sources"][te])
            assert not np.any(covered&te);covered|=te;admitted.append((tr,te,info))
    u=support(d,covered);nt=len(np.unique(r[covered]));frac=float(covered.mean())
    o.update(support=u,admitted_intersections=len(admitted),tiles=nt,coverage=frac)
    if nt<4 or u["blocks"]<20 or frac<.7 or u["taxa"]<10 or (strict and len(admitted)<10):
        o["status"]="SUPPORT_STOP";return o
    sc=np.full((d["n"],len(MODELS)),np.nan);ex=np.zeros(d["n"],bool)
    for tr,te,info in admitted:
        s,e=fit(d,tr,d,te);sc[te]=s;ex[te]=e
        info["scores"]=dict(zip(MODELS,(weights(d,te)@s).tolist()))
    o.update(summarize(d,covered,sc,ex,tile))
    return o
def summarize(d,m,sc,extra,tile=None):
    w=weights(d,m,tile);s=sc[m];bb=d["block"][m]
    assert np.isfinite(s).all()
    sw=w@s;gains={k:float(sw[-1]-sw[MODELS.index(k)]) for k in ["F","V","C","N"]}
    den=np.bincount(bb,weights=w,minlength=d["nb"]);live=np.flatnonzero(den>0)
    dg=s[:,-1]-s[:,MODELS.index("F")]
    bg=np.bincount(bb,weights=w*dg,minlength=d["nb"])[live]/den[live]
    overall=float(w@dg);omit=(overall-den[live]*bg)/(1-den[live])
    assert abs(overall-gains["F"])<1e-10
    good=all(g>0 for g in gains.values()) and np.mean(bg>0)>=.6 and omit.min()>0
    o={"status":"SCORED","scores":dict(zip(MODELS,sw.tolist())),"M_minus":gains,
       "positive_blocks":int(np.sum(bg>0)),"scored_blocks":len(bg),"delete_one_block_gain_range":[float(omit.min()),float(omit.max())],
       "block_gain_quantiles":np.quantile(bg,[0,.25,.5,.75,1]).tolist(),"context_extrapolation_fraction":float(w@extra[m].astype(float))}
    if tile is not None:
        tt=tile[bb];td=np.bincount(tt,weights=w);ti=np.flatnonzero(td>0)
        tg=np.bincount(tt,weights=w*dg)[ti]/td[ti]
        oo=(overall-td[ti]*tg)/(1-td[ti])
        o.update(positive_tiles=int(np.sum(tg>0)),scored_tiles=len(tg),tile_gains=tg.tolist(),delete_one_tile_gain_range=[float(oo.min()),float(oo.max())])
        good=good and np.mean(tg>0)>=.75 and oo.min()>0
    o["pass"]=bool(good);return o
def main():
    o={"status":"START","stage":"V49 context-dependent R50 recorded-label response","limits":["single reused fixed snapshot, no independent survey","GVSM R50 predicted, not flight altitude","sampled-cell block context","species identity model, not trait or causal plasticity","north extrapolation outside structural training latitude"]}
    try:
        a,b,roster,ctx=prepare(o);d=pairs(a,roster,ctx);e=pairs(b,roster,ctx)
        o["pair_support"]={"primary":support(d,allm(d)),"north":support(e,allm(e))}
        o["status"]="SUPPORT_AUDITED";save(o)
        s=o["pair_support"]["primary"]
        if s["pairs"]<1000 or s["blocks"]<20 or s["taxa"]<10 or s["providers"]<10:
            o["status"]="PRIMARY_SUPPORT_STOP";save(o);return
        o["tests"]={}
        for k,g,strict in [("region600",3,False),("region1000",5,False),("strict600",3,True)]:
            o["tests"][k]=evaluate(d,g,strict);o["status"]="COMPLETE_"+k;save(o)
        s=o["pair_support"]["north"];tr=allm(d);m=allm(e)
        m=m&np.isin(e["sa"],list(taxa(d,tr)))&np.isin(e["sb"],list(taxa(d,tr)))
        s=support(e,m)
        if s["pairs"]>=1000 and s["blocks"]>=10 and s["providers"]>=5 and s["taxa"]>=8:
            assert not set(map(tuple,d["blocks"]))&set(map(tuple,e["blocks"])) and not set(d["sources"])&set(e["sources"])
            sc=np.full((e["n"],len(MODELS)),np.nan);extra=np.zeros(e["n"],bool);sc[m],extra[m]=fit(d,tr,e,m)
            o["north"]={"support":s,**summarize(e,m,sc,extra)}
        else:o["north"]={"status":"SUPPORT_STOP","support":s}
        o["primary_pass"]=all(v.get("pass",False) for v in o["tests"].values())
        o["north_pass"]=o["north"].get("pass",False)
        o["status"]="COMPLETE";save(o)
        print("V49_SUMMARY",json.dumps({"pair_support":o["pair_support"],"tests":{k:{a:b for a,b in v.items() if a!="attempted"} for k,v in o["tests"].items()},"north":o["north"],"primary_pass":o["primary_pass"]}),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(ex).__name__
        if isinstance(ex,(AssertionError,ValueError,KeyError)):o["validation"]=str(ex)[:250]
        save(o);raise
if __name__=="__main__":main()
