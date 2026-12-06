"""B58E1/E2 exploratory diet and independent AfroBaT habitat contrast.
Original source hashes; identical B58 cells; no independent plant availability claim."""
import ast,hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
import stage_b58b_score as b
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def require(ok,msg):
    if not bool(ok):raise ValueError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def recover(file,pin,ns):
    raw=(ROOT/file).read_bytes();require(sha(raw)==pin,file+" archive hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,file+" CRC")
        out={}
        for n in ns:
            h=[x for x in z.namelist() if x.endswith(n)];require(len(h)==1,n+" unique")
            out[n]=z.read(h[0])
        return out
def close(x,y,msg,tol=1e-8):require(np.allclose(x,y,rtol=1e-7,atol=tol),msg)
def quant(x):
    x=np.asarray(x);x=x[np.isfinite(x)]
    return np.quantile(x,[.025,.975]).tolist() if len(x)>=.95*b.NBOOT else None
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
def blob(raw):return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
def save_json(x):return json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
# Reuse verified numerical helpers only, no execution of earlier effects or source loaders.
p0=Path(__file__).with_name("stage_b58d_lineage_diet_traits.py")
raw=p0.read_bytes();require(blob(raw)=="44abc8c0dbb4956d762ba63d2ff9b9318eb298b8","B58D helper blob")
wanted={"groups","reference","design","slopes_boot","permutation","null_summary","pack_regions"}
nodes=[x for x in ast.parse(raw).body if isinstance(x,ast.FunctionDef) and x.name in wanted]
require(len(nodes)==len(wanted),"verified helper set")
exec(compile(ast.Module(body=nodes,type_ignores=[]),str(p0),"exec"),globals())
S=recover("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65",["h1_parent_results.csv","result.json","primary_h1_bootstrap.csv"])
P=recover("support.zip","6981b04e908f48593262c2e379a01ba07afde86df25c3368a9a523ee04b708ea",["support_plan.json"])
R=recover("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])["all_bat_range_cache.npz"]
T=recover("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])
p=json.loads(P["support_plan.json"]);old=json.loads(S["result.json"])
require(sha(P["support_plan.json"])==old["support_plan_sha256"],"support hash")
require(sha(R)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R),allow_pickle=False) as a:
    names=a["names"];fam=a["family"];gen=a["genus"];M0=np.unpackbits(a["packed"],axis=1,count=51120)
require(len(names)==1141 and len(set(names))==1141 and M0.shape==(1141,51120),"range source")
D=pd.read_csv(io.BytesIO(S["h1_parent_results.csv"])).sort_values("parent_id").reset_index(drop=True)
require(len(D)==3774 and D.parent_id.is_unique,"exact H1 cells")
M=sparse.csr_matrix(M0[:,D.parent_id.to_numpy(int)].T.astype(float))
N=np.asarray(M.sum(1)).ravel();Y=np.log1p(N);close(N,D.richness,"richness replay");close(Y,D.log_all_richness,"total response replay")
loc={n:i for i,n in enumerate(names)}
diet=np.full((len(names),3),np.nan);st=np.full(len(names),"unknown",dtype="U12")
for v in json.loads(T["strategy_source_mapping.json"]):
    j=loc[v["species"]];require(st[j]=="unknown" and v["family"]==fam[j] and v["genus"]==gen[j],"exact taxonomy")
    diet[j]=v["diet"];st[j]=v["stratum"]
known=np.isfinite(diet).all(1);require(known.sum()==1035 and (diet[known]>=0).all(),"known diet roster")
close(diet[known].sum(1),1,"diet normalization")
close(np.asarray(M[:,known].sum(1)).ravel(),D.known_richness,"known counts")
alpha=np.divide(Y,N,out=np.zeros(len(N)),where=N>0)
def regrows(r):return np.flatnonzero(D.region.to_numpy()==r)
def diet_all():
    # Three compositional diet fractions plus unknown: exact additive full-richness partition.
    base=np.column_stack([alpha[:,None]*(M[:,known]@diet[known]),alpha*np.asarray(M[:,~known].sum(1)).ravel()])
    close(base.sum(1),Y,"diet allocation")
    co=[];dr=[];regions={};subco=[];subdr=[];subregs={}
    partnames=["total","plant","vertebrate","invertebrate","unknown"]
    # Separate actual plant allocation into regional family and genus references, Ar and non-Ar,
    # and the two focal families (exact joint allocation).
    pn=["total","plant_family","plant_genus_within_family","plant_species_within_genus","other_diet_unknown"]
    jointnames=["Ar_Phyllostomidae","Ar_Pteropodidae","Ar_other","nonAr_Phyllostomidae","nonAr_Pteropodidae","nonAr_other"]
    jointco=[];jointdr=[];jreg={}
    for r in b.support_regions(p["arms"]["primary"]["h1"]):
        ids=regrows(r);a=D.iloc[ids];info=p["arms"]["primary"]["h1"][r];cols=info["columns"]
        require(sorted(a.parent_id.to_list())==sorted(info["parent_ids"]),"frozen roster")
        q,v=slopes_boot(a,cols,5,Y[ids,None],base[ids,None,:]);close(q[0,0],old["arms"]["primary"]["h1"]["regions"][r]["F"],"H1 replay")
        co.append(q);dr.append(v);regions[r]={"cells":len(ids),"F":q[0].tolist(),"ci95":[quant(v[:,0,k]) for k in range(q.shape[1])]}
        act=known&(np.asarray(M[ids].sum(0)).ravel()>0);K=M[ids][:,act];z=diet[act,0,None]
        f=reference(z,fam[act]);g=reference(z,gen[act])
        comp=alpha[ids,None]*(K@np.column_stack([f,g-f,z-g]))
        close(comp.sum(1),base[ids,0],"plant hierarchy")
        comp=np.column_stack([comp,Y[ids]-base[ids,0]])
        q,v=slopes_boot(a,cols,5,Y[ids,None],comp[:,None,:]);subco.append(q);subdr.append(v)
        subregs[r]={"F":q[0].tolist(),"ci95":[quant(v[:,0,k]) for k in range(q.shape[1])]}
        jj=[]
        for arm in [st=="Ar",st!="Ar"]:
            for family in [fam=="Phyllostomidae",fam=="Pteropodidae",~np.isin(fam,["Phyllostomidae","Pteropodidae"])]:
                k=known&arm&family;jj.append(alpha[ids]*(M[ids][:,k]@diet[k,0]))
        jj=np.column_stack(jj);close(jj.sum(1),base[ids,0],"joint plant partition")
        comp=np.column_stack([jj,Y[ids]-base[ids,0]])
        q,v=slopes_boot(a,cols,5,Y[ids,None],comp[:,None,:]);jointco.append(q);jointdr.append(v);jreg[r]={"F":q[0].tolist()}
    replay=np.mean(dr,axis=0)[:,0,0];saved=pd.read_csv(io.BytesIO(S["primary_h1_bootstrap.csv"])).slope
    close(replay,saved,"original bootstrap replay",1e-7)
    return {"diet":pack_regions(co,dr,["richness"],partnames,regions),
            "plant_hierarchy":pack_regions(subco,subdr,["richness"],pn,subregs),
            "plant_joint":pack_regions(jointco,jointdr,["richness"],["total"]+jointnames+["other_diet_unknown"],jreg)}
def cwm():
    # Same original H2 fixed support; continuous plant share, not binary mixed diet.
    q=[];dr=[];reg={};nulls={"family":[],"genus":[]};obs={k:[] for k in nulls};ri={k:{} for k in nulls}
    roster=p["arms"]["primary"]["h2"]
    for r in b.support_regions(roster):
        ids=np.flatnonzero(D.parent_id.isin(roster[r]["parent_ids"]).to_numpy());a=D.iloc[ids];cols=roster[r]["columns"]
        act=known&(np.asarray(M[ids].sum(0)).ravel()>0);K=M[ids][:,act];n=np.asarray(K.sum(1)).ravel();W=K.multiply(1/n[:,None]).tocsr()
        z=diet[act];v=z[:,0,None];f=reference(v,fam[act]);g=reference(v,gen[act]);yy=W@v;part=np.stack([W@f,W@(g-f),W@(v-g)],axis=2)
        o,draw=slopes_boot(a,cols,5,yy,part)
        if o is None:reg[r]={"status":"STOP","reason":"constant diet share"};continue
        q.append(o);dr.append(draw);w,x,xs,L=design(a,cols,5);ys=b.moments(yy,w)[1]
        sp=np.asarray(W.T@L).ravel()[:,None]/ys[0]
        reg[r]={"status":"PASS","cells":len(a),"active_taxa":int(act.sum()),"F":o[0].tolist(),"ci95":[quant(draw[:,0,k]) for k in range(o.shape[1])]}
        for key,group,ref in [("family",fam[act],f),("genus",gen[act],g)]:
            # Whole 3-vector permutations, primary plant axis coefficient only.
            coef=np.column_stack([sp,np.zeros((len(v),2))]);o0=np.sum(sp*(v-ref),axis=0)
            dd,ii=permutation(z,group,coef,[b.SEED,b.REGIONS.index(r),41],np.sum(coef*z,axis=0))
            dd=dd[:,0:1]-np.sum(sp*ref,axis=0)
            nulls[key].append(dd);obs[key].append(o0);ri[key][r]=ii
    if not q:return {"status":"STOP","regions":reg}
    result=pack_regions(q,dr,["plant_share"],["total","family","genus_within_family","species_within_genus"],{r:v for r,v in reg.items() if v["status"]=="PASS"})
    result["regions_all"]=reg;result["nulls"]={}
    for key in nulls:
        z=np.mean(nulls[key],axis=0);o=np.mean(obs[key],axis=0)
        result["nulls"][key]={**null_summary(z,o),"regional":ri[key]}
        pd.DataFrame(z,columns=["plant_residual"]).to_csv(OUT/f"plant_{key}_null.csv",index=False)
    result["status"]="PASS" if len(q)>=4 else "REGIONAL_ONLY"
    return result
def afro():
    # Reuse exact audited B54 original source parsing/quarantine, not its model.
    f=Path(__file__).with_name("stage_b54_afrobat_full_macro.py");raw=f.read_bytes();require(blob(raw)=="b105de586a20d079b7c0c518f53518ecab067fd6","B54 source parser")
    x=raw.decode().split("# Original AfroBaT archive and complete cross-table audit.",1)[1].split("# Source range and observed vegetation-profile alignment.",1)[0]
    env={"root":ROOT,"Path":Path,"hashlib":hashlib,"io":io,"zipfile":zipfile,"pd":pd,"np":np,"sha":sha,"norm":norm,"names":names}
    exec(compile(x,str(f),"exec"),env)
    ai=env["ai"];vv=env["validname"];labs=env["labels"];j=np.maximum(ai,0)
    hab,hk=labs["habitat"];tro,tk=labs["trophic"]
    result={}
    for arm,cov,grain in [("primary",.25,5),("strict12",.25,5),("coverage50",.5,5),("block10",.25,10)]:
        keep=vv["strict" if arm=="strict12" else "primary"]&hk[j]&tk[j]
        H=hab[j[keep]];T=tro[j[keep]];open0=(H[:,2]-H[:,0])[:,None]
        ids=regrows("Africa");K=M[ids][:,keep];n=np.asarray(K.sum(1)).ravel();cover=n/np.maximum(N[ids],1)
        m=(n>=5)&(cover>=cov);ids=ids[m];K=K[m];n=n[m];cover=cover[m]
        a=D.iloc[ids].copy();support={"cells":len(a),"candidate_taxa":int(keep.sum()),"blocks5":len(np.unique(b.blocks(a,5))),"blocks10":len(np.unique(b.blocks(a,10)))}
        if not b.spatial_admission(a):result[arm]={**support,"status":"SUPPORT_STOP"};continue
        active=np.asarray(K.sum(0)).ravel()>0;K=K[:,active];H=H[active];T=T[active];open0=open0[active];fams=fam[keep][active]
        W=K.multiply(1/n[:,None]).tocsr();Tmean=W@T;Yopen=W@open0
        a["log_known_richness"]=np.log(n);a["known_coverage"]=cover
        tn=["afro_insect","afro_fruit","afro_nectar","afro_carnivore"]
        for i,nm in enumerate(tn):a[nm]=Tmean[:,i]
        w=b.weight(a,grain);base=b.clean(a,b.BREADTH,w);full=b.clean(a,b.BREADTH+tn,w)
        if base["status"]!="PASS" or full["status"]!="PASS":result[arm]={**support,"status":"RANK_STOP","base":base,"full":full};continue
        group=np.array([f+"|"+",".join(str(int(v*2)) for v in t) for f,t in zip(fams,T)])
        ref=reference(open0,group)
        species_parts=np.stack([reference(open0,fams),ref-reference(open0,fams),open0-ref],axis=2)
        cp=np.stack([W@species_parts[:,:,i] for i in range(3)],axis=2)
        o,q=slopes_boot(a,full["columns"],grain,Yopen,cp)
        o0,q0=slopes_boot(a,base["columns"],grain,Yopen,cp)
        if o is None or o0 is None:result[arm]={**support,"status":"CONSTANT_OUTCOME"};continue
        q0out={"without_diet_controls":o0[0].tolist(),"with_diet_controls":o[0].tolist(),"ci95":[quant(q[:,0,k]) for k in range(o.shape[1])]}
        diets={}
        for k in [1,2]:
            # ordinal resource trait mean, separately with common habitat/trophic roster.
            fit=b.fit(a,Tmean[:,k],base["columns"],grain)
            if fit is not None:
                bb=b.boot_region(a,Tmean[:,k],base["columns"],grain);diets[tn[k]]={"F":fit["std"][b.F],"ci95":quant(bb)}
            else:diets[tn[k]]={"status":"CONSTANT"}
        w,x,xs,L=design(a,full["columns"],grain);ys=b.moments(Yopen,w)[1];sp=np.asarray(W.T@L).ravel()[:,None]/ys[0]
        obs=np.sum(sp*(open0-ref),axis=0);close(obs,o[:,3],"Afro null replay")
        # Shuffle whole ordinal habitat vectors within family × exact trophic profile; derive openness.
        # Openness is a linear contrast; shuffling full-vector preserves that contrast exactly.
        coef=np.column_stack([-sp,np.zeros_like(sp),sp]);permdraw,ii=permutation(H,group,coef,[b.SEED,4,55],np.sum(sp*open0,axis=0))
        nn=null_summary(permdraw.sum(1)[:,None]-np.sum(sp*ref,axis=0),obs)
        result[arm]={**support,"status":"PASS","active_taxa":int(active.sum()),"weighted_coverage":float(w@cover),"diet_scores":diets,
            "openness_parts":["total","family","trophic_within_family","species_within_family_trophic"],
            "openness":q0out,"null":{**nn,"exchangeability":ii}}
    return result
result={"stage":"B58E E1/E2 exploratory","original_H1_H2_supported":False,"diet_all":diet_all(),"conditional_plant_share":cwm()}
(OUT/"diet_only.json").write_text(save_json(result))
result["african_independent_traits"]=afro()
for k,v in result["diet_all"].items():print("B58E_DIET",k,save_json(v["mean"]),flush=True)
print("B58E_CWM",save_json(result["conditional_plant_share"]),flush=True)
print("B58E_AFRO",save_json(result["african_independent_traits"]),flush=True)
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58E_DONE",flush=True)

