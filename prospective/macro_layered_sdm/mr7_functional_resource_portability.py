"""MR7 measured fruit traits on fixed MR6 held novel plant links."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def load(f,pin):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,f+" CRC");return z
def mem(z,n):
    a=[s for s in z.namelist() if s==n or s.endswith("/"+n)];req(len(a)==1,n+" unique");return z.read(a[0])
def tab(z,n,**kw):return pd.read_csv(io.BytesIO(mem(z,n)),**kw)
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
# Reuse previous source helpers only, not run() or scores.
p=Path(__file__).with_name("mr6_taxonomic_diet_portability.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="dbedee19a79c9a0ca1a89f53b0c7ea360c7685d7","MR6 loader")
prefix,sep,_=raw.decode().partition("\ndef run(");req(bool(sep),"loader boundary")
S={"__name__":"mr7_source","__file__":str(p)}
exec(compile(prefix,str(p),"exec"),S)
ns=S["ns"]
MR=load("mr6.zip","27b1b77449a8df8116ebc6916eb6a6f21dcf6b3b9f2573c4388be6d42024443e")
prior=json.loads(mem(MR,"result.json"));req(prior["stage"]=="MR6","source receipt")
O=load("b58o.zip","b8f574471cbaad6b65ed59dc417ffa271315f589e5a04521036e647164beae72")
E=load("expanded.zip","a5bff77e874827e55dc55bbc6aa9a55c7582aa5f8c5da45db7098703cc7ff26c")
GO=load("guerra.zip","0ec16aa3ebbef5013ffef966c3dead080003fde3ed91cef3748d0ba609b8a509")
B=load("fig_crop.zip","004d2849b065993a63db2d1475566ce0d856487942498ffbca00c294e9df73eb")
graw=mem(O,"Guerra2025_DatasetS2.xlsx")
req(sha(graw)=="2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e","Guerra workbook")
g=pd.read_excel(io.BytesIO(graw),sheet_name="Fruit_and_seed_traits")
gmap={"FRDIAM":"Mean_Fruit_width","FRLENG":"Mean_Fruit_length","SDIAM":"Mean_Seed_width","SLENG":"Mean_Seed_length"}
req(len(g)==2406 and set(gmap.values())|{"WCVP_plant_species_name"}<=set(g.columns),"source schema")
expanded=tab(E,"plant_log_traits.csv",dtype={"accepted_id":str}).set_index("accepted_id")
previous=tab(GO,"plant_log_traits.csv",dtype={"accepted_id":str}).set_index("accepted_id")
req(expanded.index.is_unique and previous.index.is_unique,"trait identities")
crop=tab(B,"crop_height_table_text_agreement.csv")
req(len(crop)==43 and crop.strict_name.astype(bool).sum()==42,"crop source")
cropnames=set(crop.loc[crop.strict_name.astype(bool),"plant"].map(norm))
def counts(d):
    return dict(links=len(d),bat_units=d[["unit","bat"]].drop_duplicates().shape[0],bats=d.bat.nunique(),refs=d.ref.nunique(),groups=d.group.nunique(),plants=d.plant.nunique())
def weights(d,k="geography"):return S["weights"](d,k)
def trait_source(tag):
    if tag=="new_world":
        t=tab(S["Z"],"plant_name_resolution.csv",dtype=str,keep_default_na=False)
        status,lit="status","input_plant"
    else:
        t=tab(ns["B"],"plant_resolution.csv",dtype=str,keep_default_na=False)
        status,lit="name_status","plant"
    t=t[t[status].eq("matched")].copy()
    alias={}
    for r in t.itertuples(index=False):
        for name in (getattr(r,lit),r.accepted_name):
            alias.setdefault(norm(name),set()).add(r.accepted_id)
    lookup={k:next(iter(v)) for k,v in alias.items() if len(v)==1}
    f=g.copy();f["accepted_id"]=f.WCVP_plant_species_name.map(norm).map(lookup)
    T=pd.DataFrame(index=sorted(set(t.accepted_id)))
    for k,col in gmap.items():
        v=pd.to_numeric(f[col],errors="coerce")
        d=pd.DataFrame({"accepted_id":f.accepted_id,"value":v})
        d=d[d.accepted_id.notna()&np.isfinite(d.value)&(d.value>0)].copy();d["log"]=np.log(d.value)
        T[k]=d.groupby("accepted_id").log.agg(lambda v:float(np.median(np.unique(v))))
    T["LOG_SHAPE"]=T.FRLENG-T.FRDIAM
    if tag=="new_world":
        for k in gmap:
            old=previous[k].dropna();req(set(old.index)<=set(T.index),"previous trait IDs")
            req(np.allclose(T.loc[old.index,k],old,rtol=0,atol=1e-10),"Guerra exact replay "+k)
        req(int(T.FRDIAM.notna().sum())==int(previous.FRDIAM.notna().sum()),"Guerra width census replay")
    T.index.name="accepted_id";T.to_csv(OUT/(tag+"_guerra_log_traits.csv"))
    ct={s for s in T.index if any(lookup.get(n)==s for n in cropnames)}
    return T,ct
def prepare(tag,minimum,T,crop_ids):
    q,plants,pg,external=S["S"]["prepare"](tag);tax=S["taxonomy"](tag,plants)
    if tag=="new_world":src=ns["nwL"];ref="RefCode";match="status";rg=ns["nwrg"]
    else:src=ns["L"];ref="ref_id";match="name_status";rg=ns["rg"]
    pool=sorted(set(src.loc[src[match].eq("matched")&src.accepted_id.isin(plants),"accepted_id"]))
    req(set(pool)<=set(tax),"resolved fruit taxonomy")
    stem=tag+"_min"+str(minimum)
    d=tab(MR,stem+"_taxon_recovery.csv",dtype={"group":str,"plant":str})
    U=tab(MR,stem+"_units.csv",dtype=str,keep_default_na=False)
    k=["unit","bat"];req(not d.duplicated(k+["plant"]).any() and not U.duplicated(k).any(),"MR6 exact keys")
    old=prior[tag] if minimum==3 else prior["sensitivity"][("nw" if tag=="new_world" else "ow")+"_min2"]
    req(len(d)==old["all_units"]["links"] and len(U)==old["all_units"]["bat_units"],"MR6 fixed support")
    q=q.copy();q["unit"]=q.ref+"::"+q.group
    pools={};unit={}
    for r in U.itertuples():
        a=q[(q.unit==r.unit)&(q.bat==r.bat)];p=a[a.good];tg=set(p.accepted_id)
        A,refs=external([r.group])[r.bat]
        req(tg==set(r.target_ids.split("|")) and A==set(r.external_ids.split("|")) and refs==set(r.external_refs.split("|")) and r.ref not in refs,"exact external and target identities")
        req(len(tg)==int(r.target_n) and len(A)==int(r.external_n),"MR6 list sizes")
        Ap={s for s in A if r.group in pg[s]}
        unit[(r.unit,r.bat)]=(tg,A,Ap)
        if r.group not in pools:
            tr=src[~src[ref].map(lambda x:r.group in rg[x])].copy()
            req(not any(r.group in rg[x] for x in tr[ref]),"no held region popularity")
            tr=tr[tr[match].eq("matched")&tr.accepted_id.isin(plants)]
            pools[r.group]={s:set(v.bat) for s,v in tr.groupby("accepted_id")}
    for r in d.itertuples():
        tg,A,Ap=unit[(r.unit,r.bat)]
        req(r.plant in tg and (r.plant in A)==r.species and (tax[r.plant] in {tax[s] for s in A})==r.genus and (tax[r.plant][1] in {tax[s][1] for s in A})==r.family,"exact taxonomic recovery")
        req((tax[r.plant] in {tax[s] for s in Ap})==r.region_genus and (tax[r.plant][1] in {tax[s][1] for s in Ap})==r.region_family,"exact regional taxonomy")
        req((r.group in pg[r.plant])==r.native and int(np.floor(np.log2(len(plants[r.plant]))))==r.breadth_bin and int(np.floor(np.log2(1+len(pools[r.group].get(r.plant,set())-{r.bat}))))==r.popularity_bin,"MR6 matching strata")
    n=d[~d.species].copy().reset_index(drop=True)
    n["w_all"]=weights(n)
    crop_units=sum(bool(tg&crop_ids) and bool(A&crop_ids) for tg,A,Ap in unit.values())
    source=dict(source_fruit_taxa=len(pool),source_traits={c:int(T.loc[T.index.intersection(pool),c].notna().sum()) for c in T.columns},
        held_links=len(d),held_novel_links=len(n),held_novel_plants=n.plant.nunique(),held_target_plants=d.plant.nunique(),
        crop_source_pool_matches=len(set(pool)&crop_ids),crop_target_links=int(d.plant.isin(crop_ids).sum()),crop_novel_links=int(n.plant.isin(crop_ids).sum()),crop_units_target_and_external=crop_units,
        crop_note="Borneo crop heights are not transported as local presentation measurements")
    return n,unit,pool,pools,plants,pg,tax,source
def evaluate(n,unit,pool,pools,plants,pg,tax,T,cols,level,strict,stem):
    label="region_genus" if level=="genus" else "region_family"
    z=n[n[label]].copy()
    answer=dict(status="SUPPORT_STOP",domain=counts(z),novel=counts(n),domain_weight=float(z.w_all.sum()))
    if not len(z):return answer
    z["w_domain"]=weights(z)
    vals=T.loc[T.index.intersection(pool),cols].dropna().copy()
    vals=vals[np.isfinite(vals).all(axis=1)]
    if len(cols)>1 and len(vals)>1:
        sd=vals.std(ddof=0)
        if (sd<=1e-12).any():return {**answer,"reason":"constant trait dimension"}
        vals=(vals-vals.mean())/sd
    v={p:row for p,row in zip(vals.index,vals.to_numpy(float))}
    taxkey=lambda p:tax[p] if level=="genus" else tax[p][1]
    def bkey(p,g,bat):
        return (g in pg[p],int(np.floor(np.log2(len(plants[p])))),int(np.floor(np.log2(1+len(pools[g].get(p,set())-{bat})))))
    rows=[]
    for r in z.itertuples():
        tg,A,Ap=unit[(r.unit,r.bat)];p=r.plant;g=r.group;tk=taxkey(p)
        K={s for s in Ap if taxkey(s)==tk}
        req(bool(K),"taxonomy domain")
        known=sorted(set(K)&set(v));d=dict(unit=r.unit,bat=r.bat,ref=r.ref,group=g,plant=p,w_all=r.w_all,w_domain=r.w_domain,external_taxon_n=len(K),external_measured_n=len(known),target_measured=p in v,reason="OK",candidate_n=0,observed=None,expected=None,excess=None,candidates="",external_measured_ids="|".join(known))
        if p not in v:d["reason"]="TARGET_TRAIT_MISSING"
        elif not known:d["reason"]="EXTERNAL_TRAIT_MISSING"
        else:
            k=bkey(p,g,r.bat)
            C=sorted(s for s in v if s not in A and taxkey(s)==tk and (bkey(s,g,r.bat)==k if strict else (g in pg[s])==k[0]))
            req(p in C,"target included")
            V=np.vstack([v[s] for s in known]);dist=lambda s:float(np.linalg.norm(V-v[s],axis=1).mean())
            d.update(candidate_n=len(C),candidates="|".join(C),observed=dist(p),expected=float(np.mean([dist(s) for s in C])))
            if len(C)<4:d["reason"]="CANDIDATE_POOL_SMALL"
            else:d["excess"]=d["expected"]-d["observed"]
        rows.append(d)
    d=pd.DataFrame(rows);d.to_csv(OUT/(stem+"_matches.csv"),index=False)
    a=d[d.reason=="OK"].copy();answer.update(matched=counts(a),coverage_novel_weight=float(a.w_all.sum()),coverage_domain_original_weight=float(a.w_all.sum()/z.w_all.sum()),coverage_domain_reweighted=float(a.w_domain.sum()),measured_pool=len(v),attrition={k:{"rows":len(b),"domain_weight":float(b.w_domain.sum())} for k,b in d.groupby("reason")})
    # Show descriptive distances for the >=4 candidate subset, not a significance claim.
    if not len(a):return answer
    def score(w):
        w=np.asarray(w,float);w=w/w.sum();o=float(w@a.observed);e=float(w@a.expected)
        return dict(observed=o,expected=e,excess=e-o,relative_reduction=(e-o)/e if e>1e-12 else None)
    w=a.w_domain.to_numpy(float);w/=w.sum()
    groups={g:float(np.average(b.excess,weights=b.w_domain)) for g,b in a.groupby("group")}
    loo={g:float(np.average(b.excess,weights=b.w_domain)) if len(b) else None for g in groups for b in [a[a.group!=g]]}
    c=answer["matched"];gate=c["bats"]>=10 and c["refs"]>=10 and c["groups"]>=5 and c["bat_units"]>=20 and c["plants"]>=20 and min(answer["coverage_domain_original_weight"],answer["coverage_domain_reweighted"])>=.8-1e-12
    sm=score(a.w_domain);pos=sum(x>0 for x in groups.values())
    answer.update(status="SUPPORT_PASS" if gate else "SUPPORT_STOP",domain_equal=sm,original_weight=score(a.w_all),candidate_median=float(a.candidate_n.median()),group_excess=groups,positive_groups=pos,leave_group_excess=loo,screen=bool(gate and sm["excess"]>0 and pos*3>=2*len(groups) and all(x is not None and x>0 for x in loo.values())))
    return answer
def run(tag,minimum,T,crop_ids):
    n,unit,pool,pools,plants,pg,tax,source=prepare(tag,minimum,T,crop_ids)
    arms=[("width_genus",T,["FRDIAM"],"genus",False),("width_family",T,["FRDIAM"],"family",False),("width_genus_strict",T,["FRDIAM"],"genus",True),("length_genus",T,["FRLENG"],"genus",False),("seed_width_genus",T,["SDIAM"],"genus",False),("shape_genus",T,["LOG_SHAPE"],"genus",False),("joint_width_length_genus",T,["FRDIAM","FRLENG"],"genus",False)]
    if tag=="new_world":
        arms += [("expanded_width_genus",expanded,["FRDIAM"],"genus",False),("expanded_width_family",expanded,["FRDIAM"],"family",False),("pizo_fresh_mass_genus",expanded,["FRFM"],"genus",False)]
    out=dict(source=source,arms={})
    for name,X,cols,l,strict in arms:
        out["arms"][name]=evaluate(n,unit,pool,pools,plants,pg,tax,X,cols,l,strict,tag+"_min"+str(minimum)+"_"+name)
    return out
nw,nc=trait_source("new_world");ow,oc=trait_source("old_world")
n=run("new_world",3,nw,nc);o=run("old_world",3,ow,oc)
result=dict(stage="MR7",status="COMPUTED",source_workbook_rows=len(g),new_world=n,old_world=o,sensitivity={"nw_min2":run("new_world",2,nw,nc),"ow_min2":run("old_world",2,ow,oc)},primary_recurrence=bool(n["arms"]["width_genus"].get("screen",False) and o["arms"]["width_genus"].get("screen",False)),limits="Measured source-level fruit traits, conditional source-known plants, strict species novelty and taxonomic/availability baseline; no p-values, observed functional substitution, actual feeding position or causal access inference.")
(OUT/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)));print("MR7_RESULT",dump(result),flush=True)
