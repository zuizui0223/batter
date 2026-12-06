"""MR6: exact species/genus/family recovery and conditional novel-taxon expectation."""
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
# Reuse MR5 source preparation, not its scoring.
p=Path(__file__).with_name("mr5_held_interaction_overlap.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="e62a17b851b8a760ef108c1eee081bb8a9bc3376","MR5 source loader")
prefix,sep,_=raw.decode().partition("\ndef counts(");req(bool(sep),"loader boundary")
S={"__name__":"mr6_source","__file__":str(p)};exec(compile(prefix,str(p),"exec"),S)
ns=S["ns"]
Z=load("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e")
MR=load("mr5.zip","163485b37ae12dab2fdbf78cc04054acd33eda500f75a46dbda68eb25356bb3c")
prior=json.loads(mem(MR,"result.json"));req(prior["stage"]=="MR5","MR5 receipt")
def norm(x):return " ".join(str(x).strip().casefold().split())
def taxonomy(tag,plants):
    if tag=="new_world":
        t=tab(Z,"plant_name_resolution.csv",dtype=str,keep_default_na=False)
        status,fc="status","family"
    else:
        t=tab(ns["B"],"plant_resolution.csv",dtype=str,keep_default_na=False)
        status,fc="name_status","accepted_family"
    t=t[t[status].eq("matched")&t.accepted_id.isin(plants)].copy()
    t["genus"]=t.accepted_name.map(lambda v:norm(v).split()[0] if norm(v) else "")
    t["family_norm"]=t[fc].map(norm)
    tt={}
    for s,z in t.groupby("accepted_id"):
        a=set(zip(z.genus,z.family_norm))
        if len(a)==1 and all(a0 and b0 for a0,b0 in a):tt[s]=next(iter(a))
    req(all(len(v)==2 for v in tt.values()),"taxonomy key")
    # Genus labels uniquely linked to family in the resolved roster; ambiguous genus stays in family+genus identity.
    return tt
def weights(d,kind):
    if kind=="geography":
        w=1/d.groupby(["group","unit","bat"]).plant.transform("size")/d.groupby(["group","unit"]).bat.transform("nunique")/d.groupby("group").unit.transform("nunique")/d.group.nunique()
    elif kind=="bat":
        w=1/d.groupby(["bat","unit"]).plant.transform("size")/d.groupby("bat").unit.transform("nunique")/d.bat.nunique()
    else:
        w=1/d.groupby(["unit","bat"]).plant.transform("size")/d[["unit","bat"]].drop_duplicates().shape[0]
    req(abs(w.sum()-1)<1e-10,"weight closure");return w.to_numpy(float)
def support(d):
    return dict(links=len(d),bat_units=d[["unit","bat"]].drop_duplicates().shape[0],bats=d.bat.nunique(),refs=d.ref.nunique(),groups=d.group.nunique(),plants=d.plant.nunique())
def recovery(d):
    if not len(d):return {"status":"EMPTY"}
    out=support(d)
    for k in ["geography","bat","bat_unit"]:
        w=weights(d,k)
        o={c:float(w@d[c]) for c in ["species","genus","family","region_species","region_genus","region_family","native"]}
        o.update(genus_only=o["genus"]-o["species"],family_only=o["family"]-o["genus"],unrecovered=1-o["family"])
        req(o["species"]<=o["genus"]+1e-12<=o["family"]+2e-12,"nested rates")
        out[k]=o
    return out
def expectation(d,obs,exp,within=False):
    if not len(d):return {"status":"SUPPORT_STOP","reason":"no novel target"}
    z=d[~d.species].copy()
    if within:z=z[z.family].copy()
    if not len(z):return {"status":"SUPPORT_STOP","reason":"no target in novelty domain"}
    z["w"]=weights(z,"geography")
    a=z[z[exp].notna()].copy()
    out={"status":"SUPPORT_STOP","original":support(z),"matched":support(a),"coverage":float(a.w.sum())}
    if not len(a):return out
    w=a.w.to_numpy(float);w/=w.sum()
    delta=a[obs].astype(float)-a[exp];o=float(w@a[obs]);e=float(w@a[exp]);v=float(w@delta)
    groups={}
    for g,b in a.groupby("group"):
        q=b.w.to_numpy(float);q/=q.sum();groups[g]=float(q@(b[obs].astype(float)-b[exp]))
    loo={}
    for g in groups:
        b=a[a.group!=g]
        if len(b):
            q=b.w.to_numpy(float);q/=q.sum();loo[g]=float(q@(b[obs].astype(float)-b[exp]))
        else:loo[g]=None
    c=out["matched"];gate=c["bats"]>=10 and c["refs"]>=10 and c["groups"]>=5 and c["bat_units"]>=20 and out["coverage"]>=.8-1e-12
    out.update(status="SUPPORT_PASS" if gate else "SUPPORT_STOP",observed=o,expected=e,excess=v,group_excess=groups,positive_groups=sum(x>0 for x in groups.values()),leave_group_excess=loo,screen=bool(gate and v>0 and sum(x>0 for x in groups.values())*3>=2*len(groups) and all(x is not None and x>0 for x in loo.values())))
    return out
def run(tag,minimum):
    q,plants,pg,external=S["prepare"](tag)
    tax=taxonomy(tag,plants)
    if tag=="new_world":src=ns["nwL"];ref="RefCode";match="status";rg=ns["nwrg"]
    else:src=ns["L"];ref="ref_id";match="name_status";rg=ns["rg"]
    pool=sorted(set(src.loc[src[match].eq("matched")&src.accepted_id.isin(plants),"accepted_id"]))
    req(set(pool)<=set(tax),"all resolved fruit taxa require unambiguous accepted genus/family")
    q=q.copy();q["unit"]=q.ref+"::"+q.group
    units=[];audit=[];rows=[];cache={}
    for (unit,bat),z in q.groupby(["unit","bat"],sort=True):
        g=z.group.iloc[0];r=z.ref.iloc[0]
        req(z.group.nunique()==z.ref.nunique()==1,"unit source")
        a=z[z.good];T=set(a.accepted_id);cov=a.plant.nunique()/z.plant.nunique();target_ok=len(T)>=minimum and cov>=.8
        A0=external([g]);ok=target_ok and bat in A0
        audit.append(dict(unit=unit,bat=bat,group=g,ref=r,target_n=len(T),coverage=cov,target_ok=target_ok,eligible=ok))
        if not ok:continue
        A,refs=A0[bat];req(not any(g in rg[v] for v in refs) and r not in refs,"whole held source")
        req((A|T)<=set(tax),"exact taxonomy support")
        units.append(dict(unit=unit,bat=bat,ref=r,group=g,target_ids="|".join(sorted(T)),external_ids="|".join(sorted(A)),external_refs="|".join(sorted(refs)),target_n=len(T),external_n=len(A)))
        Ap={s for s in A if g in pg[s]}
        G={tax[s] for s in A};F={tax[s][1] for s in A};Gp={tax[s] for s in Ap};Fp={tax[s][1] for s in Ap}
        # Exclude all reference components that can belong to held broad group.
        if g not in cache:
            train=src[~src[ref].map(lambda r:g in rg[r])].copy()
            req(not any(g in rg[r] for r in train[ref]),"popularity source leakage")
            train=train[train[match].eq("matched")&train.accepted_id.isin(plants)]
            cache[g]={s:set(v.bat) for s,v in train.groupby("accepted_id")}
        byplant=cache[g]
        def bkey(s):return (g in pg[s],int(np.floor(np.log2(len(plants[s])))),int(np.floor(np.log2(1+len(byplant.get(s,set())-{bat})))))
        candidates={}
        for s in pool:
            if s not in A:candidates.setdefault(bkey(s),[]).append(s)
        for s in sorted(T):
            exact=s in A;tx=tax[s];k=bkey(s)
            d=dict(unit=unit,bat=bat,ref=r,group=g,plant=s,plant_genus=tx[0],plant_family=tx[1],native=k[0],breadth_bin=k[1],popularity_bin=k[2],species=exact,genus=tx in G,family=tx[1] in F,region_species=s in Ap,region_genus=tx in Gp,region_family=tx[1] in Fp,target_n=len(T),external_n=len(A),external_genera=len(G),external_families=len(F),pool_n=0,relaxed_pool_n=0,family_pool_n=0,genus_exp=None,family_exp=None,region_genus_exp=None,region_family_exp=None,relaxed_genus_exp=None,relaxed_family_exp=None,within_family_genus_exp=None)
            req((not d["species"] or d["genus"]) and (not d["genus"] or d["family"]),"taxonomic nesting")
            if not exact:
                P=candidates.get(k,[]);Q=[p for kk,pp in candidates.items() if kk[:2]==k[:2] for p in pp]
                R=[p for p in P if tax[p][1]==tx[1]] if d["family"] else []
                req(s in P and s in Q,"target is in conditional pool")
                d.update(pool_n=len(P),relaxed_pool_n=len(Q),family_pool_n=len(R))
                if len(P)>=4:
                    d.update(genus_exp=sum(tax[p] in G for p in P)/len(P),family_exp=sum(tax[p][1] in F for p in P)/len(P),region_genus_exp=sum(tax[p] in Gp for p in P)/len(P),region_family_exp=sum(tax[p][1] in Fp for p in P)/len(P))
                if len(Q)>=4:d.update(relaxed_genus_exp=sum(tax[p] in G for p in Q)/len(Q),relaxed_family_exp=sum(tax[p][1] in F for p in Q)/len(Q))
                if len(R)>=4:d["within_family_genus_exp"]=sum(tax[p] in G for p in R)/len(R)
            rows.append(d)
    stem=tag+"_min"+str(minimum)
    U=pd.DataFrame(units);d=pd.DataFrame(rows)
    req(len(d)>0 and not d.duplicated(["unit","bat","plant"]).any(),"recorded links unique")
    U.to_csv(OUT/(stem+"_units.csv"),index=False);d.to_csv(OUT/(stem+"_taxon_recovery.csv"),index=False)
    pd.DataFrame(audit).to_csv(OUT/(stem+"_target_support.csv"),index=False)
    out=dict(source_fruit_taxa=len(pool),target_candidate_units=int(sum(r["target_ok"] for r in audit)),all_units=recovery(d),matched_reference={})
    for k,obs,exp,within in [("genus","genus","genus_exp",False),("family","family","family_exp",False),("region_genus","region_genus","region_genus_exp",False),("region_family","region_family","region_family_exp",False),("relaxed_genus","genus","relaxed_genus_exp",False),("relaxed_family","family","relaxed_family_exp",False),("within_family_genus","genus","within_family_genus_exp",True)]:
        out["matched_reference"][k]=expectation(d,obs,exp,within)
    # MR5 primary co-recorded subset exact identity replay; original cohort is a nested sensitivity.
    if minimum==3:
        old=tab(MR,tag+"_broad_min3_link_recovery.csv",dtype=str,keep_default_na=False)
        k=["unit","bat"];old=old.set_index(k);uu=U.set_index(k)
        req(old.index.is_unique and uu.index.is_unique and set(old.index)<=set(uu.index),"MR5 subset keys")
        for col in ["target_ids","external_ids","external_refs"]:
            req((old[col].sort_index()==uu.loc[old.index,col].sort_index()).all(),"MR5 "+col+" identity")
        dd=d.merge(old.reset_index()[k],on=k,validate="many_to_one")
        out["MR5_subset"]=recovery(dd)
        rr=out["MR5_subset"]["bat_unit"];oldv=prior[tag]["link_recovery"]
        req(abs(rr["species"]-oldv["full_recovery"])<1e-10 and abs(rr["region_species"]-oldv["filtered_recovery"])<1e-10,"MR5 rate replay")
        out["MR5_subset_expectation"]={x:expectation(dd,x,x+"_exp") for x in ["genus","family"]}
    return out
nw=run("new_world",3);ow=run("old_world",3)
out=dict(stage="MR6",status="COMPUTED",new_world=nw,old_world=ow,sensitivity={"nw_min2":run("new_world",2),"ow_min2":run("old_world",2)},primary_recurrence={k:bool(nw["matched_reference"][k].get("screen",False) and ow["matched_reference"][k].get("screen",False)) for k in ["genus","family"]},limits="Conditional source-known taxa, held reference regions, taxonomy not measured functional traits; matched reference descriptive, no p-values, true absence, causal switching or vertical access inference.")
(OUT/"result.json").write_text(dump(out));print("MR6_RESULT",dump(out),flush=True)
