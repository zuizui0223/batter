"""MR4 fixed bat pairs and fixed external resource lists; no previous fits."""
import hashlib,io,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def dump(x):return json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def op(name,pin):
    b=(ROOT/name).read_bytes();req(sha(b)==pin,name+" SHA")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,name+" CRC");return z
def mem(z,n):
    a=[s for s in z.namelist() if s==n or s.endswith("/"+n)]
    req(len(a)==1,n+" unique");return z.read(a[0])
def tab(z,n,**kw):return pd.read_csv(io.BytesIO(mem(z,n)),**kw)
# Reuse source acquisition and single-group eligibility replay only.
p=Path(__file__).with_name("mr2_resource_assemblage.py");raw=p.read_bytes()
req(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="c8affea1c0c21135423e8fa0aa118263bded1ff3","MR2 source loader")
prefix,sep,_=raw.decode().partition("\ndef jac(");req(bool(sep),"source boundary")
ns={"__name__":"mr4_source","__file__":str(p)}
exec(compile(prefix,str(p),"exec"),ns)
A=op("mr2.zip","6c7a97dcd7379d830aaf7bd8cf22f124cc3bbcc72de83f0225f3923e28975b57")
prior=json.loads(mem(A,"result.json"));req(prior["stage"]=="MR2","MR2 result")
M=ns["M"];idx=ns["idx"]
def family_map(d,idcol,fcol,known):
    z=d[d[idcol].isin(known)&d[fcol].ne("")].copy()
    g=z.groupby(idcol)[fcol].agg(lambda x:sorted(set(x)))
    return {p:v[0] for p,v in g.items() if len(v)==1}
Z=op("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e")
nwfamily=family_map(tab(Z,"plant_name_resolution.csv",dtype=str,keep_default_na=False),"accepted_id","family",ns["nwplant"])
owfamily=family_map(tab(ns["B"],"plant_resolution.csv",dtype=str,keep_default_na=False),"accepted_id","accepted_family",ns["plant"])
def jac(a,b):return len(a&b)/len(a|b) if a|b else None
def make(g,tag):
    gs=set(g)
    if tag=="new_world":
        q=ns["nwL"];rg=ns["nwrg"];ref="RefCode";match="status";plant=ns["nwplant"]
    else:
        q=ns["L"];rg=ns["rg"];ref="ref_id";match="name_status";plant=ns["plant"]
    q=q[~q[ref].map(lambda r:bool(gs&rg[r]))]
    req(not any(gs&rg[r] for r in q[ref]),"dual-region reference exclusion")
    out={}
    for s,z in q.groupby("bat"):
        b=z[(z[match]=="matched")&z.accepted_id.isin(plant)]
        ids=set(b.accepted_id);cov=b.plant.nunique()/z.plant.nunique()
        if len(ids)>=3 and cov>=.8 and b[ref].nunique()>=2:out[s]=ids
    return out
def count(d):
    if not len(d):return dict(rows=0,pairs=0,bats=0,areas=0,groups=0,group_pairs=0,area_pairs=0)
    return dict(rows=len(d),pairs=d[["a","b"]].drop_duplicates().shape[0],bats=len(set(d.a)|set(d.b)),
        areas=len(set(d.area1)|set(d.area2)),groups=len(set(d.group1)|set(d.group2)),
        group_pairs=d.gpair.nunique(),area_pairs=d.apair.nunique())
def wpair(d):
    w=1/d.groupby(["a","b"]).a.transform("size")/d[["a","b"]].drop_duplicates().shape[0]
    req(abs(w.sum()-1)<1e-10,"equal bat pair weights");return w.to_numpy(float)
def wgeo(d):
    w=1/d.groupby(["gpair","apair"]).a.transform("size")/d.groupby("gpair").apair.transform("nunique")/d.gpair.nunique()
    req(abs(w.sum()-1)<1e-10,"equal broad pair weights");return w.to_numpy(float)
def stats(d,w):
    v=np.abs(d.J2-d.J1).to_numpy()
    return dict(mean_abs_J_change=float(w@v),mean_signed_code_order=float(w@(d.J2-d.J1)),at_least_0_10=float(w@(v>=.1-1e-12)),
        any_change=float(w@(v>1e-12)),zero_switch=float(w@((d.J1==0)^(d.J2==0))),both_zero=float(w@((d.J1==0)&(d.J2==0))),
        mean_full_J=float(w@d.full_J),mean_regional_J=float(w@((d.J1+d.J2)/2)))
def summary(d):
    if not len(d):return {"candidate":count(d),"eligible":count(d),"both_food":count(d)}
    u=d[d.eligible].copy();b=u[u.both_food].copy()
    w=wpair(d);out=dict(candidate=count(d),eligible=count(u),both_food=count(b),eligible_weight=float(w@d.eligible),both_food_weight=float(w@d.both_food))
    if len(b):
        out["pair_equal"]=stats(b,wpair(b));out["geography_equal"]=stats(b,wgeo(b))
        out["pairs_with_change"]=int(b.assign(ch=(b.J1-b.J2).abs()>1e-12).groupby(["a","b"]).ch.any().sum())
        out["pairs_with_zero_switch"]=int(b.assign(ch=(b.J1==0)^(b.J2==0)).groupby(["a","b"]).ch.any().sum())
    return out
def null_test(d,plants,family,tag,seed):
    z=d[d.eligible&(d.shared_n>0)&(d.private_n>0)].copy()
    co=count(z)
    if not len(z):return dict(status="SUPPORT_STOP",support=co,reason="no shared and private lists")
    w=wgeo(z);obs=float(w@(z.shared_turnover-z.private_turnover))
    co["geographic_gate"]=bool(co["groups"]>=4 and co["group_pairs"]>=6 and co["area_pairs"]>=20 and co["pairs"]>=30 and co["bats"]>=10)
    ids=sorted({p for r in z.itertuples() for p in (r.shared_ids+"|"+r.private_ids).split("|")})
    # Retain all active native species in whole-vector exchange, not only taxa that change in a target area.
    pi={p:i for i,p in enumerate(ids)}
    area=z[["apair","gpair","area1","area2"]].drop_duplicates().sort_values("apair").reset_index(drop=True)
    req(area.apair.is_unique,"area pair key")
    ai={r.apair:i for i,r in enumerate(area.itertuples())}
    Q=np.zeros((len(area),len(ids)));X=np.array([[(r.area1 in plants[p])^(r.area2 in plants[p]) for p in ids] for r in area.itertuples()],float)
    for ww,r in zip(w,z.itertuples()):
        i=ai[r.apair];sh=[pi[p] for p in r.shared_ids.split("|")];pr=[pi[p] for p in r.private_ids.split("|")]
        req(len(sh)==r.shared_n and len(pr)==r.private_n and not set(sh)&set(pr),"list identity")
        Q[i,sh]+=ww/len(sh);Q[i,pr]-=ww/len(pr)
    req(abs(float(np.sum(Q*X))-obs)<1e-10 and np.max(abs(Q.sum(1)))<1e-10,"linear contrast replay")
    gp=sorted(area.gpair.unique());gi={g:i for i,g in enumerate(gp)}
    group_index=np.array([gi[g] for g in area.gpair]);ng=len(gp)
    group_obs=np.bincount(group_index,weights=(Q*X).sum(1),minlength=ng)*ng
    req(abs(group_obs.mean()-obs)<1e-10,"group pair replay")
    ans=dict(status="SUPPORT_STOP",support=co,observed_delta=obs,shared_turnover=float(w@z.shared_turnover),private_turnover=float(w@z.private_turnover),active_plants=len(ids),known_family_plants=sum(p in family for p in ids),nulls={})
    z.assign(weight=w).to_csv(OUT/(tag+"_cross_group_turnover_support.csv"),index=False)
    pd.DataFrame({"plant_id":ids,"family":[family.get(p,"") for p in ids],"native_breadth":[len(plants[p]) for p in ids]}).to_csv(OUT/(tag+"_turnover_plant_support.csv"),index=False)
    for k,kind in enumerate(["family_breadth","family","unrestricted"]):
        key=[]
        for p in ids:
            f=family.get(p)
            key.append(("all",) if kind=="unrestricted" else ("unknown_fixed",p) if f is None else (f,int(np.floor(np.log2(len(plants[p]))))) if kind=="family_breadth" else (f,))
        pool={}
        for i,k0 in enumerate(key):pool.setdefault(k0,[]).append(i)
        blocks=[np.array(a,int) for a in pool.values() if len(a)>1 and np.any(np.ptp(X[:,a],axis=1)>0)]
        moved=np.concatenate(blocks) if blocks else np.array([],int)
        absweight=float(np.abs(Q[:,moved]).sum()/np.abs(Q).sum()) if np.abs(Q).sum()>0 else 0.
        gate=co["geographic_gate"] and len(moved)>=20 and len(blocks)>=(1 if kind=="unrestricted" else 5) and absweight>=.5
        out=dict(status="SUPPORT_PASS" if gate else "SUPPORT_STOP",movable_plants=len(moved),nontrivial_blocks=len(blocks),movable_abs_weight=absweight)
        ans["nulls"][kind]=out
        if not gate:continue
        rng=np.random.default_rng([seed,k]);v=[];drawgroups=[];seen=set()
        for _ in range(999):
            perm=np.arange(len(ids))
            for block in blocks:perm[block]=rng.permutation(block)
            seen.add(sha(perm.tobytes()))
            x=Q*X[:,perm]
            v.append(float(x.sum()));drawgroups.append(np.bincount(group_index,weights=x.sum(1),minlength=ng)*ng)
        v=np.array(v);dg=np.array(drawgroups);mu=float(v.mean());sd=float(v.std(ddof=1));excess=obs-mu;ge=group_obs-dg.mean(0)
        req(abs(ge.mean()-excess)<1e-10,"null group replay")
        pval=float((1+(abs(v-mu)>=abs(excess)-1e-12).sum())/(len(v)+1)) if sd>1e-12 and kind=="family_breadth" else None
        leave={}
        for g in sorted(set(z.group1)|set(z.group2)):
            mask=np.array([g not in t.split("|") for t in gp])
            leave[g]=float(ge[mask].mean()) if mask.any() else None
        sign=int(np.sign(excess));agree=int((np.sign(ge)==sign).sum())
        screen=bool(kind=="family_breadth" and pval is not None and pval<=.05 and sign and agree*3>=2*ng and all(x is not None and np.sign(x)==sign for x in leave.values()))
        out.update(status="COMPUTED" if sd>1e-12 else "DEGENERATE",draws=len(v),distinct=len(seen),null_mean=mu,null_sd=sd,null_95=np.quantile(v,[.025,.975]).tolist(),excess=excess,sign=sign,p_two_sided=pval,group_pair_excess=dict(zip(gp,ge)),agree_group_pairs=agree,leave_group_excess=leave,screen=screen)
        pd.DataFrame({"delta":v}).to_csv(OUT/(tag+"_"+kind+"_null.csv"),index=False)
    if ans["nulls"]["family_breadth"]["status"]=="COMPUTED":ans["status"]="COMPUTED"
    return ans
def run(tag,D,plants,family,seed):
    p=tab(A,tag+"_co_mapped_pairs.csv",dtype={"area":str,"group":str})
    req(len(p)==prior[tag]["co_mapped_descriptive"]["rows"] and not p.duplicated(["area","a","b"]).any(),"MR2 row total and identity")
    cache={}
    def get(gs):
        gs=tuple(sorted(set(gs)))
        if gs not in cache:cache[gs]=make(gs,tag)
        return cache[gs]
    # Single-region list and exact co-membership replay for every candidate pair-area row.
    for r in p.itertuples():
        ext=get([r.group]);a,b=ext[r.a],ext[r.b]
        u={t for t in a if r.area in plants[t]};v={t for t in b if r.area in plants[t]}
        cells=D.loc[D.area==r.area,"parent_id"].to_numpy(int)
        co=int(np.count_nonzero(M[idx[r.a],cells]&M[idx[r.b],cells]))
        req(co==r.co_parent_count and co>0,"MR2 mapped counts")
        req(abs(jac(a,b)-r.full_jaccard)<1e-12 and len(u&v)==r.shared_present and bool(u and v)==bool(r.both_nonempty),"MR2 source lists")
        j=jac(u,v);req((j is None and pd.isna(r.regional_jaccard)) or (j is not None and abs(j-r.regional_jaccard)<1e-12),"MR2 regional overlap")
    rows=[]
    for (s,t),d in p.groupby(["a","b"],sort=True):
        rr=list(d.sort_values(["group","area"]).itertuples())
        for x,y in itertools.combinations(rr,2):
            g,h=x.group,y.group;r,q=x.area,y.area
            z=dict(a=s,b=t,group1=g,group2=h,area1=r,area2=q,gpair=g+"|"+h,apair=r+"|"+q,cross_group=g!=h,co1=int(x.co_parent_count),co2=int(y.co_parent_count),eligible=False,both_food=False,shared_n=0,private_n=0)
            ext=get([g,h])
            if s in ext and t in ext:
                a,b=ext[s],ext[t];u=a|b;I=a&b;P=u-I
                av=[{p for p in a if e in plants[p]} for e in (r,q)]
                bv=[{p for p in b if e in plants[p]} for e in (r,q)]
                z.update(eligible=True,both_food=all(bool(v) for v in av+bv),full_J=jac(a,b),J1=jac(av[0],bv[0]),J2=jac(av[1],bv[1]),a_n=len(a),b_n=len(b),a_n1=len(av[0]),b_n1=len(bv[0]),a_n2=len(av[1]),b_n2=len(bv[1]),shared_n=len(I),private_n=len(P),shared_ids="|".join(sorted(I)),private_ids="|".join(sorted(P)),a_ids="|".join(sorted(a)),b_ids="|".join(sorted(b)),shared_turnover=sum((r in plants[p])^(q in plants[p]) for p in I)/len(I) if I else None,private_turnover=sum((r in plants[p])^(q in plants[p]) for p in P)/len(P) if P else None)
                if z["both_food"]:req(z["J1"] is not None and z["J2"] is not None,"conditional J")
            rows.append(z)
    d=pd.DataFrame(rows);req(len(d)>0,"repeated mapped pairs")
    d.to_csv(OUT/(tag+"_all_pair_area_contrasts.csv"),index=False)
    cross=d[d.cross_group];within=d[~d.cross_group]
    return dict(original_pair_area_rows=len(p),common_list_cache_entries=len(cache),cross_group=summary(cross),within_group=summary(within),turnover=null_test(cross,plants,family,tag,seed))
nw=run("new_world",ns["nwD"],ns["nwplant"],nwfamily,20261206)
ow=run("old_world",ns["D"],ns["plant"],owfamily,20271206)
n=nw["turnover"].get("nulls",{}).get("family_breadth",{});o=ow["turnover"].get("nulls",{}).get("family_breadth",{})
result=dict(stage="MR4",status="COMPUTED",new_world=nw,old_world=ow,primary_recurrence=bool(n.get("screen",False) and o.get("screen",False) and n.get("sign")==o.get("sign")),limits="Identical external documented diets for each pair-area comparison; checklist opportunity only, not realized resource switching, competition, morphology, occupancy or feeding height. Repeated comparisons not independent. Plant range-vector null conditional on recorded taxonomy and breadth; no causal claim.")
(OUT/"result.json").write_text(dump(result));print("MR4_RESULT",dump(result),flush=True)
