"""B58R: geographic filtering of documented food portfolios.
All primary effects concern checklist availability conditional on mapped ranges.
No actual feeding height, coexistence or competition estimates.
"""
import hashlib,io,json,math,sys,zipfile,itertools
from pathlib import Path
import numpy as np
import pandas as pd
p=Path(__file__).with_name("stage_b58g_resource_geography.py")
raw=p.read_bytes()
assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="66b38c8ca253928ca0df858eccaec8f8f882c92b"
prefix,sep,_=raw.decode().partition("\ndef run(")
assert sep
exec(compile(prefix,str(p),"exec"),globals())
MODE=sys.argv[3]
H=loadz("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937",["result.json","frugivory_primary_strict_crossfit.csv"])
h=json.loads(H["result.json"]);fixed=h["fruit"]["species"];require(len(fixed)==14,"original fruit cohort")
old=csv(H["frugivory_primary_strict_crossfit.csv"],index_col=0)
require(set(old.index)==set(fixed) and len(old.columns)==63,"original crossfit roster")
P=loadz("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["plant_name_resolution.csv"])
P=csv(P["plant_name_resolution.csv"],dtype=str,keep_default_na=False)
P=P[P.status=="matched"].drop_duplicates("accepted_id").set_index("accepted_id")
require(len(P)==367 and P.index.is_unique and P.family.ne("").all(),"unique accepted plant family")
plantids=np.array(sorted(P.index));pi={s:i for i,s in enumerate(plantids)};pf=P.loc[plantids,"family"].to_numpy(str)
native=areasets["native"];current=areasets["current"]
require(set(native)==set(plantids) and all(v<=current[k] for k,v in native.items()),"exact native plants")
breadth=np.array([len(native[p]) for p in plantids])
require((breadth>=1).all(),"positive source breadth")
degree=np.floor(np.log2(breadth)).astype(int)
refgroups={r:{l2[a] for a in v} for r,v in refarea.items()}
def make_lists(group,typ,cohort,refmin):
    ban=unsafe|{r for r,v in refgroups.items() if group in v}
    a=L[(L.Interaction==typ)&~L.RefCode.isin(ban)&L.bat.isin(cohort)].copy()
    require(all(group not in refgroups[r] for r in set(a.RefCode)),"held whole region leakage")
    result={};audit=[]
    for bat,q in a.groupby("bat",sort=True):
        good=q[(q.status=="matched")&q.accepted_id.isin(native)]
        ids=sorted(set(good.accepted_id));n=q.plant.nunique()
        cov=good.plant.nunique()/n
        refs0=sorted(set(good.RefCode));ok=len(ids)>=3 and cov>=.8 and len(refs0)>=refmin
        audit.append({"group":group,"bat":bat,"known_ids":len(ids),"original_names":n,"coverage":cov,
                      "external_refs":len(refs0),"admitted":bool(ok),"ids":"|".join(ids),"refs":"|".join(refs0)})
        if ok:result[bat]=set(ids)
    return result,audit
def build(typ,mincells,roster="all",mode="native",equalpair=False):
    ar=sorted(D.area.value_counts().loc[lambda x:x>=mincells].index)
    candidate=sorted(s for s in set(L[L.Interaction==typ].bat)&set(idx) if fam[idx[s]]=="Phyllostomidae")
    if roster=="fixed14":candidate=sorted(fixed)
    refmin=1 if roster=="fixed14" else 2
    pres=areasets[mode]
    A=np.array([[a in pres[p] for p in plantids] for a in ar],dtype=float)
    ag={a:i for i,a in enumerate(ar)}
    groups=sorted({l2[a] for a in ar});rows=[];audit=[]
    for g in groups:
        R,a=make_lists(g,typ,candidate,refmin);audit.extend(a)
        bats=sorted(R);pairs=list(itertools.combinations(bats,2))
        for area in [a for a in ar if l2[a]==g]:
            cells=D[D.area==area].parent_id.to_numpy(int)
            if not bats:continue
            MM=M[[idx[s] for s in bats]][:,cells].astype(np.int64)
            count=MM@MM.T;bi={b:i for i,b in enumerate(bats)}
            for s,t in pairs:
                n=int(count[bi[s],bi[t]])
                if n==0:continue
                a,b=R[s],R[t];I=a&b;U=(a|b)-I;union=a|b
                aa={p for p in a if area in pres[p]};bb={p for p in b if area in pres[p]}
                shared=aa&bb;un=aa|bb
                # Conditional-on-mapped opportunity, never a measured interaction.
                rows.append({"area":area,"group":g,"a":s,"b":t,"co_parent_count":n,
                    "a_list":len(a),"b_list":len(b),"shared_list":len(I),"private_list":len(U),
                    "a_native_present":len(aa),"b_native_present":len(bb),"shared_present":len(shared),"union_present":len(un),
                    "full_jaccard":len(I)/len(union),
                    "regional_jaccard":len(shared)/len(un) if un else None,
                    "both_nonempty":bool(aa and bb),"one_nonempty":bool(aa)^bool(bb),
                    "neither_nonempty":not bool(aa or bb),"zero_shared_if_both":bool(aa and bb and not shared),
                    "score_eligible":bool(I and U),"shared_ids":"|".join(sorted(I)),"private_ids":"|".join(sorted(U)),
                    "r_shared":len(shared)/len(I) if I else None,"r_private":len(un-shared)/len(U) if U else None})
    df=pd.DataFrame(rows);au=pd.DataFrame(audit)
    if len(df)==0:return df,au,A,ar,{"status":"EMPTY"}
    z=df[df.score_eligible].copy();n=z.groupby("group").area.nunique()
    info={"status":"SUPPORT_PASS" if (z.group.nunique()>=8 and z.area.nunique()>=24 and len(set(z.a)|set(z.b))>=15 and z[["a","b"]].drop_duplicates().shape[0]>=50) else "SUPPORT_STOP",
          "candidate_bats":len(candidate),"areas_total":len(ar),"parents_total":int(D.area.isin(ar).sum()),
          "pair_area_rows":len(df),"all_pairs":df[["a","b"]].drop_duplicates().shape[0],
          "all_bats":len(set(df.a)|set(df.b)),"eligible_pair_area_rows":len(z),"eligible_groups":z.group.nunique(),
          "eligible_areas":z.area.nunique(),"eligible_bats":len(set(z.a)|set(z.b)),
          "eligible_pairs":z[["a","b"]].drop_duplicates().shape[0],"co_mapped_pair_parents":int(z.co_parent_count.sum()),
          "roster":roster,"mode":mode,"minimum_parents":mincells,"equalpair":equalpair}
    # Hash all exact identities, external list coverage and range co-membership counts.
    info["row_identity_sha256"]=sha(df[["area","group","a","b","co_parent_count","shared_ids","private_ids","a_list","b_list"]].to_csv(index=False).encode())
    info["list_identity_sha256"]=sha(au.to_csv(index=False).encode())
    return df,au,A,ar,info
def weights(df,equalpair=False):
    w=np.zeros(len(df));dd=df.reset_index(drop=True)
    for g,q in dd.groupby("group"):
        for area,r in q.groupby("area"):
            a=np.ones(len(r)) if equalpair else r.co_parent_count.to_numpy(float)
            w[r.index]=a/a.sum()/q.area.nunique()/dd.group.nunique()
    require(np.isclose(w.sum(),1),"equal geography weights");return w
def diagnostic(df,equalpair=False):
    if not len(df):return {}
    w=weights(df,equalpair);both=df.both_nonempty.to_numpy(bool);has=df.union_present.to_numpy(int)>0
    zero=df.zero_shared_if_both.to_numpy(bool)
    allgroups=[]
    for g,q in df.groupby("group"):
        w0=weights(q,equalpair);b=q.both_nonempty.to_numpy(bool)
        allgroups.append({"group":g,"areas":q.area.nunique(),"pair_area_rows":len(q),"both":float(w0@b),
                          "zero_overlap_if_both":float(w0@q.zero_shared_if_both/b.dot(w0)) if b.dot(w0)>0 else None})
    return {"weighted_both_nonempty":float(w@both),"weighted_one_nonempty":float(w@df.one_nonempty),
            "weighted_neither":float(w@df.neither_nonempty),"zero_documented_shared_conditional_both":float(w@zero/(w@both)) if (w@both)>0 else None,
            "both_rows":int(both.sum()),"zero_shared_both_rows":int(zero.sum()),"neither_rows":int(df.neither_nonempty.sum()),
            "full_jaccard_both":float(w[both]@df.loc[both,"full_jaccard"]/(w@both)) if both.any() else None,
            "regional_jaccard_both":float(w[both]@df.loc[both,"regional_jaccard"]/(w@both)) if both.any() else None,
            "regional_jaccard_defined_rows":int(has.sum()),"by_group":allgroups}
def contrast(df,A,ar,equalpair):
    z=df[df.score_eligible].reset_index(drop=True).copy();w=weights(z,equalpair)
    Q=np.zeros_like(A);ii={s:i for i,s in enumerate(ar)}
    for i,r in enumerate(z.itertuples()):
        sh=[pi[p] for p in r.shared_ids.split("|")];pr=[pi[p] for p in r.private_ids.split("|")]
        require(len(sh)==r.shared_list and len(pr)==r.private_list and not set(sh)&set(pr),"list closure")
        Q[ii[r.area],sh]+=w[i]/len(sh);Q[ii[r.area],pr]-=w[i]/len(pr)
    val=float(np.sum(Q*A));delta=z.r_shared.to_numpy()-z.r_private.to_numpy()
    require(abs(val-w@delta)<1e-10,"direct linear contrast identity")
    require(np.max(np.abs(Q.sum(1)))<1e-10,"signed denominator closure")
    z["weight"]=w;z["delta"]=delta
    return z,Q,val
def nulls(Q,A,active,kind,seed):
    if kind=="family_breadth":g=np.array([pf[i]+"|"+str(degree[i]) for i in active])
    elif kind=="family":g=pf[active]
    else:g=np.full(len(active),"all")
    pools=[]
    for k in sorted(set(g)):
        p=active[g==k]
        if len(p)>1 and np.any(np.ptp(A[:,p],axis=1)>0):pools.append(p)
    moved=np.concatenate(pools) if pools else np.array([],int)
    weight=float(np.abs(Q[:,moved]).sum()/np.abs(Q).sum()) if np.abs(Q).sum()>0 else 0.
    if len(moved)<20 or len(pools)<5 and kind!="unrestricted":
        return {"status":"SUPPORT_STOP","movable_plants":len(moved),"groups":len(pools),"movable_abs_weight":weight},None
    rng=np.random.default_rng(seed);seen=set();v=[]
    for _ in range(DRAWS):
        ix=np.arange(len(plantids))
        for p in pools:ix[p]=rng.permutation(p)
        seen.add(sha(ix.tobytes()));v.append(float(np.sum(Q*A[:,ix])))
    v=np.array(v);obs=float(np.sum(Q*A));mu=float(v.mean());sd=float(v.std())
    ans={"status":"PASS" if sd>1e-12 else "DEGENERATE","movable_plants":len(moved),"groups":len(pools),
         "movable_abs_weight":weight,"distinct_assignments":len(seen),"draws":len(v),"observed":obs,
         "null_mean":mu,"null_ci95":np.quantile(v,[.025,.975]).tolist(),"null_sd":sd,
         "p_two_sided":float((1+(abs(v-mu)>=abs(obs-mu)-1e-12).sum())/(len(v)+1)) if sd>1e-12 else None,
         "p_upper":float((1+(v>=obs-1e-12).sum())/(len(v)+1)) if sd>1e-12 else None}
    return ans,v
# Replay stored strict external source fraction, including missing lists.
for g in sorted({l2[a] for a in old.columns}):
    R,aa=make_lists(g,"Frugivory",fixed,1)
    for a in [p for p in old.columns if l2[p]==g]:
        for s in fixed:
            r=R.get(s)
            if r is None:require(pd.isna(old.loc[s,a]),"stored strict support replay")
            else:require(abs(float(old.loc[s,a])-sum(a in native[p] for p in r)/len(r))<1e-10,"stored resource fraction replay")
print("B58R_OLD_REPLAY",old.shape,int(old.notna().sum().sum()),flush=True)
ARMS=[("primary","Frugivory",5,"all","native",False),("min3","Frugivory",3,"all","native",False),
      ("min10","Frugivory",10,"all","native",False),("equal_pair","Frugivory",5,"all","native",True),
      ("current","Frugivory",5,"all","current",False),("fixed14","Frugivory",5,"fixed14","native",False),
      ("nectar_secondary","Nectarivory",5,"all","native",False)]
plan={"stage":"B58R support freeze","effect_scoring":False,"arms":{}}
prepared={}
for tag,typ,k,roster,mode,eq in ARMS:
    d,a,A,ar,info=build(typ,k,roster,mode,eq)
    plan["arms"][tag]=info;prepared[tag]=(d,a,A,ar,eq)
    # Save support lists/identities only before scoring; resource occurrence metrics excluded from freeze.
    a.to_csv(OUT/f"{tag}_external_list_support.csv",index=False)
    if len(d):d[["area","group","a","b","co_parent_count","shared_list","private_list","score_eligible","shared_ids","private_ids"]].to_csv(OUT/f"{tag}_pair_support.csv",index=False)
    print("B58R_SUPPORT",tag,report(info),flush=True)
if MODE=="prepare":
    (OUT/"support_plan.json").write_text(json.dumps(plan,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    raise SystemExit(0)
require(MODE=="score","mode")
b=(ROOT/"support_plan.json").read_bytes()
require(sha(b)==(ROOT/"support_plan.sha256").read_text().strip() and json.loads(b)==plan,"frozen support replay")
out={"stage":"B58R exploratory","original_H1_H2_supported":False,"vertical_use_calibrated":False,
     "support_plan_sha256":sha(b),"arms":{}}
for tag,(df,au,A,ar,eq) in prepared.items():
    info=plan["arms"][tag];ans={"support":info,"descriptive":diagnostic(df,eq)}
    if len(df):
        df.to_csv(OUT/f"{tag}_pair_area_resources.csv",index=False)
    if info["status"]!="SUPPORT_PASS":
        ans["status"]="SUPPORT_STOP";out["arms"][tag]=ans;print("B58R_ARM",tag,report(ans),flush=True);continue
    z,Q,v=contrast(df,A,ar,eq)
    act=np.array(sorted({pi[p] for r in z.itertuples() for p in (r.shared_ids+"|"+r.private_ids).split("|")}),int)
    ans.update(status="COMPUTED",retention_difference=v,shared_retention=float(z.weight@z.r_shared),
               private_retention=float(z.weight@z.r_private),active_plants=len(act),
               by_group={g:float(weights(r,eq)@(r.r_shared-r.r_private)) for g,r in z.groupby("group")},
               omit_group={g:float(weights(z[z.group!=g],eq)@(z.loc[z.group!=g,"r_shared"]-z.loc[z.group!=g,"r_private"])) for g in sorted(set(z.group))})
    # Same identity roster under native/current and equal-pair sensitivity; all permutations are whole vectors.
    ans["nulls"]={}
    for j,k in enumerate(["family_breadth","family","unrestricted"]):
        q,x=nulls(Q,A,act,k,[SEED,j])
        ans["nulls"][k]=q
        if x is not None:pd.DataFrame({"retention_difference":x}).to_csv(OUT/f"{tag}_{k}_null.csv",index=False)
    z.to_csv(OUT/f"{tag}_eligible_contrast.csv",index=False)
    # Area summary for reproducible geography, no finer spatial claim about food occurrence.
    area=[]
    for a,r in z.groupby("area"):
        ww=weights(r,eq);area.append({"area":a,"group":r.group.iloc[0],"bats":len(set(r.a)|set(r.b)),
            "pair_area_rows":len(r),"parents":int((D.area==a).sum()),"shared_retention":float(ww@r.r_shared),
            "private_retention":float(ww@r.r_private),"delta":float(ww@r.delta)})
    pd.DataFrame(area).to_csv(OUT/f"{tag}_area_summary.csv",index=False)
    out["arms"][tag]=ans
    (OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
    print("B58R_ARM",tag,report({**ans,"descriptive":{k:v for k,v in ans["descriptive"].items() if k!="by_group"}}),flush=True)
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("B58R_DONE",flush=True)
