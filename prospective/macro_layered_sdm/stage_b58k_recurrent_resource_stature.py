"""B58K: site/reference resource stature separation and cross-source repeatability.
Fixed-margin reversible curveball null and global plant-family label null.
No actual height of feeding or flight is inferred.
"""
import hashlib,io,json,sys,zipfile,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd

ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
MODE=sys.argv[3]
SEED=20261206; DRAWS=1999
def require(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def dump(path,x):path.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def recover(file,pin,members):
    raw=(ROOT/file).read_bytes();require(sha(raw)==pin,file+" SHA256")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None,file+" CRC")
        out={}
        for n in members:
            hits=[x for x in z.namelist() if x.endswith(n)];require(len(hits)==1,n+" unique")
            out[n]=z.read(hits[0])
        return out
def csv(x,**kw):return pd.read_csv(io.BytesIO(x),**kw)
def close(a,b,msg,tol=1e-10):require(np.allclose(a,b,rtol=tol,atol=tol),msg)
F=recover("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["plant_name_resolution.csv","site_botanical_area.csv","resource_source_ledger.csv"])
T=recover("tallo.zip","52f25e901028c8573940428467de2d219ee94cd87f021f577347df63c4ac2a07",["resource_plant_stature.csv","neobat_lifeform_ledger.csv","result.json"])
G=recover("gift.zip","9869365a75a854b42265958207c8b5389a7090ec029f4fe9ae6af5af7335bb1b",["gift_resource_heights.csv","result.json"])
N=recover("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["NeoBat_Interactions_Records.csv","NeoBat_Interactions_Sites.csv","NeoBat_Interactions_References.csv"])
R=recover("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
require(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as a:
    mapped=set(map(norm,a["names"]));require(len(mapped)==1141,"mapped roster")
raw=csv(N["NeoBat_Interactions_Records.csv"],dtype=str,keep_default_na=False,encoding="latin-1")
sites=csv(N["NeoBat_Interactions_Sites.csv"],dtype=str,keep_default_na=False,encoding="latin-1")
refs=csv(N["NeoBat_Interactions_References.csv"],dtype=str,keep_default_na=False,encoding="latin-1")
P=csv(F["plant_name_resolution.csv"],dtype=str,keep_default_na=False)
S=csv(F["site_botanical_area.csv"],dtype=str,keep_default_na=False)
L=csv(T["neobat_lifeform_ledger.csv"],dtype=str,keep_default_na=False)
L0=csv(F["resource_source_ledger.csv"],dtype=str,keep_default_na=False)
require(len(raw)==2571 and len(sites)==200 and len(refs)==169 and len(L)==len(L0)==1840 and len(P)==410,"source census")
require(raw.IDCode.is_unique and L.IDCode.is_unique and refs.RefCode.is_unique and S.SiteCode.is_unique and sites.SiteCode.is_unique,"source keys")
require(set(L.IDCode)<=set(raw.IDCode) and L.RefCode.isin(refs.RefCode).all() and L.SiteCode.isin(sites.SiteCode).all(),"exact record keys")
rr=raw.set_index("IDCode").loc[L.IDCode]
for k in ["Interaction","RefCode","SiteCode"]:require(np.array_equal(rr[k],L[k]),"record identity "+k)
require(np.array_equal(rr.CurrentBatSpecies.map(norm),L.bat) and np.array_equal(rr.CurrentPlantSpecies.map(norm),L.plant),"record binomials")
key=["bat","plant","Interaction","RefCode","SiteCode","accepted_id","status"]
require(Counter(map(tuple,L[key].to_numpy()))==Counter(map(tuple,L0[key].to_numpy())),"B58F qualified edge replay")
Pm=P[P.status=="matched"];require(Pm.accepted_id.nunique()==367 and P.input_plant.is_unique,"plant roster")
pmap=Pm.set_index("input_plant").accepted_id.to_dict()
require(all(pmap.get(p,"")==i for p,i in zip(L.loc[L.status=="matched","plant"],L.loc[L.status=="matched","accepted_id"])),"accepted names")
Tt=csv(T["resource_plant_stature.csv"],dtype={"accepted_id":str},keep_default_na=False)
Gt=csv(G["gift_resource_heights.csv"],dtype={"accepted_id":str},keep_default_na=False)
require(len(Tt)==367 and Tt.accepted_id.is_unique and len(Gt)==211 and Gt.accepted_id.is_unique,"trait source rosters")
require(json.loads(T["result.json"])["status"]=="PASS" and json.loads(G["result.json"])["status"]=="PASS","source gate")
family=Tt.set_index("accepted_id").family.to_dict()
require(all(family.get(k,"") for k in Tt.accepted_id),"plant family")
geo=(ROOT/"level3.geojson").read_bytes()
require(hashlib.sha1(b"blob "+str(len(geo)).encode()+b"\0"+geo).hexdigest()=="91104e5159e31f88154833a51d3b0d1c9271083f","geography pin")
l2={str(f["properties"]["LEVEL3_COD"]):str(f["properties"]["LEVEL2_COD"]) for f in json.loads(geo)["features"]}
require(set(S.SiteCode)==set(sites.SiteCode),"site keys")
S["level2"]=[l2[a] if v=="UNIQUE" else "" for a,v in zip(S.area,S.area_status)]
sitegroup=S.set_index("SiteCode").level2.to_dict()
# All original interaction and site records enter geographic exclusion, even if not binomials.
link=pd.concat([raw[["RefCode","SiteCode"]],sites[["RefCode","SiteCode"]]],ignore_index=True).drop_duplicates()
link["level2"]=link.SiteCode.map(sitegroup)
require(link.level2.notna().all(),"all source site keys")
unsafe=set(link.loc[link.level2=="","RefCode"])
refgroups={r:set(g.level2)-{""} for r,g in link.groupby("RefCode")}
def height_source(tag):
    if tag=="gift":
        p=Gt[["accepted_id","height_m"]].copy();p.height_m=pd.to_numeric(p.height_m,errors="coerce")
    else:
        p=Tt[["accepted_id","Tallo_newworld_native_n","Tallo_newworld_native_median_m"]].copy()
        p=p[pd.to_numeric(p.Tallo_newworld_native_n,errors="coerce")>=5]
        p=p.assign(height_m=pd.to_numeric(p.Tallo_newworld_native_median_m,errors="coerce"))
    require(p.accepted_id.is_unique and set(p.accepted_id)<=set(family) and np.isfinite(p.height_m).all() and (p.height_m>0).all(),"valid stature "+tag)
    p=p.sort_values("accepted_id");ids=p.accepted_id.to_numpy(str);z=np.log(p.height_m.to_numpy(float));z=(z-z.mean())/z.std()
    return ids,z,np.array([family[i] for i in ids])
HEIGHTS={t:height_source(t) for t in ["gift","tallo"]}
def groups(x):return [np.flatnonzero(x==g) for g in sorted(set(x))]
def network(typ,src,cov,minn,rangeonly=False):
    h,z,fa=HEIGHTS[src];idx={p:i for i,p in enumerate(h)}
    data=L[L.Interaction==typ]
    if rangeonly:data=data[data.bat.isin(mapped)]
    nets=[];audit=[]
    for (ref,site),q in data.groupby(["RefCode","SiteCode"],sort=True):
        eligible={};detail=[]
        for bat,a in q.groupby("bat",sort=True):
            good=a[(a.status=="matched")&a.accepted_id.isin(idx)]
            ids=sorted(set(good.accepted_id))
            den=a.plant.nunique();cover=good.plant.nunique()/den
            ok=len(ids)>=minn and cover>=cov
            detail.append({"ref":ref,"site":site,"bat":bat,"total_names":int(den),"known_names":int(good.plant.nunique()),"known_ids":len(ids),"coverage":cover,"qualifies":ok})
            if ok:eligible[bat]=ids
        flag=len(eligible)>=2
        audit.extend([dict(v,co_record_network=flag) for v in detail])
        if not flag:continue
        bats=sorted(eligible);plants=sorted(set().union(*map(set,eligible.values())))
        K=np.array([[p in eligible[b] for p in plants] for b in bats],dtype=np.uint8)
        require(K.sum(1).min()>=minn and K.sum(0).min()>0,"network support")
        j=np.array([idx[p] for p in plants]);ff=fa[j]
        fgroups=groups(ff)
        pairs=[(i,k) for i in range(len(bats)) for k in range(i+1,len(bats))]
        deg=K.sum(1).astype(float);W=K/deg[:,None]
        C=np.array([W[i]-W[k] for i,k in pairs])
        C0=C.copy()
        for ix in fgroups:C[:,ix]-=C[:,ix].mean(1)[:,None]
        shared=[];Cshared=[]
        for i,k in pairs:
            rows=[]
            for ix in fgroups:
                ai=K[i,ix].astype(float);ak=K[k,ix].astype(float)
                if ai.sum()>0 and ak.sum()>0:
                    v=np.zeros(len(plants));v[ix]=ai/ai.sum()-ak/ak.sum();rows.append(v)
            shared.append(bool(rows));Cshared.append(np.mean(rows,axis=0) if rows else np.zeros(len(plants)))
        nets.append({"ref":ref,"site":site,"group":sitegroup[site],"bats":bats,"plants":plants,"K":K,"j":j,"families":fgroups,
                     "pairs":pairs,"C":C,"C_raw":C0,"C_shared":np.array(Cshared),"has_shared":np.array(shared),"deg":deg,
                     "batplants":eligible})
    return nets,audit
def make_rows(nets,kind="adjusted"):
    rows=[];cs=[]
    for n,net in enumerate(nets):
        for i,(a,b) in enumerate(net["pairs"]):
            if kind=="shared" and not net["has_shared"][i]:continue
            x,y=net["bats"][a],net["bats"][b]
            rows.append({"network":n,"pair_index":i,"pair":x+"|"+y,"bat_a":x,"bat_b":y,"ref":net["ref"],"site":net["site"],
                         "group":net["group"],"plants":set(net["batplants"][x])|set(net["batplants"][y])})
            cs.append(net["C" if kind=="adjusted" else ("C_shared" if kind=="shared" else "C_raw")][i])
    return rows,cs
def design_scores(rows):
    # Weight/membership construction is entirely independent of heights and observed differences.
    n=len(rows);out={}
    byref=defaultdict(lambda:defaultdict(list));pr=defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(rows):
        byref[r["ref"]][r["network"]].append(i);pr[r["pair"]][r["ref"]].append(i)
    local=np.zeros(n)
    for ref,ss in byref.items():
        for site,ids in ss.items():local[ids]=1/(len(byref)*len(ss)*len(ids))
    bats=set(x for r in rows for x in [r["bat_a"],r["bat_b"]])
    loc={"references":len(byref),"networks":len({r["network"] for r in rows}),"bats":len(bats),"pair_site_rows":n}
    loc["supported"]=len(byref)>=10 and len(bats)>=10 and n>=20
    if n:close(local.sum(),1,"local weights")
    out["local"]=(loc,local)
    def refvec(ids):
        v=np.zeros(n);v[ids]=1/len(ids);return v
    def holdout(kind):
        fold=[];u=[];v=[]
        for pair,rs in sorted(pr.items()):
            if kind in ["reference","disjoint_reference"]:
                for ref,test in sorted(rs.items()):
                    plantset=set().union(*(rows[i]["plants"] for i in test))
                    train=[]
                    for r,ii in sorted(rs.items()):
                        if r==ref:continue
                        if kind=="disjoint_reference" and plantset&set().union(*(rows[i]["plants"] for i in ii)):continue
                        train.append((r,ii))
                    if not train:continue
                    u.append(refvec(test));v.append(np.mean([refvec(ii) for r,ii in train],axis=0))
                    fold.append({"pair":pair,"held":ref,"target_refs":[ref],"training_refs":[r for r,ii in train]})
            else:
                safe={r:ii for r,ii in rs.items() if r not in unsafe}
                gs=sorted({rows[i]["group"] for ii in safe.values() for i in ii}-{""})
                for g in gs:
                    test=[(r,[i for i in ii if rows[i]["group"]==g]) for r,ii in sorted(safe.items())]
                    test=[(r,ii) for r,ii in test if ii]
                    train=[(r,ii) for r,ii in sorted(safe.items()) if g not in refgroups.get(r,set())]
                    if not test or not train:continue
                    require(not set(r for r,ii in test)&set(r for r,ii in train),"geographic reference disjoint")
                    require(all(g not in refgroups[r] for r,ii in train),"held group reference exclusion")
                    u.append(np.mean([refvec(ii) for r,ii in test],axis=0));v.append(np.mean([refvec(ii) for r,ii in train],axis=0))
                    fold.append({"pair":pair,"held":g,"target_refs":[r for r,ii in test],"training_refs":[r for r,ii in train]})
        pairs=Counter(x["pair"] for x in fold);nrefs=len(set(r for x in fold for r in x["target_refs"]));ng=len(set(x["held"] for x in fold))
        info={"pairs":len(pairs),"held_units":len(fold),"held_references":nrefs,"held_groups":ng if kind=="geography" else None}
        info["supported"]=len(pairs)>=10 and nrefs>=5 and len(fold)>=20 and (kind!="geography" or ng>=3)
        w=np.array([1/(len(pairs)*pairs[x["pair"]]) for x in fold])
        U=np.array(u).reshape(-1,n) if u else np.zeros((0,n));V=np.array(v).reshape(-1,n) if v else np.zeros((0,n))
        if len(fold):
            close(U.sum(1),1,"held target weights");close(V.sum(1),1,"held train weights");close(w.sum(),1,"pair weights")
            require(not np.any((U>0)&(V>0)),"held row disjoint")
        return info,(U,V,w,fold)
    for k in ["reference","geography","disjoint_reference"]:out[k]=holdout(k)
    return out
def matrix(nets,rows,cs,nh):
    C=np.zeros((len(rows),nh))
    for i,(r,c) in enumerate(zip(rows,cs)):C[i,nets[r["network"]]["j"]]=c
    return C
def evaluate(d,design):
    d=np.asarray(d,float)
    if d.ndim==1:d=d[:,None]
    result={}
    for k,(info,item) in design.items():
        if not info["supported"]:continue
        if k=="local":result[k]=item@(d*d)
        else:
            U,V,w,_=item;target=U@d;pred=V@d
            result[k]=w@(target*target-(target-pred)**2)
    return result
def shuffle_values(nets,src,restriction,seed):
    ids,z,fa=HEIGHTS[src];active=np.unique(np.concatenate([v["j"] for v in nets]))
    if restriction=="family_degree":
        refs=defaultdict(set)
        for n in nets:
            for p in n["j"]:refs[p].add(n["ref"])
        tags=np.array([fa[j]+"|"+str(int(math.floor(math.log2(len(refs[j]))))) for j in active])
    else:tags=fa[active]
    pools=[active[p] for p in groups(tags) if len(p)>1 and np.ptp(z[active[p]])>1e-12]
    rng=np.random.default_rng(seed);v=np.tile(z[:,None],(1,DRAWS));changed=0
    for i in range(DRAWS):
        for p in pools:v[p,i]=z[rng.permutation(p)]
        changed+=int(not np.array_equal(v[:,i],z))
    return v,{"movable_plants":sum(map(len,pools)),"groups":len(pools),"active_plants":len(active),"changed_draws":changed}
def trade(a,rng,steps):
    n=len(a);accepted=0
    for _ in range(steps):
        if rng.random()<.5:continue
        i=int(rng.integers(n));j=int(rng.integers(n-1));j+=j>=i
        ix=np.flatnonzero(a[i]!=a[j]);k=int(a[i,ix].sum())
        if k==0 or k==len(ix):continue
        b=rng.permutation(ix);before=a[i,ix].copy()
        a[i,ix]=0;a[j,ix]=1;a[i,b[:k]]=1;a[j,b[:k]]=0
        accepted+=int(not np.array_equal(a[i,ix],before))
    return accepted
def curveball(nets,rows,src,seed):
    # Reversible hub construction for a conditional fixed-margin network null.
    ids,z,fa=HEIGHTS[src];rng=np.random.default_rng(seed);draw=np.zeros((len(rows),DRAWS))
    ix_by_net=defaultdict(list)
    for i,r in enumerate(rows):ix_by_net[r["network"]].append((i,r["pair_index"]))
    blocks=0;movable=0;fixed=0;changes=0;trades=0;audits=0;edge_total=0;edge_random=0
    for i,n in enumerate(nets):
        K=n["K"];h=z[n["j"]].copy();rdeg=n["deg"];vals=np.zeros((len(K),DRAWS))
        for p in n["families"]:
            blocks+=1;B=K[:,p].copy();h0=h[p]-h[p].mean();edge_total+=int(B.sum())
            a=B@h0
            possible=any(np.any((B[j]==1)&(B[k]==0)) and np.any((B[j]==0)&(B[k]==1))
                         for j in range(len(B)) for k in range(j+1,len(B)))
            if not possible:
                fixed+=1;vals+=a[:,None];continue
            movable+=1;edge_random+=int(B.sum());steps=max(16,8*len(B));hub=B.copy();trades+=trade(hub,rng,steps)
            r=B.sum(1);c=B.sum(0)
            require(np.array_equal(hub.sum(1),r) and np.array_equal(hub.sum(0),c),"hub degree invariance")
            for j in range(DRAWS):
                q=hub.copy();trades+=trade(q,rng,steps)
                require(np.array_equal(q.sum(1),r) and np.array_equal(q.sum(0),c) and np.isin(q,[0,1]).all(),"replicate degree invariance")
                audits+=1;changes+=int(not np.array_equal(q,B));vals[:,j]+=q@h0
        vals/=rdeg[:,None]
        for row,k in ix_by_net[i]:
            a,b=n["pairs"][k];draw[row]=vals[a]-vals[b]
    return draw,{"blocks":blocks,"movable_blocks":movable,"fixed_blocks":fixed,"all_edges":edge_total,"edges_in_movable_blocks":edge_random,
        "changed_block_draws":changes,"effective_row_trades":trades,"degree_audits":audits,"construction":"lazy reversible curveball hub, independent endpoint draws"}
def null_result(obs,draw,meta):
    x=np.asarray(draw,float)
    require(len(x)==DRAWS and np.isfinite(x).all(),"null draws")
    sd=float(x.std());p=float((1+(x>=obs-1e-12).sum())/(DRAWS+1)) if sd>1e-12 else None
    return {"status":"PASS" if p is not None else "DEGENERATE","observed":float(obs),"null_mean":float(x.mean()),
            "null_ci95":np.quantile(x,[.025,.975]).tolist(),"null_sd":sd,"p_upper":p,**meta}
def arm(typ,tag,src,cov,minn,rangeonly=False,kind="adjusted"):
    nets,audit=network(typ,src,cov,minn,rangeonly)
    rows,cs=make_rows(nets,kind)
    info={k:v[0] for k,v in design_scores(rows).items()} if rows else {k:{"supported":False,"reason":"no co-recorded pairs"} for k in ["local","reference","geography","disjoint_reference"]}
    roster={"networks":len(nets),"pairs":len({r["pair"] for r in rows}),"rows":len(rows),"references":len({r["ref"] for r in rows}),
            "unique_bats":len({b for n in nets for b in n["bats"]}),"plants":len({p for n in nets for p in n["plants"]}),
            "known_area_groups":len({r["group"] for r in rows}-{""}),"coverage_rule":cov,"minimum_ids":minn,"source":src,"rangeonly":rangeonly,"contrast":kind,"support":info}
    # Census includes all eligible/ineligible bats and exact identities, before any scoring.
    # Pin exact support identities (not merely census totals), without trait effects.
    identity=[{"ref":n["ref"],"site":n["site"],"group":n["group"],"bats":n["bats"],"plants":n["plants"],
               "edges":n["K"].tolist(),"shared_pair_flags":n["has_shared"].tolist()} for n in nets]
    roster["network_identity_sha256"]=sha(json.dumps(identity,sort_keys=True,separators=(",",":")).encode())
    roster["eligibility_sha256"]=sha(json.dumps(audit,sort_keys=True,separators=(",",":"),default=lambda x:x.item() if isinstance(x,np.generic) else str(x)).encode())
    pd.DataFrame(audit).to_csv(OUT/f"{typ}_{tag}_eligibility.csv",index=False)
    if not rows:return roster,None
    return roster,(nets,audit,rows,cs,design_scores(rows))
ARMS=[("primary","gift",.5,3,False,"adjusted"),("relaxed","gift",.25,2,False,"adjusted"),
      ("coverage75","gift",.75,3,False,"adjusted"),("mapped","gift",.5,3,True,"adjusted"),
      ("shared_family","gift",.5,3,False,"shared"),("raw_height","gift",.5,3,False,"raw"),
      ("tallo","tallo",.5,3,False,"adjusted")]
plan={"stage":"B58K support freeze","effect_scoring":False,"unsafe_reference_count":len(unsafe),"height_source_counts":{k:len(v[0]) for k,v in HEIGHTS.items()},"arms":{}}
prepared={}
for typ in ["Frugivory","Nectarivory"]:
    plan["arms"][typ]={}
    for tag,src,cov,minn,ran,kind in ARMS:
        ro,p=arm(typ,tag,src,cov,minn,ran,kind);plan["arms"][typ][tag]=ro;prepared[typ,tag]=p
        if p is not None:
            nets,audit,rows,cs,de=p
            pd.DataFrame(audit).to_csv(OUT/f"{typ}_{tag}_eligibility.csv",index=False)
            pd.DataFrame([{**r,"plants":"|".join(sorted(r["plants"]))} for r in rows]).to_csv(OUT/f"{typ}_{tag}_support_rows.csv",index=False)
        print("B58K_SUPPORT",typ,tag,json.dumps(ro,default=str),flush=True)
if MODE=="prepare":
    dump(OUT/"support_plan.json",plan);raise SystemExit(0)
require(MODE=="score","mode")
f=(ROOT/"support_plan.json").read_bytes()
require(sha(f)==(ROOT/"support_plan.sha256").read_text().strip(),"frozen support hash")
require(json.loads(f)==plan,"identical support plan")
out={"stage":"B58K exploratory","original_H1_H2_supported":False,"support_plan_sha256":sha(f),"arms":{}}
pvals={}
for typ in ["Frugivory","Nectarivory"]:
    out["arms"][typ]={}
    for tag,src,cov,minn,ran,kind in ARMS:
        p=prepared[typ,tag];ro=plan["arms"][typ][tag]
        if p is None:
            out["arms"][typ][tag]={"status":"SUPPORT_STOP","roster":ro};continue
        nets,audit,rows,cs,de=p;ids,z,fa=HEIGHTS[src]
        C=matrix(nets,rows,cs,len(ids));d=C@z
        # Independent direct observed calculation for family-centered/raw contrast.
        if kind!="shared":
            for i,r in enumerate(rows):
                n=nets[r["network"]];h=z[n["j"]].copy()
                if kind=="adjusted":
                    for ix in n["families"]:h[ix]-=h[ix].mean()
                y=n["K"]@h/n["deg"];a,b=n["pairs"][r["pair_index"]]
                close(d[i],y[a]-y[b],"direct pair contrast")
        scores=evaluate(d,de)
        result={"status":"COMPUTED" if scores else "SUPPORT_STOP","roster":ro,"endpoints":{}}
        for k,(inf,ob) in de.items():
            q={**inf,"status":"COMPUTED" if k in scores else "SUPPORT_STOP"}
            if k not in scores:result["endpoints"][k]=q;continue
            v=float(scores[k][0]);q["statistic"]=v
            if k!="local":
                U,V,w,fold=ob;t=U@d;pred=V@d
                q.update(baseline_mse=float(w@(t*t)),prediction_mse=float(w@((t-pred)**2)),gain=v,
                         weighted_sign_agreement=float(w@((t*pred)>0)),positive_held_units=int((t*t-(t-pred)**2>0).sum()))
                fr=[dict(f,observed=float(t[j]),predicted=float(pred[j]),weight=float(w[j]),gain=float(t[j]**2-(t[j]-pred[j])**2),
                          target_refs="|".join(f["target_refs"]),training_refs="|".join(f["training_refs"])) for j,f in enumerate(fold)]
                pd.DataFrame(fr).to_csv(OUT/f"{typ}_{tag}_{k}_held.csv",index=False)
            else:q["root_mean_square_difference_z"]=float(np.sqrt(v))
            result["endpoints"][k]=q
        pd.DataFrame([{**r,"plants":"|".join(sorted(r["plants"])),"contrast_z":float(v)} for r,v in zip(rows,d)]).to_csv(OUT/f"{typ}_{tag}_contrasts.csv",index=False)
        if scores and tag in ["primary","relaxed","coverage75","mapped","shared_family","tallo"]:
            # All eligible sensitivity scores are descriptive. Nulls on primary and
            # specified sensitivity arms are computed without selecting favorable ones.
            v,meta=shuffle_values(nets,src,"family",[SEED,0 if typ=="Frugivory" else 1,1])
            vv=evaluate(C@v,de)
            draws={}
            for k,a in vv.items():
                result["endpoints"][k]["family_height_null"]=null_result(float(scores[k][0]),a,meta)
                draws["family_"+k]=a
            if tag=="primary":
                v,meta=shuffle_values(nets,src,"family_degree",[SEED,0 if typ=="Frugivory" else 1,2])
                vv=evaluate(C@v,de)
                for k,a in vv.items():
                    result["endpoints"][k]["family_degree_height_null"]=null_result(float(scores[k][0]),a,meta)
                    draws["family_degree_"+k]=a
                v,meta=curveball(nets,rows,src,[SEED,0 if typ=="Frugivory" else 1,3]);vv=evaluate(v,de)
                for k,a in vv.items():
                    if k=="disjoint_reference":continue # disjoint list status not invariant to edge swaps
                    result["endpoints"][k]["fixed_margin_null"]=null_result(float(scores[k][0]),a,meta)
                    draws["fixed_margin_"+k]=a
                for k in ["local","reference","geography"]:
                    n="fixed_margin_null" if k=="local" else "family_height_null"
                    pvals[typ+"_"+k]=result["endpoints"][k].get(n,{}).get("p_upper")
            if draws:pd.DataFrame(draws).to_csv(OUT/f"{typ}_{tag}_null_draws.csv",index=False)
        out["arms"][typ][tag]=result
        print("B58K_RESULT",typ,tag,json.dumps({"roster":ro,"endpoints":result["endpoints"]},allow_nan=False,default=str),flush=True)
# Holm fixed six planned primary tests; unsupported p-values counted as1.
keys=[t+"_"+k for t in ["Frugivory","Nectarivory"] for k in ["local","reference","geography"]]
ps={k:pvals.get(k) for k in keys};ordered=sorted((1. if ps[k] is None else ps[k],k) for k in keys)
adj={};prev=0.
for j,(v,k) in enumerate(ordered):
    prev=max(prev,min(1.,v*(len(keys)-j)));adj[k]=None if ps[k] is None else prev
out["primary_raw_p"]=ps;out["primary_holm"]=adj
out["interpretation"]="A height association concerns published plant stature and recorded interaction identities, not actual height of fruit, bat flight, or ecological competition."
dump(OUT/"result.json",out)
print("B58K_HOLM",json.dumps({"raw":ps,"adjusted":adj}),flush=True)
