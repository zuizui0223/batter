"""B59C frozen resource geography: prepare without response, score from frozen artifact."""
import hashlib,io,itertools,json,math,re,sys,unicodedata,zipfile
from pathlib import Path
import numpy as np,pandas as pd
MODE,ROOT,OUT=sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]);OUT.mkdir(parents=True,exist_ok=True)
SEED=20261206
BASE=["bio1","bio4","bio5","bio6","bio12","bio15","within_entropy","between_js","horizontal_entropy","RH98","npp","x","y"]
C=[i for i,n in enumerate(BASE) if n!="within_entropy"]
def require(x,msg):
    if not bool(x):raise ValueError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def readzip(name,pin=None):
    b=(ROOT/name).read_bytes()
    if pin:require(sha(b)==pin,name+" pin")
    z=zipfile.ZipFile(io.BytesIO(b));require(z.testzip() is None,name+" CRC");return z
def member(z,n):
    hits=[p for p in z.namelist() if p.endswith(n)];require(len(hits)==1,n+" unique");return z.read(hits[0])
def tab(z,n,**kw):return pd.read_csv(io.BytesIO(member(z,n)),**kw)
def key(s):
    s=unicodedata.normalize("NFKC",s).casefold()
    return " ".join(re.sub(r"[^\w\s]"," ",s).split())
def ridg(a,y,q):
    mu=a.mean(0);sd=a.std(0);keep=sd>1e-12
    X=np.c_[np.ones(len(a)),(a[:,keep]-mu[keep])/sd[keep]]
    Z=np.c_[np.ones(len(q)),(q[:,keep]-mu[keep])/sd[keep]]
    reg=np.r_[0,np.full(keep.sum(),.05)]
    coef=np.linalg.solve(X.T@X/len(a)+np.diag(reg),X.T@y/len(a))
    Xaug=np.vstack([X/np.sqrt(len(a)),np.diag(np.sqrt(reg))])
    yaug=np.r_[y/np.sqrt(len(a)),np.zeros(len(reg))]
    require(np.allclose(coef,np.linalg.lstsq(Xaug,yaug,rcond=None)[0],atol=1e-9,rtol=1e-9),"ridge replay")
    return Z@coef
if MODE=="prepare":
    Z=readzip("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
    S=json.loads(member(Z,"result.json"));require(S["source_rows"]==3843 and S["fruit_strict_binomial_rows"]==1993,"original source census")
    A=tab(Z,"all_reference_region_rows.csv",dtype=str,keep_default_na=False)
    L=tab(Z,"fruit_resource_ledger.csv",dtype=str,keep_default_na=False)
    D=tab(Z,"old_world_parent_areas.csv",dtype={"area":str},keep_default_na=False)
    P=tab(Z,"botanical_area_properties.csv",dtype=str,keep_default_na=False)
    N=tab(Z,"plant_native_areas.csv",dtype=str,keep_default_na=False)
    l2=dict(zip(P.LEVEL3_COD,P.LEVEL2_COD.map(lambda s:int(float(s)))))
    cw=json.loads(Path(__file__).with_name("b59c_region_crosswalk.json").read_text())
    require(set(cw)==set(A.country_region),"all literal country labels covered")
    require(set().union(*(set(v) for v in cw.values()))<=set(l2.values()),"all mapped level2 codes exist")
    require(len(A)==3843 and len(L)==1993 and L.source_row.is_unique,"source rows")
    require(set(L.source_row)<=set(A.source_row),"source row linkage")
    # Connected components link explicit combined citation labels, conservative punctuation aliases.
    parent={}
    def find(a):
        if a not in parent:parent[a]=a
        if parent[a]!=a:parent[a]=find(parent[a])
        return parent[a]
    def union(a,b):
        a,b=find(a),find(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    labels=sorted(set(A.reference))
    atoms={r:[key(x) for x in r.split(";") if key(x)] for r in labels}
    for r in labels:
        require(atoms[r],"empty reference label")
        for a in atoms[r]:union(atoms[r][0],a)
    comp={r:find(atoms[r][0]) for r in labels}
    uncertain={r for r in labels if any(len(set(re.findall(r"\b(?:18|19|20)\d{2}[a-z]?\b",x)))>1 for x in r.split(";"))}
    A["ref_id"]=A.reference.map(comp);L["ref_id"]=L.reference.map(comp)
    A["possible_groups"]=A.country_region.map(lambda s:";".join(map(str,cw[s])))
    unsafe=set(A.loc[A.possible_groups.eq("")|A.reference.isin(uncertain),"ref_id"])
    groups={r:set().union(*(set(cw[t]) for t in a.country_region)) for r,a in A.groupby("ref_id")}
    A.to_csv(OUT/"reference_geography_ledger.csv",index=False)
    pd.DataFrame([{"ref_id":r,"raw_labels":len(a.reference.unique()),"labels":" | ".join(sorted(a.reference.unique())),"level2":";".join(map(str,sorted(groups[r]))),"unsafe":r in unsafe} for r,a in A.groupby("ref_id")]).to_csv(OUT/"reference_components.csv",index=False)
    D=D[D.area_status=="UNIQUE"].copy()
    ar=sorted(D.area.value_counts().loc[lambda v:v>=5].index)
    D=D[D.area.isin(ar)].copy();require(len(ar)>=24,"area support")
    D["level2"]=D.area.map(l2);require(D.level2.notna().all(),"all area groups")
    E=D.groupby("area")[BASE].mean().loc[ar].to_numpy(float);require(np.isfinite(E).all(),"environment finite")
    G=np.array([l2[a] for a in ar]);require(len(set(G))>=4,"group support")
    plant={p:set(x.area) for p,x in N.groupby("accepted_id")}
    L=L[L.bat_range_match.eq("True")&~L.ref_id.isin(unsafe)].copy()
    require(len(L)>0,"mapped safe rows")
    def info(a):
        good=a[a.name_status.eq("matched")&a.accepted_id.isin(plant)]
        ids=set(good.accepted_id);n=a.plant.nunique()
        return ids,(good.plant.nunique()/n if n else 0.)
    sp=[];roster=[]
    for bat,a in L.groupby("bat"):
        ids,cov=info(a);ok=len(ids)>=3 and cov>=.8
        roster.append({"bat":bat,"native_ids":len(ids),"coverage":cov,"safe_refs":a.ref_id.nunique(),"admitted":ok,"genus":a.range_genus.iloc[0]})
        if ok:sp.append(bat)
    pd.DataFrame(roster).to_csv(OUT/"roster_audit.csv",index=False)
    foldgroups=[int(g) for g in sorted(set(G)) if (G==g).sum()>=3 and (G!=g).sum()>=15 and len(set(G[G!=g]))>=3]
    require(foldgroups,"no score folds")
    rows=[];pred=[];X=np.full((len(sp),len(ar)),np.nan);foldX=np.full((len(set(G)),len(sp),len(ar)),np.nan);bg=np.full((len(set(G)),len(ar)),np.nan)
    allgroups=sorted(set(G))
    for j,g in enumerate(allgroups):
        ban={r for r,k in groups.items() if g in k}|unsafe
        ext=L[~L.ref_id.isin(ban)]
        require(not any(g in groups[r] for r in ext.ref_id),"reference leak")
        eligible={}
        for i,b in enumerate(sp):
            a=ext[ext.bat==b];ids,cov=info(a);ok=len(ids)>=3 and cov>=.8
            rows.append({"level2":int(g),"bat":b,"valid":ok,"source_refs":a.ref_id.nunique(),"native_ids":len(ids),"coverage":cov,"scored_fold":int(g) in foldgroups,"held_areas":int((G==g).sum())})
            if not ok:continue
            z=np.array([sum(k in plant[t] for t in ids)/len(ids) for k in ar])
            foldX[j,i]=z;X[i,G==g]=z[G==g];eligible[i]=ids
        if eligible:
            U=set().union(*eligible.values());bg[j]=[sum(k in plant[t] for t in U)/len(U) for k in ar]
    R=pd.DataFrame(rows);R.to_csv(OUT/"list_support.csv",index=False)
    eligible=R[R.scored_fold&R.valid];counts={str(g):int((eligible.level2==g).sum()) for g in foldgroups}
    good=[g for g in foldgroups if counts[str(g)]>=10];held=sum(int((G==g).sum()) for g in foldgroups);qualified=sum(int((G==g).sum()) for g in good)
    paircov=len(eligible)/(len(sp)*len(foldgroups)) if sp else 0.
    areaqual=qualified/held if held else 0.
    support=paircov>=.8 and len(good)>=8 and areaqual>=.8
    complete=np.isfinite(X).all(1)
    genus=[str(L.loc[L.bat==b,"range_genus"].iloc[0]) for b in sp]
    degree=[int(math.floor(math.log2(len(info(L[L.bat==b])[0])))) for b in sp]
    np.savez_compressed(OUT/"features.npz",areas=np.array(ar),groups=G,allgroups=np.array(allgroups),foldgroups=np.array(foldgroups),species=np.array(sp),genus=np.array(genus),degree=np.array(degree),env=E,foldX=foldX,background=bg,crossfit=X)
    # No observed response exported; only mapped IDs and grouping, predictors.
    D[["parent_id","area","level2"]].to_csv(OUT/"parent_ids.csv",index=False)
    out={"stage":"B59C_PREPARE","effect_scoring":False,"status":"BROAD_SUPPORT_PASS" if support else "BROAD_SUPPORT_STOP","source_rows":len(A),"literal_regions":len(cw),"literal_refs":len(labels),"reference_components":len(groups),"uncertain_multi_year_labels":sorted(uncertain),"unsafe_components":len(unsafe),"multi_label_components":int(sum(a.reference.nunique()>1 for _,a in A.groupby("ref_id"))),"safe_mapped_rows":len(L),"areas":len(ar),"groups":len(set(G)),"parents":len(D),"roster":len(sp),"genera":len(set(genus)),"folds":len(foldgroups),"eligible_pairs":len(eligible),"original_pairs":len(sp)*len(foldgroups),"pair_coverage":paircov,"fold_species":counts,"qualified_folds":len(good),"held_areas":held,"held_area_coverage_all":held/len(ar),"qualified_area_coverage":areaqual,"balanced_bats":int(complete.sum()),"balanced_genera":len(set(np.array(genus)[complete])),"features_sha256":sha((OUT/"features.npz").read_bytes()),"roster_sha256":sha((OUT/"roster_audit.csv").read_bytes()),"support_sha256":sha((OUT/"list_support.csv").read_bytes()),"parent_sha256":sha((OUT/"parent_ids.csv").read_bytes()),"species":sp}
    (OUT/"result.json").write_text(dump(out));print("B59C_SUPPORT",dump(out),flush=True)
elif MODE=="score":
    Z=readzip("prepared.zip");S=json.loads(member(Z,"result.json"))
    require(S["effect_scoring"] is False,"frozen support only")
    for n,k in [("features.npz","features_sha256"),("roster_audit.csv","roster_sha256"),("list_support.csv","support_sha256"),("parent_ids.csv","parent_sha256")]:
        require(sha(member(Z,n))==S[k],n+" frozen hash")
    with np.load(io.BytesIO(member(Z,"features.npz")),allow_pickle=False) as a:
        ar,G,allg,foldg,sp,gen,degree,E,F,B,X=[a[k] for k in ["areas","groups","allgroups","foldgroups","species","genus","degree","env","foldX","background","crossfit"]]
    P=tab(Z,"parent_ids.csv");R=tab(Z,"list_support.csv")
    A=readzip("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f")
    raw=member(A,"all_bat_range_cache.npz");require(sha(raw)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        names=np.array([norm(v) for v in a["names"]]);families=a["family"];M=np.unpackbits(a["packed"],axis=1,count=51120)
    ix={s:i for i,s in enumerate(names)};require(all(families[ix[s]]=="Pteropodidae" for s in sp),"Pteropodidae roster")
    Y=np.array([[M[ix[s],P.loc[P.area==a,"parent_id"].to_numpy(int)].mean() for a in ar] for s in sp])
    active=np.ptp(Y,axis=1)>1e-12;zero=np.all(Y==0,axis=1)
    rows=[];pred=[];mods=["C","CF","CR","CFR","CF_background","CFR_background"]
    for g in foldg:
        j=int(np.where(allg==g)[0][0]);tr=G!=g;te=~tr
        for i,s in enumerate(sp):
            z=F[j,i];ok=np.isfinite(z).all()
            q=R[(R.level2==g)&(R.bat==s)]
            require(len(q)==1 and bool(q.valid.iloc[0])==ok,"frozen eligibility replay")
            if not ok:continue
            bg=B[j];require(np.isfinite(bg).all(),"shared background")
            d={"C":E[:,C],"CF":E,"CR":np.c_[E[:,C],z],"CFR":np.c_[E,z],"CF_background":np.c_[E,bg],"CFR_background":np.c_[E,z,bg]}
            row={"bat":s,"level2":int(g),"active":bool(active[i]),"held_areas":int(te.sum())}
            pp={}
            for m,a in d.items():
                v=ridg(a[tr],Y[i,tr],a[te]);row[m]=float(np.mean((v-Y[i,te])**2));pp[m]=v
            rows.append(row)
            for k,a in enumerate(ar[te]):
                pred.append({"bat":s,"area":a,"level2":int(g),"observed":Y[i,te][k],"R":z[te][k],"background":bg[te][k],**{m:v[k] for m,v in pp.items()}})
    require(len(rows)==S["eligible_pairs"],"frozen pair count")
    tab0=pd.DataFrame(rows);tab0.to_csv(OUT/"fold_losses.csv",index=False);pd.DataFrame(pred).to_csv(OUT/"predictions.csv",index=False)
    def summarize(t):
        if t.empty:return {"status":"EMPTY"}
        f=t.groupby("level2")[mods].mean();s=t.groupby("bat")[mods].mean()
        losses=f.mean().to_dict();out={"pairs":len(t),"folds":len(f),"bats":len(s),"losses":losses,"gains":{}}
        for lo,hi in [("CF","CFR"),("CF","CF_background"),("CF_background","CFR"),("C","CF"),("CR","CFR"),("C","CR"),("CF_background","CFR_background")]:
            d=f[lo]-f[hi];ds=s[lo]-s[hi]
            out["gains"][lo+"_"+hi]={"absolute":float(d.mean()),"relative":float(d.mean()/losses[lo]) if losses[lo]>0 else None,"positive_folds":int((d>0).sum()),"positive_species":int((ds>0).sum()),"folds":d.to_dict()}
        return out
    def residual(mask):
        n=int(mask.sum());genera=len(set(gen[mask]))
        if n<10 or genera<5:return {"status":"SUPPORT_STOP","bats":n,"genera":genera}
        z=E.copy();keep=z.std(0)>1e-12;z=(z[:,keep]-z[:,keep].mean(0))/z[:,keep].std(0)
        cols=[]
        for c in z.T:
            if not any(min(np.max(abs(c-v)),np.max(abs(c+v)))<=1e-12 for v in cols):cols.append(c)
        z=np.column_stack([np.ones(len(ar)),*cols]);rank=np.linalg.matrix_rank(z)
        if rank!=z.shape[1] or len(ar)-rank<10:return {"status":"DESIGN_STOP","rank":int(rank),"columns":z.shape[1]}
        q=np.linalg.qr(z,mode="reduced")[0]
        def proj(a):
            v=a-a@q@q.T;v=v-v.mean(0);require(np.max(abs(v@z))<1e-7,"projection closure");return v
        x,y=proj(X[mask]),proj(Y[mask]);den=np.sqrt(np.mean(x*x)*np.mean(y*y))
        if den<=1e-14:return {"status":"CONSTANT_RESIDUAL_STOP"}
        def stat(v):return float(np.mean(x[v]*y)/den)
        obs=stat(np.arange(n))
        def null(group):
            pools=[np.flatnonzero(group==g) for g in sorted(set(group))]
            pools=[p for p in pools if len(p)>1 and np.max(np.ptp(x[p],axis=0))>1e-12]
            count=math.prod(math.factorial(len(p)) for p in pools)
            a=[];seen=set()
            if count<=100000:
                for pp in itertools.product(*(itertools.permutations(p) for p in pools)):
                    k=np.arange(n)
                    for p,t in zip(pools,pp):k[p]=t
                    a.append(stat(k))
                exact=True;distinct=count
            else:
                rng=np.random.default_rng(SEED)
                for _ in range(1999):
                    k=np.arange(n)
                    for p in pools:k[p]=rng.permutation(p)
                    seen.add(k.tobytes());a.append(stat(k))
                exact=False;distinct=len(seen)
            a=np.array(a);mu=a.mean();valid=a.std()>1e-12 and distinct>1
            h=int((abs(a-mu)>=abs(obs-mu)-1e-12).sum())
            return {"status":"COMPUTED" if valid else "DEGENERATE","exact":exact,"assignments":count,"distinct":distinct,"movable_bats":sum(map(len,pools)),"null_mean":float(mu),"p":(h/len(a) if exact else (h+1)/(len(a)+1)) if valid else None}
        gg=gen[mask];dd=degree[mask].astype(str)
        return {"status":"COMPUTED","bats":n,"genera":genera,"r":obs,"genus":null(gg),"degree":null(dd),"genus_degree":null(np.array([f"{g}|{d}" for g,d in zip(gg,dd)]))}
    complete=np.isfinite(X).all(1)
    good=[int(g) for g,k in S["fold_species"].items() if k>=10]
    out={"stage":"B59C_SCORE","status":S["status"],"support":S,"all_eligible":summarize(tab0),"qualifying_folds":summarize(tab0[tab0.level2.isin(good)]) if not tab0.empty else {"status":"EMPTY"},"variable_range_sensitivity":summarize(tab0[tab0.active]) if not tab0.empty else {"status":"EMPTY"},"zero_range_species":list(sp[zero]),"constant_range_species":list(sp[~active]),"balanced_residual":residual(complete),"variable_balanced_residual":residual(complete&active),"interpretation":"Independent compiled diet lineage, shared mapped range and environmental pipeline. Coarse botanical-area presence, not local food abundance or feeding height. Country-level conservative reference exclusion. If broad support fails, score is descriptive only."}
    (OUT/"result.json").write_text(dump(out));print("B59C_RESULT",dump(out),flush=True)
else:raise ValueError(MODE)
