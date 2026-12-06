"""B61A prepare and score regional documented-resource overlap versus wing distance."""
import hashlib,io,json,sys,zipfile,math,itertools
from pathlib import Path
import numpy as np,pandas as pd
MODE,ROOT,OUT=sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(a):return json.dumps(a,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def zread(f,pin=None):
    b=(ROOT/f).read_bytes()
    if pin:req(sha(b)==pin,f+" hash")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,f+" CRC");return z
def member(z,n):
    p=[s for s in z.namelist() if s.endswith(n)];req(len(p)==1,n+" unique");return z.read(p[0])
def csv(z,n,**k):return pd.read_csv(io.BytesIO(member(z,n)),**k)
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def boolv(s):
    a=s.astype(str).str.casefold();req(a.isin(["true","false"]).all(),"bool");return a.eq("true")
def counts(d):
    return {"rows":len(d),"bats":len(set(d.a)|set(d.b)),"pairs":len(d[["a","b"]].drop_duplicates()),"areas":d.area.nunique(),"groups":d.group.nunique()}
def valid_broad(d):
    t=counts(d);return t["groups"]>=8 and t["areas"]>=24 and t["bats"]>=15 and t["pairs"]>=50
def combined_gate(d):
    if set(d.lineage)!={"new_world","old_world"}:return False
    s={k:counts(t) for k,t in d.groupby("lineage")}
    return sum(t["groups"] for t in s.values())>=8 and all(t["groups"]>=4 and t["areas"]>=10 and t["bats"]>=10 and t["pairs"]>=20 for t in s.values())
if MODE=="prepare":
    R=zread("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f")
    raw=member(R,"all_bat_range_cache.npz");req(sha(raw)=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range member")
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        names=np.array([norm(v) for v in a["names"]]);fam=a["family"];gen=a["genus"];M=np.unpackbits(a["packed"],axis=1,count=51120).astype(bool)
    req(M.shape==(1141,51120) and M.sum()==335117 and len(set(names))==1141,"range census")
    idx={s:i for i,s in enumerate(names)}
    N=zread("b58r.zip","e1bfbf37db508e7db1f975a7d28bd8bcea2ccea36373674edc6818487ff887b7")
    nw=csv(N,"primary_pair_area_resources.csv",dtype={"area":str,"group":str})
    req(len(nw)==1460 and boolv(nw.both_nonempty).sum()==1402,"archived primary pair census")
    nw["lineage"]="new_world"
    B=zread("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
    Q=zread("b59c.zip","91a1ad349c8185155aba6c8db1a341923adc9f191b4ba9f44959dc2a25d05450")
    L=csv(B,"fruit_resource_ledger.csv",dtype=str,keep_default_na=False)
    A=csv(B,"all_reference_region_rows.csv",dtype=str,keep_default_na=False)
    refs=csv(Q,"reference_geography_ledger.csv",dtype=str,keep_default_na=False)
    C=csv(Q,"reference_components.csv",dtype=str,keep_default_na=False)
    req(len(A)==len(refs)==3843 and len(C)==311 and len(L)==1993,"old world reference census")
    req(refs.source_row.is_unique and C.ref_id.is_unique and len(set(refs.ref_id))==311,"reference identity")
    req(A.sort_values("source_row")[["source_row","reference","country_region"]].reset_index(drop=True).equals(refs.sort_values("source_row")[["source_row","reference","country_region"]].reset_index(drop=True)),"frozen reference replay")
    unsafe=set(C.loc[boolv(C.unsafe),"ref_id"])
    groupmap={r:set(g.split(";"))-set([""]) for r,g in zip(C.ref_id,C.level2)}
    L=L.merge(refs[["source_row","ref_id"]],on="source_row",validate="one_to_one")
    L=L[boolv(L.bat_range_match)&~L.ref_id.isin(unsafe)].copy()
    plant=csv(B,"plant_native_areas.csv",dtype=str,keep_default_na=False)
    native={p:set(a.area) for p,a in plant.groupby("accepted_id")}
    D=csv(B,"old_world_parent_areas.csv",dtype={"area":str},keep_default_na=False)
    P=csv(B,"botanical_area_properties.csv",dtype=str,keep_default_na=False)
    l2=dict(zip(P.LEVEL3_COD,P.LEVEL2_COD.map(lambda v:str(int(float(v))))))
    D=D[D.area_status=="UNIQUE"].copy()
    ar=sorted(D.area.value_counts().loc[lambda v:v>=5].index);D=D[D.area.isin(ar)].copy()
    req(len(ar)==62 and len(D)==1757 and D.parent_id.is_unique,"B59C area roster")
    D["group"]=D.area.map(l2);req(D.group.notna().all(),"level2")
    rows=[];audit=[]
    for g,q in D.groupby("group"):
        ban=unsafe|{r for r,p in groupmap.items() if g in p}
        ext=L[~L.ref_id.isin(ban)]
        req(not any(g in groupmap[r] for r in ext.ref_id),"held reference leak")
        lists={}
        for bat,t in ext.groupby("bat"):
            good=t[t.name_status.eq("matched")&t.accepted_id.isin(native)];ids=set(good.accepted_id);cov=good.plant.nunique()/t.plant.nunique();refn=good.ref_id.nunique()
            ok=len(ids)>=3 and cov>=.8 and refn>=2
            audit.append({"group":g,"bat":bat,"list_size":len(ids),"coverage":cov,"external_refs":refn,"admitted":ok})
            if ok:lists[bat]=ids
        bats=sorted(lists)
        for area,t in q.groupby("area"):
            if len(bats)<2:continue
            m=M[[idx[s] for s in bats]][:,t.parent_id.to_numpy(int)].astype(np.int64);n=m@m.T
            av={s:{p for p in lists[s] if area in native[p]} for s in bats}
            for i,j in zip(*np.triu_indices(len(bats),1)):
                if n[i,j]==0:continue
                a,b=bats[i],bats[j];p,s=lists[a],lists[b];u,v=av[a],av[b];I=p&s;J=p|s;K=u&v;U=u|v
                rows.append({"lineage":"old_world","group":g,"area":area,"a":a,"b":b,"co_parent_count":int(n[i,j]),"a_list":len(p),"b_list":len(s),"shared_list":len(I),"a_native_present":len(u),"b_native_present":len(v),"shared_present":len(K),"union_present":len(U),"full_jaccard":len(I)/len(J),"regional_jaccard":len(K)/len(U) if U else np.nan,"both_nonempty":bool(u and v),"one_nonempty":bool(u)^bool(v),"neither_nonempty":not bool(u or v)})
    ow=pd.DataFrame(rows)
    req(len(ow)>0,"old world pairs")
    ow.to_csv(OUT/"old_world_pair_area_resources.csv",index=False);pd.DataFrame(audit).to_csv(OUT/"old_world_external_list_support.csv",index=False)
    cols=["lineage","group","area","a","b","co_parent_count","a_list","b_list","shared_list","a_native_present","b_native_present","shared_present","union_present","full_jaccard","regional_jaccard","both_nonempty","one_nonempty","neither_nonempty"]
    d=pd.concat([nw[cols],ow[cols]],ignore_index=True);d["a"]=d.a.map(norm);d["b"]=d.b.map(norm)
    req(not d.duplicated(["lineage","group","area","a","b"]).any(),"unique pair-area")
    req(all(a<b for a,b in zip(d.a,d.b)) and set(d.a)|set(d.b)<=set(names),"ordered range names")
    d["genus_a"]=[str(gen[idx[s]]) for s in d.a];d["genus_b"]=[str(gen[idx[s]]) for s in d.b]
    d["same_genus"]=d.genus_a.eq(d.genus_b)
    rr={}
    for a,b in d[["a","b"]].drop_duplicates().itertuples(index=False):
        aa,bb=M[idx[a]],M[idx[b]];rr[(a,b)]=np.sum(aa&bb)/np.sum(aa|bb)
    d["range_jaccard"]=[rr[(a,b)] for a,b in zip(d.a,d.b)]
    req((d.co_parent_count>0).all(),"co-range")
    T=zread("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213")
    t=csv(T,"fine_trait_mapping.csv");t["name"]=t.species.map(norm);t=t.set_index("name").loc[names].reset_index()
    req(np.array_equal(t.family,fam) and np.array_equal(t.genus,gen),"trait taxonomy")
    for tag,axes,n in [("wing",["AR","WL_N_m2"],264),("bone",["LD3_FL","LD5_FL"],76)]:
        x=t[axes].to_numpy(float);good=np.isfinite(x).all(1)&(x>0).all(1);req(good.sum()==n,tag+" frozen trait roster")
        z=np.full(x.shape,np.nan);v=np.log(x[good]);z[good]=(v-v.mean(0))/v.std(0)
        t[tag+"_1"]=z[:,0];t[tag+"_2"]=z[:,1]
        d[tag+"_supported"]=d.a.isin(set(names[good]))&d.b.isin(set(names[good]))
    t[["name","genus","family","wing_1","wing_2","bone_1","bone_2"]].to_csv(OUT/"trait_vectors.csv",index=False)
    d.to_csv(OUT/"pair_area.csv",index=False)
    both=d[boolv(d.both_nonempty)]
    summary={}
    for tag in ["all","wing","bone"]:
        q=both if tag=="all" else both[both[tag+"_supported"]]
        summary[tag]={"combined_gate":combined_gate(q),"lineages":{k:{**counts(v),"broad_gate":valid_broad(v)} for k,v in q.groupby("lineage")}}
    info={"stage":"B61A_PREPARE","effect_scoring":False,"all_pairs":{k:counts(v) for k,v in d.groupby("lineage")},"support":summary,"pair_sha":sha((OUT/"pair_area.csv").read_bytes()),"traits_sha":sha((OUT/"trait_vectors.csv").read_bytes())}
    (OUT/"result.json").write_text(dump(info));print("B61A_SUPPORT",dump(info),flush=True)
elif MODE=="score":
    Z=zread("prepared.zip","3bd00a20822c6f92109c5d8db8204824e6525238eec7bb3e173476010b203635")
    S=json.loads(member(Z,"result.json"));req(S["effect_scoring"] is False,"frozen support")
    raw=member(Z,"pair_area.csv");req(sha(raw)==S["pair_sha"],"frozen pair bytes")
    d=pd.read_csv(io.BytesIO(raw),dtype={"group":str,"area":str});raw=member(Z,"trait_vectors.csv");req(sha(raw)==S["traits_sha"],"frozen traits")
    t=pd.read_csv(io.BytesIO(raw)).set_index("name")
    def weights(q):
        w=np.zeros(len(q))
        for _,a in q.groupby("lineage"):
            for _,b in a.groupby("group"):
                for _,c in b.groupby("area"):
                    w[c.index]=c.co_parent_count/c.co_parent_count.sum()/b.area.nunique()/a.group.nunique()/q.lineage.nunique()
        req(abs(w.sum()-1)<1e-12,"weights");return w
    def arithmetic(q):
        q=q.reset_index(drop=True);w=weights(q);both=boolv(q.both_nonempty).to_numpy();v=q[both].reset_index(drop=True)
        if v.empty:return {"status":"EMPTY"}
        ww=w[both]/w[both].sum();req(abs(ww.sum()-1)<1e-12,"conditional weights");a=v.full_jaccard.to_numpy(float);b=v.regional_jaccard.to_numpy(float)
        return {**counts(v),"weighted_both":float(w@both),"full_jaccard":float(ww@a),"regional_jaccard":float(ww@b),"delta":float(ww@(b-a)),"zero_documented_shared":float(ww@(b==0)),"lost_all_given_original_overlap":float(ww@((a>0)&(b==0))/(ww@(a>0))) if (ww@(a>0))>0 else None,"positive_group_deltas":sum(float(ww[v.group.to_numpy()==g]@(b-a)[v.group.to_numpy()==g])>0 for g in v.group.unique())}
    desc={k:arithmetic(v) for k,v in d.groupby("lineage")}
    req(abs(desc["new_world"]["full_jaccard"]-.077943682)<1e-8 and abs(desc["new_world"]["regional_jaccard"]-.124952639)<1e-8,"B58R arithmetic replay")
    def prep(q,tag):
        q=q.reset_index(drop=True);w=weights(q);sw=np.sqrt(w)
        x=t[[tag+"_1",tag+"_2"]].to_numpy(float);ix={s:i for i,s in enumerate(t.index)}
        ia=np.array([ix[s] for s in q.a]);ib=np.array([ix[s] for s in q.b])
        act=np.unique(np.r_[ia,ib]);req(np.isfinite(x[act]).all(),"trait complete")
        a,b=np.log(q.a_list.to_numpy(float)),np.log(q.b_list.to_numpy(float))
        c,e=np.log(q.a_native_present.to_numpy(float)),np.log(q.b_native_present.to_numpy(float))
        A=pd.get_dummies(q.lineage+"|"+q.area,dtype=float).to_numpy()
        X=np.column_stack([A,q.same_genus.astype(float), (a+b)/2,abs(a-b),(c+e)/2,abs(c-e),q.range_jaccard])
        U,s,V=np.linalg.svd(sw[:,None]*X,full_matrices=False);rank=int((s>max(X.shape)*np.finfo(float).eps*s[0]).sum());U=U[:,:rank]
        def proj(v):
            z=sw*v;z=z-U@(U.T@z);req(np.max(abs(U.T@z),initial=0)<1e-8,"projection closure");return z
        y=q.regional_jaccard.to_numpy(float);ry=proj(y)
        def metric(v):
            rx=proj(v);den=np.linalg.norm(rx)*np.linalg.norm(ry)
            return float(rx@ry/den) if den>1e-14 else None
        dist=np.linalg.norm(x[ia]-x[ib],axis=1)/np.sqrt(2)
        r=metric(dist);rx=proj(dist)
        dc=dist-w@dist;yc=y-w@y;den=np.sqrt((w@(dc*dc))*(w@(yc*yc)))
        info={**counts(q),"raw_r":float(w@(dc*yc)/den) if den>1e-14 else None,"partial_r":r,"slope":float(rx@ry/(rx@rx)) if rx@rx>1e-14 else None,"design_rank":rank,"residual_df":len(q)-rank}
        return info,metric,x,ia,ib,act
    out={"stage":"B61A_SCORE","support":S["support"],"resource_geography":desc,"traits":{}}
    for tag in ["wing","bone"]:
        q=d[boolv(d.both_nonempty)&boolv(d[tag+"_supported"])].copy()
        ans={"combined_support":combined_gate(q),"lineages":{}}
        for k,v in q.groupby("lineage"):
            info,_,_,_,_,_=prep(v,tag)
            info["broad_gate"]=valid_broad(v)
            info["leave_group"]={g:prep(v[v.group!=g],tag)[0]["partial_r"] for g in sorted(set(v.group)) if len(v[v.group!=g])>=10}
            ans["lineages"][k]=info
        if len(q):
            info,metric,x,ia,ib,act=prep(q,tag);ans["pooled"]=info
            ans["equal_lineage_mean_r"]=float(np.mean([v["partial_r"] for v in ans["lineages"].values()])) if len(ans["lineages"])==2 and all(v["partial_r"] is not None for v in ans["lineages"].values()) else None
            genus=t.genus.to_numpy(str);pools=[act[genus[act]==g] for g in sorted(set(genus[act]))]
            pools=[p for p in pools if len(p)>1 and np.max(np.ptp(x[p],axis=0))>1e-12]
            movable=sum(map(len,pools));nperm=math.prod(math.factorial(len(p)) for p in pools)
            null={"status":"SUPPORT_STOP","movable_species":movable,"genus_pools":len(pools),"possible_assignments":str(nperm)}
            # No p-values when the cross-lineage geographic or node support gate fails.
            if tag=="wing" and ans["combined_support"] and movable>=10 and len(pools)>=5 and nperm>=100 and info["partial_r"] is not None and info["residual_df"]>=10:
                rng=np.random.default_rng(20261206);v=[];seen=set()
                for _ in range(1999):
                    ix=np.arange(len(x))
                    for p in pools:ix[p]=rng.permutation(p)
                    seen.add(ix[act].tobytes());z=metric(np.linalg.norm(x[ix[ia]]-x[ix[ib]],axis=1)/np.sqrt(2))
                    if z is not None:v.append(z)
                a=np.array(v)
                if len(a)==1999 and len(seen)>=100 and a.std()>1e-12:
                    mu=float(a.mean());obs=info["partial_r"];null.update(status="COMPUTED",distinct_assignments=len(seen),null_mean=mu,null_sd=float(a.std()),p_two_sided=float((1+(abs(a-mu)>=abs(obs-mu)-1e-12).sum())/2000))
                    pd.DataFrame({"partial_r":a}).to_csv(OUT/"wing_genus_null.csv",index=False)
                else:null.update(status="DEGENERATE",distinct_assignments=len(seen))
            ans["genus_null"]=null
        out["traits"][tag]=ans
    out["limits"]="Documented potential shared resources and mapped range, not true local diet overlap, abundance, replacement, competition or vertical use. Different geographic windows and source resolution; no causal lineage comparison. No inferential p-values on support stops."
    (OUT/"result.json").write_text(dump(out));print("B61A_RESULT",dump(out),flush=True)
else:raise ValueError(MODE)
