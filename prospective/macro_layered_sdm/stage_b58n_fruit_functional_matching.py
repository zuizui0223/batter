"""B58N: fruit functional matching and disjoint-taxonomy portfolio similarity.
Original sources pinned; no resource-height/flight-height claim.
Usage: script ROOT OUT prepare|score.
"""
import hashlib,io,json,math,re,sys,zipfile
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
import pandas as pd
import openpyxl
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
MODE=sys.argv[3];SEED=20261206;N=1999
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(x):return hashlib.sha256(x).hexdigest()
def norm(x):return " ".join(str(x).strip().casefold().replace("_"," ").split())
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def close(a,b,m,tol=1e-9):req(np.allclose(a,b,rtol=tol,atol=tol),m)
def recover(f,pin,names):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in names:
            h=[k for k in z.namelist() if k.endswith(n)];req(len(h)==1,n+" unique");out[n]=z.read(h[0])
        return out
def csv(x,**kw):return pd.read_csv(io.BytesIO(x),**kw)
F=recover("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["plant_name_resolution.csv","resource_source_ledger.csv"])
G=recover("gift.zip","9869365a75a854b42265958207c8b5389a7090ec029f4fe9ae6af5af7335bb1b",["gift_resource_heights.csv","result.json"])
C=recover("combine.zip","95a23348f439c8dff9545427509653e19a1bc6092b0e4ff8b4830f51e7b86b91",["combine_reported.csv","combine_sources.csv"])
W=recover("b57.zip","8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",["fine_trait_mapping.csv"])
M=recover("b58m.zip","8f417d4dc2430f819a6f7545b2e917217fbae36c958b1c6efa7cd917075bf723",["NeotFruitMorpho.xlsx","source_receipt.json"])
B=recover("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["NeoBat_Interactions_Records.csv","NeoBat_Interactions_References.csv"])
req(json.loads(M["source_receipt.json"])["status"]=="PASS","new source gate")
req(sha(M["NeotFruitMorpho.xlsx"])=="6c7a4bbfeb61bb54ca296d239c69102eea2655382c1a7a00967b76d7389c5260","workbook pin")
P=csv(F["plant_name_resolution.csv"],dtype=str,keep_default_na=False);L=csv(F["resource_source_ledger.csv"],dtype=str,keep_default_na=False)
req(len(P)==410 and P.input_plant.is_unique and len(L)==1840,"source ledger")
raw=csv(B["NeoBat_Interactions_Records.csv"],dtype=str,keep_default_na=False,encoding="latin-1")
req(len(raw)==2571 and raw.IDCode.is_unique,"original record census")
raw["bat"]=raw.CurrentBatSpecies.map(norm);raw["plant"]=raw.CurrentPlantSpecies.map(norm)
key=["bat","plant","RefCode","SiteCode","Interaction","PlantFamily"]
cnt=Counter(map(tuple,raw[key].to_numpy()))
req(all(cnt[k]==v for k,v in Counter(map(tuple,L[key].to_numpy())).items()),"original qualified record identities")
L=L[L.Interaction=="Frugivory"].copy()
req(len(L)==1346 and L.bat.nunique()==59,"fruit raw census")
Pm=P[P.status=="matched"].copy();req(Pm.accepted_id.nunique()==367,"accepted IDs")
P0=Pm.drop_duplicates("accepted_id").set_index("accepted_id")
family=P0.family.to_dict();alias=defaultdict(set)
for a in Pm.itertuples():
    for s in [a.input_plant,a.accepted_name]:alias[norm(s)].add(a.accepted_id)
lookup={k:next(iter(v)) for k,v in alias.items() if len(v)==1}
wb=openpyxl.load_workbook(io.BytesIO(M["NeotFruitMorpho.xlsx"]),read_only=True,data_only=True)
heads=list(next(wb["dataset"].iter_rows(min_row=1,max_row=1,values_only=True)))[:16]
expected=["FAM","GEN","GEN_ sp.","FRDIAM","FRLENG","SDIAM","SLENG","FRFM","PFM","SFM","PDM","SDM","SEEDS","P/S(wet)","P/S(dry)","SOURCE"]
req(heads==expected,"fruit schema")
meta={r[1]:r[2] for r in wb["matadata"].iter_rows(values_only=True) if r[1] is not None}
for k,unit in [("FRDIAM","mm"),("FRLENG","mm"),("SDIAM","mm"),("SLENG","mm"),("FRFM","g")]:
    req(unit in str(meta[k]),"unit metadata "+k)
df=pd.DataFrame([list(r)[:16] for r in wb["dataset"].iter_rows(min_row=2,values_only=True)],columns=heads)
df=df[df["GEN_ sp."].notna()].copy();df["name"]=df["GEN_ sp."].map(norm)
df["accepted_id"]=df.name.map(lookup)
df["reference"]=df.SOURCE.map(lambda x:str(x).strip() if pd.notna(x) else "")
traitcols=["FRDIAM","FRLENG","SDIAM","SLENG","FRFM","PFM","SFM","PDM","SDM","SEEDS"]
Q=df[df.accepted_id.notna() & df.reference.ne("")].copy()
Q["source_family_agrees"]=[norm(f)==norm(family[p]) for f,p in zip(Q.FAM,Q.accepted_id)]
Q.to_csv(OUT/"fruit_source_rows.csv",index=False)
traits=pd.DataFrame(index=sorted(P0.index));traits["family"]=[family[p] for p in traits.index]
records=[]
for k in traitcols:
    d=Q[["accepted_id","reference",k]].copy();v=pd.to_numeric(d[k],errors="coerce")
    ok=np.isfinite(v)&(v>0);d=d[ok].copy();d["log"]=np.log(v[ok])
    by=d.groupby(["accepted_id","reference"]).log.median()
    agg=by.groupby(level=0).agg(["median","min","max","count"])
    traits[k]=agg["median"];traits[k+"_sources"]=agg["count"]
    for p,row in agg.iterrows():records.append({"accepted_id":p,"trait":k,"value":float(np.exp(row["median"])),"sources":int(row["count"]),"min_source_value":float(np.exp(row["min"])),"max_source_value":float(np.exp(row["max"]))})
Gt=csv(G["gift_resource_heights.csv"],dtype={"accepted_id":str},keep_default_na=False)
req(len(Gt)==211 and Gt.accepted_id.is_unique and set(Gt.accepted_id)<=set(traits.index),"GIFT roster")
v=pd.to_numeric(Gt.height_m,errors="coerce");req((v>0).all() and np.isfinite(v).all(),"GIFT height")
traits["HEIGHT"]=pd.Series(np.log(v.to_numpy()),index=Gt.accepted_id)
traits.index.name="accepted_id";traits.to_csv(OUT/"plant_log_traits.csv")
pd.DataFrame(records).to_csv(OUT/"fruit_aggregate_receipt.csv",index=False)
req(sha(C["combine_reported.csv"])=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","reported pin")
req(sha(C["combine_sources.csv"])=="f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","sources pin")
a=csv(C["combine_reported.csv"],dtype=str,keep_default_na=False);b=csv(C["combine_sources.csv"],dtype=str,keep_default_na=False)
key0=["order","iucn2020_binomial","phylacine_binomial"]
req(len(a)==len(b)==6263 and not a.duplicated(key0).any() and not b.duplicated(key0).any(),"COMBINE keys")
a=a[key0+["family","genus","adult_mass_g"]].merge(b[key0+["adult_mass_g"]],on=key0,suffixes=("","_source"),validate="one_to_one")
a=a[a.order.str.casefold()=="chiroptera"].copy();a["name"]=a.iucn2020_binomial.map(norm)
a["same_name"]=a.name==a.phylacine_binomial.map(norm)
a["mass"]=pd.to_numeric(a.adult_mass_g,errors="coerce");bad=a.adult_mass_g_source.str.casefold().str.strip()
good=a.same_name & ~a.name.duplicated(keep=False)&np.isfinite(a.mass)&(a.mass>0)&~bad.isin(["","na","nan","unknown"])&~bad.str.contains("imput|split from",regex=True)
mass=a[good].set_index("name").sort_index();req(len(mass)>100 and mass.index.is_unique,"reported mass roster")
wt=csv(W["fine_trait_mapping.csv"]);wt["name"]=wt.species.map(norm)
ok=np.isfinite(wt[["AR","WL_N_m2"]]).all(axis=1)&(wt[["AR","WL_N_m2"]]>0).all(axis=1)
wing=wt[ok].set_index("name").sort_index();req(len(wing)==264 and wing.index.is_unique,"wing exact roster")
def zs(x):
    x=np.asarray(x,float);s=x.std(0);req(np.all(s>1e-12),"positive scale");return (x-x.mean(0))/s
bt={"mass":(mass.index.to_numpy(str),zs(np.log(mass.mass.to_numpy())[:,None]),np.array([x.split()[0] for x in mass.index])),
    "wing":(wing.index.to_numpy(str),zs(np.log(wing[["AR","WL_N_m2"]].to_numpy(float))),np.array([x.split()[0] for x in wing.index]))}
source={"fruit_rows":len(df),"matched_rows_with_source":len(Q),"matched_plants":int(Q.accepted_id.nunique()),
        "source_family_disagreement_rows":int((~Q.source_family_agrees).sum()),
        "fruit_trait_counts":{k:int(traits[k].notna().sum()) for k in traitcols+["HEIGHT"]},
        "fruit_resource_trait_counts":{k:int(traits.loc[traits.index.isin(set(L.loc[L.status=="matched","accepted_id"])),k].notna().sum()) for k in traitcols+["HEIGHT"]},
        "mass_source_bats":len(mass),"wing_source_bats":len(wing),
        "fruit_bats_mass_match":len(set(L.bat)&set(mass.index)),"fruit_bats_wing_match":len(set(L.bat)&set(wing.index))}
save(OUT/"source_summary.json",source)
print("B58N_SOURCE",json.dumps(source),flush=True)
DOM={"fruit":["FRDIAM"],"seed":["SDIAM"],"height":["HEIGHT"],"fruit_seed":["FRDIAM","SDIAM"],"joint":["FRDIAM","SDIAM","HEIGHT"]}
pt={}
for tag,cols in DOM.items():
    d=traits[cols].dropna();req(len(d)>1,"trait domain "+tag)
    pt[tag]=(d.index.to_numpy(str),zs(d.to_numpy(float)),np.array([family[p] for p in d.index]))
def groups(x):return [np.flatnonzero(x==g) for g in sorted(set(x))]
def perm_index(labels,active,seed,values):
    rng=np.random.default_rng(seed);pools=[active[j] for j in groups(labels[active])]
    pools=[j for j in pools if len(j)>1 and np.max(np.ptp(values[j],axis=0))>1e-12]
    arr=np.tile(np.arange(len(labels)),(N,1))
    for i in range(N):
        for p in pools:arr[i,p]=rng.permutation(p)
    return arr,{"movable":sum(map(len,pools)),"groups":len(pools),"distinct":len({sha(r.tobytes()) for r in arr})}
def net(domain,pred,cov,minimum):
    ids,z,fa=pt[domain];pi={p:i for i,p in enumerate(ids)}
    bats=None if pred is None else set(bt[pred][0])
    nets=[];audit=[]
    for (ref,site),a in L.groupby(["RefCode","SiteCode"],sort=True):
        d={}
        for b,q in a.groupby("bat",sort=True):
            good=q[(q.status=="matched")&q.accepted_id.isin(pi)]
            p=sorted(set(good.accepted_id));den=q.plant.nunique();cover=good.plant.nunique()/den
            ok=len(p)>=minimum and cover>=cov and (bats is None or b in bats)
            audit.append((ref,site,b,den,len(p),cover,ok))
            if ok:d[b]=p
        if len(d)<2:continue
        names=sorted(d);plants=sorted(set().union(*map(set,d.values())))
        K=np.array([[p in d[b] for p in plants] for b in names],float)
        J=np.array([pi[p] for p in plants]);w=K/K.sum(1)[:,None]
        C0=[];C1=[];pairs=[]
        for i in range(len(names)):
            for j in range(i+1,len(names)):
                v=w[i]-w[j];r=v.copy()
                for f in groups(fa[J]):r[f]-=r[f].mean()
                aa=np.zeros(len(ids));bb=aa.copy();aa[J]=v;bb[J]=r
                C0.append(aa);C1.append(bb);pairs.append((names[i],names[j]))
        nets.append({"ref":ref,"site":site,"bats":names,"lists":d,"J":J,"K":K,"C0":C0,"C1":C1,"pairs":pairs})
    return nets,audit
def pair_data(nets,pred):
    rows=[];c0=[];c1=[];X=[];B0=[]
    bn,bz,bg=bt[pred];bi={b:i for i,b in enumerate(bn)}
    for n in nets:
        for j,(a,b) in enumerate(n["pairs"]):
            rows.append((n["ref"],n["site"],a,b));c0.append(n["C0"][j]);c1.append(n["C1"][j]);B0.append((bi[a],bi[b]));X.append(bz[bi[a]]-bz[bi[b]])
    return rows,np.asarray(c0),np.asarray(c1),np.asarray(X),np.asarray(B0,dtype=int)
def weights(rows):
    d=defaultdict(lambda:defaultdict(list))
    for i,r in enumerate(rows):d[r[0]][r[1]].append(i)
    w=np.zeros(len(rows))
    for a in d.values():
        for p in a.values():w[p]=1/(len(d)*len(a)*len(p))
    if len(rows):close(w.sum(),1,"equal reference weights")
    return w
def eligible(rows):
    bs={b for r in rows for b in r[2:4]};nr=len({r[0] for r in rows})
    return {"refs":nr,"bats":len(bs),"genera":len({b.split()[0] for b in bs}),"rows":len(rows),
            "supported":nr>=10 and len(bs)>=10 and len(rows)>=20 and len({b.split()[0] for b in bs})>=5}
def portfolio(nets,mode,minimum):
    refs=defaultdict(lambda:defaultdict(set))
    for n in nets:
        for b,p in n["lists"].items():refs[n["ref"]][b].update(p)
    by=defaultdict(list)
    for ref,lists in refs.items():
        for b in lists:by[b].append(ref)
    anchors=[]
    for b,rr in sorted(by.items()):
        for r in sorted(rr):
            A=refs[r][b]
            for s in sorted(rr):
                if r==s:continue
                B=refs[s][b];alts=[]
                for other,C in sorted(refs[s].items()):
                    if other==b:continue
                    if mode=="genus" and other.split()[0]!=b.split()[0]:continue
                    aa,bb,cc=A,B,C
                    if mode in ["disjoint","genus"] and (aa&bb or aa&cc):continue
                    if mode=="remove_shared":
                        aa=A-(B|C);bb=B-A;cc=C-A
                    if min(map(len,[aa,bb,cc]))<minimum:continue
                    alts.append((other,sorted(aa),sorted(bb),sorted(cc)))
                if alts:anchors.append((b,r,s,alts))
    bs={a[0] for a in anchors};rr={r for a in anchors for r in a[1:3]}
    info={"anchors":len(anchors),"alternatives":sum(len(a[-1]) for a in anchors),"bats":len(bs),"refs":len(rr),"genera":len({b.split()[0] for b in bs})}
    info["supported"]=info["anchors"]>=20 and info["bats"]>=10 and info["refs"]>=10 and info["genera"]>=5
    return anchors,info
# Prepare exact support before score.
plan={"stage":"B58N support freeze","effect_scoring":False,"sources":source,"arms":{}}
prepared={}
for domain in DOM:
    for pred in ["mass","wing",None]:
        settings=[("primary",.5,3)]
        if domain=="fruit":settings += [("relaxed",.25,2),("strict75",.75,3)]
        for setting,cov,mn in settings:
            tag=domain+"_"+str(pred or "portfolio")+"_"+setting
            nets,audit=net(domain,pred,cov,mn)
            sig=[(n["ref"],n["site"],n["lists"]) for n in nets]
            inf={"networks":len(nets),"trait_plants":len(pt[domain][0]),"network_sha256":sha(json.dumps(sig,sort_keys=True).encode()),"min_known":mn,"coverage":cov}
            if pred:
                data=pair_data(nets,pred);inf["pair_support"]=eligible(data[0]);prepared[tag]=(domain,pred,nets,data)
            else:
                aa={}
                for md in ["disjoint","all","remove_shared","genus"]:
                    x,y=portfolio(nets,md,max(3,mn));aa[md]=(x,y)
                inf["portfolio_support"]={k:v[1] for k,v in aa.items()};prepared[tag]=(domain,pred,nets,aa)
            plan["arms"][tag]=inf
            pd.DataFrame(audit,columns=["ref","site","bat","original_names","known_ids","coverage","eligible"]).to_csv(OUT/(tag+"_eligibility.csv"),index=False)
            print("B58N_SUPPORT",tag,json.dumps(inf),flush=True)
if MODE=="prepare":
    save(OUT/"support_plan.json",plan);raise SystemExit(0)
req(MODE=="score","mode")
b=(ROOT/"support_plan.json").read_bytes();req(sha(b)==(ROOT/"support_plan.sha256").read_text().strip() and json.loads(b)==plan,"exact frozen support")
def rank(ob,draw,meta):
    v=np.asarray(draw,float);req(len(v)==N and np.isfinite(v).all(),"valid null draws")
    sd=float(v.std());return {"observed":float(ob),"null_mean":float(v.mean()),"null_ci95":np.quantile(v,[.025,.975]).tolist(),"p_upper":float((1+(v>=ob-1e-12).sum())/(N+1)) if sd>1e-12 else None,"null_sd":sd,**meta}
def gain(Y,P,w):
    return float(w@np.mean(Y*Y-(Y-P)**2,axis=1))
def fit(X,Y,w):
    return np.linalg.solve(X.T@(w[:,None]*X)+.05*np.eye(X.shape[1]),X.T@(w[:,None]*Y))
def pred_operator(X,rows,w):
    ref=np.array([r[0] for r in rows]);A=np.zeros((len(rows),len(rows)))
    for r in sorted(set(ref)):
        te=ref==r;tr=~te;ww=w[tr]/w[tr].sum();u=X[tr]
        A[np.ix_(te,tr)]=X[te]@np.linalg.solve(u.T@(ww[:,None]*u)+.05*np.eye(u.shape[1]),u.T*ww)
    return A
def null_bat(Xrow,perm,bz,Y,rows,w):
    # Common bat permutation across all references; bat genus groups fixed.
    # Shape [draw, pair, predictor]. For each reference fit batch ridge.
    X=bz[perm[:,Xrow[:,0]]]-bz[perm[:,Xrow[:,1]]]
    ref=np.array([r[0] for r in rows]);s=np.zeros(N)
    for r in sorted(set(ref)):
        te=ref==r;tr=~te;ww=w[tr]/w[tr].sum()
        a=X[:,tr,:];b=X[:,te,:]
        mat=np.einsum("nri,r,nrj->nij",a,ww,a)+.05*np.eye(a.shape[-1])[None]
        rhs=np.einsum("nri,r,rd->nid",a,ww,Y[tr]);coef=np.linalg.solve(mat,rhs)
        pr=np.einsum("nri,nid->nrd",b,coef)
        s+=np.einsum("r,nr->n",w[te],np.mean(Y[te][None]**2-(Y[te][None]-pr)**2,axis=2))
    return s
def score_matching(tag,domain,pred,nets,data):
    rows,C0,C1,X,B0=data;info=eligible(rows)
    if not info["supported"]:return {"status":"SUPPORT_STOP","support":info}
    ids,z,fa=pt[domain];bn,bz,bg=bt[pred];w=weights(rows);A=pred_operator(X,rows,w)
    Y0=C0@z;Y1=C1@z
    # Verify against direct matrix arithmetic on same site and plant labels.
    for n in nets:
        h=z[n["J"]].copy()
        for p in groups(fa[n["J"]]):h[p]-=h[p].mean(0)
        W=n["K"]/n["K"].sum(1)[:,None]
        lookup={b:i for i,b in enumerate(n["bats"])}
        for j,(a,b) in enumerate(n["pairs"]):
            close(np.array(n["C1"][j])@z,(W@h)[lookup[a]]-(W@h)[lookup[b]],"family centered contrast")
    o={}
    for name,Y in [("raw",Y0),("family_centered",Y1)]:
        pr=A@Y;baseline=float(w@np.mean(Y*Y,axis=1));mse=float(w@np.mean((Y-pr)**2,axis=1))
        coeff=fit(X,Y,w);unpen=np.linalg.lstsq(X*np.sqrt(w[:,None]),Y*np.sqrt(w[:,None]),rcond=None)[0]
        per=[{"ref":r[0],"site":r[1],"bat_a":r[2],"bat_b":r[3],"observed":v.tolist(),"prediction":p.tolist(),"weight":float(ww),"gain":float(np.mean(v*v-(v-p)**2))} for r,v,p,ww in zip(rows,Y,pr,w)]
        pd.DataFrame(per).to_csv(OUT/(tag+"_"+name+"_held.csv"),index=False)
        # Leave out target reference and both target species from training.
        pg=[];rs=[]
        arr=np.array(rows)
        for i,r in enumerate(rows):
            tr=(arr[:,0]!=r[0])&~np.isin(arr[:,2],[r[2],r[3]])&~np.isin(arr[:,3],[r[2],r[3]])
            train=[rows[j] for j in np.flatnonzero(tr)]
            if not eligible(train)["supported"]:continue
            ww=weights(train);q=X[i]@fit(X[tr],Y[tr],ww);pg.append(float(np.mean(Y[i]**2-(Y[i]-q)**2)));rs.append(r)
        pinfo=eligible(rs)
        o[name]={"coefficient":coeff.tolist(),"unpenalized_coefficient":unpen.tolist(),"baseline":baseline,"mse":mse,"gain":baseline-mse,
                 "positive_ref_count":sum(float(np.mean([v["gain"] for v in per if v["ref"]==r]))>0 for r in {x[0] for x in rows}),
                 "held_pair_exclusion":{"support":pinfo,"coverage":len(rs)/len(rows),"gain":float(weights(rs)@pg) if pinfo["supported"] else None}}
    # Shared label permutations; covariance/degree structure fixed, no row shuffle.
    active=np.unique(np.concatenate([n["J"] for n in nets]));perm,meta=perm_index(fa,active,[SEED,1],z)
    draws=[]
    for i in range(0,N,100):
        zz=z[perm[i:i+100]].transpose(1,0,2).reshape(len(z),-1)
        yy=(C1@zz).reshape(len(rows),-1,z.shape[1]);pr=(A@yy.reshape(len(rows),-1)).reshape(yy.shape)
        draws.extend(np.einsum("r,rb->b",w,np.mean(yy**2-(yy-pr)**2,axis=2)).tolist())
    act=np.unique(B0);bp,bmeta=perm_index(bg,act,[SEED,2],bz)
    bd=null_bat(B0,bp,bz,Y1,rows,w)
    ob=o["family_centered"]["gain"]
    o["plant_family_null"]=rank(ob,draws,meta);o["bat_genus_null"]=rank(ob,bd,bmeta)
    pd.DataFrame({"plant_family_gain":draws,"bat_genus_gain":bd}).to_csv(OUT/(tag+"_null.csv"),index=False)
    return {"status":"COMPUTED","support":info,**o}
def kernel(z):
    sq=np.sum((z[:,None,:]-z[None,:,:])**2,axis=2)
    return np.exp(-sq/(2*z.shape[1]))
def score_portfolio(tag,domain,aa):
    ids,z,fa=pt[domain];ix={p:i for i,p in enumerate(ids)};K=kernel(z);out={}
    for mode,(anchors,info) in aa.items():
        if not info["supported"]:out[mode]={"status":"SUPPORT_STOP",**info};continue
        counts=Counter(a[0] for a in anchors);Q=np.zeros_like(K);obs=[];active=set()
        for bat,r,s,alts in anchors:
            w=1/(len(counts)*counts[bat]*len(alts))
            for other,A,B,C in alts:
                ai=np.array([ix[p] for p in A]);bi=np.array([ix[p] for p in B]);ci=np.array([ix[p] for p in C])
                active.update(ai);active.update(bi);active.update(ci)
                v=np.zeros(len(z));u=v.copy()
                v[ai]+=1/len(ai);v[ci]-=1/len(ci)
                u[ai]+=1/len(ai);u[bi]-=1/len(bi)
                Q+=w*(np.outer(v,v)-np.outer(u,u))
                ds=float(u@K@u);dd=float(v@K@v);req(min(ds,dd)>=-1e-10,"MMD nonnegative")
                obs.append({"bat":bat,"ref_a":r,"ref_b":s,"comparison_bat":other,"A":"|".join(A),"B":"|".join(B),"C":"|".join(C),"weight":w,"same_mmd2":ds,"different_mmd2":dd,"difference":dd-ds})
        d=pd.DataFrame(obs);close(d.weight.sum(),1,"portfolio weights")
        val=float(np.sum(Q*K));close(val,d.weight@d.difference,"portfolio matrix replay")
        perm,meta=perm_index(fa,np.array(sorted(active),int),[SEED,3],z)
        draws=np.array([np.sum(Q*K[np.ix_(p,p)]) for p in perm])
        out[mode]={"status":"COMPUTED",**info,"same_mmd2":float(d.weight@d.same_mmd2),"different_mmd2":float(d.weight@d.different_mmd2),
                   "difference":val,"family_null":rank(val,draws,meta)}
        d.to_csv(OUT/(tag+"_"+mode+"_contrasts.csv"),index=False)
        pd.DataFrame({"difference":draws}).to_csv(OUT/(tag+"_"+mode+"_null.csv"),index=False)
    return out
result={"stage":"B58N exploratory","source":source,"support_plan_sha256":sha(b),"arms":{}}
for tag,(domain,pred,nets,data) in prepared.items():
    q=score_matching(tag,domain,pred,nets,data) if pred else score_portfolio(tag,domain,data)
    result["arms"][tag]=q
    save(OUT/"result.json",result)
    print("B58N_RESULT",tag,json.dumps(q,allow_nan=False),flush=True)
q=result["arms"]["fruit_mass_primary"];p=result["arms"]["fruit_portfolio_primary"]["disjoint"]
ps={"mass_plant_family":q.get("plant_family_null",{}).get("p_upper"),"mass_bat_genus":q.get("bat_genus_null",{}).get("p_upper"),
    "portfolio_disjoint_family":p.get("family_null",{}).get("p_upper")}
order=sorted((1. if v is None else v,k) for k,v in ps.items());adj={};prev=0.
for j,(v,k) in enumerate(order):
    prev=max(prev,min(1.,v*(len(order)-j)));adj[k]=None if ps[k] is None else prev
result["primary_tests"]={"raw":ps,"holm":adj,"mass_direction":q.get("family_centered",{}).get("coefficient"),
    "mass_gain":q.get("family_centered",{}).get("gain"),"portfolio_difference":p.get("difference")}
save(OUT/"result.json",result)
print("B58N_PRIMARY",json.dumps(result["primary_tests"]),flush=True)
