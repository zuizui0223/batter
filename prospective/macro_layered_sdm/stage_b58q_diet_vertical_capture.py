"""B58Q multi-country diet-to-capture bridge + Salto fecal matrix audit.
No latent feeding-height inference. No prior score rerun.
"""
import hashlib,io,json,math,re,sys,zipfile,itertools,collections
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import random_table
from scipy.special import xlogy
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
MODE=sys.argv[3];SEED=20261206;DRAWS=999
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def zload(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" pin")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");d={}
        for n in ns:
            h=[k for k in z.namelist() if k.endswith(n)];req(len(h)==1,n+" unique");d[n]=z.read(h[0])
        return d
def csvread(x,**kw):return pd.read_csv(io.BytesIO(x),**kw)
# Verified B49 source parsing only; stop before original model, all original exclusions unchanged.
p=Path(__file__).with_name("stage_b49_joint_capture_feasibility.py");raw=p.read_bytes()
req(blob(raw)=="a00cf586b464e479b64a5ddd8d4541c83c2f66bf","B49 parser")
s,sep,_=raw.decode().partition("\nhistorical=");req(sep,"loader boundary")
env={"__name__":"b58q_loader"};exec(compile(s,str(p),"exec"),env)
d=pd.DataFrame(env["raw"]);req(len(d)==418 and d.n.sum()==10627 and d.landscape.nunique()==16,"B49 exact roster")
COUNTRY={"Amana":"brazil","BDFFP":"brazil","Catuaba":"brazil","Pinkaiti":"brazil","RioDoce":"brazil",
"SaltoMorato":"brazil","Paranapiacaba":"brazil","Caparu":"colombia","Guacharacal":"colombia","Mocoa":"colombia",
"Dzibilchaltun":"mexico","Madre_Selva":"peru","Rio_Itaya":"peru","Paracou":"french guiana"}
req(set(d.landscape)-set(COUNTRY)=={"Makiling","Palanan"},"geography roster")
d=d[d.landscape.isin(COUNTRY)].copy();d["country"]=d.landscape.map(COUNTRY);d.species=d.species.map(norm)
HIST=set(map(norm,["sturnira_lilium","artibeus_jamaicensis","platyrrhinus_helleri","uroderma_bilobatum","tonatia_saurophila","artibeus_gnomus"]))
F=zload("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",["resource_source_ledger.csv","plant_name_resolution.csv","site_botanical_area.csv"])
N=zload("neobat.zip","9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",["NeoBat_Interactions_Records.csv","NeoBat_Interactions_Sites.csv"])
C=zload("combine.zip","95a23348f439c8dff9545427509653e19a1bc6092b0e4ff8b4830f51e7b86b91",["combine_reported.csv","combine_sources.csv"])
P=zload("b58p.zip","a5bff77e874827e55dc55bbc6aa9a55c7582aa5f8c5da45db7098703cc7ff26c",["plant_log_traits.csv","result.json"])
L=csvread(F["resource_source_ledger.csv"],dtype=str,keep_default_na=False)
S=csvread(N["NeoBat_Interactions_Sites.csv"],encoding="latin-1",dtype=str,keep_default_na=False)
N0=csvread(N["NeoBat_Interactions_Records.csv"],encoding="latin-1",dtype=str,keep_default_na=False)
A=csvread(F["site_botanical_area.csv"],dtype=str,keep_default_na=False)
W=csvread(F["plant_name_resolution.csv"],dtype=str,keep_default_na=False)
req(len(L)==1840 and len(S)==len(A)==200 and len(N0)==2571 and S.SiteCode.is_unique and A.SiteCode.is_unique,"interaction sources")
rawkey=["RefCode","SiteCode"]
refsite=pd.concat([N0[rawkey],S[rawkey]]).drop_duplicates().merge(S[["SiteCode","Country"]],on="SiteCode",validate="many_to_one").merge(A[["SiteCode","area_status"]],on="SiteCode",validate="many_to_one")
refsite["country"]=refsite.Country.map(norm).replace({"french guyana":"french guiana","brasil":"brazil","méxico":"mexico","perú":"peru","guyane française":"french guiana"})
vocab=sorted(set(refsite.country));print("B58Q_COUNTRIES",json.dumps(vocab),flush=True)
unsafe=set(refsite.loc[refsite.country.isin(["","na","unknown","n/a","-"])|refsite.area_status.ne("UNIQUE"),"RefCode"])
rc={r:set(g.country) for r,g in refsite.groupby("RefCode")}
req(set(L.RefCode)<=set(rc),"all original refs")
L=L[L.Interaction=="Frugivory"].copy();req(len(L)==1346,"fruit links")
W=W[W.status=="matched"].drop_duplicates("accepted_id").set_index("accepted_id")
req(len(W)==367,"accepted plant IDs")
families=sorted(set(W.family));fi={f:i for i,f in enumerate(families)}
family=W.family.to_dict()
traits=csvread(P["plant_log_traits.csv"],dtype={"accepted_id":str}).set_index("accepted_id")
req(set(traits.index)==set(W.index),"plant trait IDs")
for k in ["FRDIAM","HEIGHT"]:
    vv=traits[k].dropna();traits[k]=(traits[k]-vv.mean())/vv.std(ddof=0)
req(sha(C["combine_reported.csv"])=="14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","COMBINE reported")
req(sha(C["combine_sources.csv"])=="f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","COMBINE sources")
c=csvread(C["combine_reported.csv"],dtype=str,keep_default_na=False);b=csvread(C["combine_sources.csv"],dtype=str,keep_default_na=False)
keys=["order","iucn2020_binomial","phylacine_binomial"]
c=c[keys+["adult_mass_g"]].merge(b[keys+["adult_mass_g"]],on=keys,suffixes=("","_source"),validate="one_to_one")
c=c[c.order.str.casefold()=="chiroptera"].copy();c["name"]=c.iucn2020_binomial.map(norm);c["m"]=pd.to_numeric(c.adult_mass_g,errors="coerce")
g=c.adult_mass_g_source.str.strip().str.casefold()
ok=(c.name==c.phylacine_binomial.map(norm))&~c.name.duplicated(keep=False)&np.isfinite(c.m)&(c.m>0)&~g.isin(["","na","nan","unknown"])&~g.str.contains("imput|split from",regex=True)
mass=np.log(c[ok].set_index("name").m);req(len(mass)==1110,"B58N mass roster")
genus=sorted({s.split()[0] for s in set(d.species)|set(L.bat)});gi={g:i for i,g in enumerate(genus)}
def resources(country):
    if country not in vocab:return {},{"status":"SOURCE_COUNTRY_UNRESOLVED"}
    ban=unsafe|{r for r,c in rc.items() if country in c}
    a=L[~L.RefCode.isin(ban)].copy()
    req(all(country not in rc[r] for r in set(a.RefCode)),"held-country reference leakage")
    out={};ledger={}
    for s,q in a.groupby("bat"):
        z=q[q.status.eq("matched")&q.accepted_id.isin(W.index)]
        ids=sorted(set(z.accepted_id));cov=z.plant.nunique()/q.plant.nunique()
        if len(ids)<3 or z.RefCode.nunique()<2 or cov<.5 or s not in mass:continue
        v=np.zeros(len(families))
        for x in ids:v[fi[family[x]]]+=1/len(ids)
        v=np.sqrt(v);t=[];tgood=True;tc={}
        for k in ["FRDIAM","HEIGHT"]:
            h=traits.loc[ids,k].dropna();tc[k]={"n":len(h),"coverage":len(h)/len(ids)}
            tgood &= len(h)>=3 and len(h)/len(ids)>=.5
            t.append(float(h.mean()) if len(h) else None)
        out[s]={"mass":float(mass[s]),"size":math.log(len(ids)),"genus":s.split()[0],"diet":v,
                "traits":np.array(t,float),"trait_ok":bool(tgood)}
        ledger[s]={"plant_ids":ids,"coverage":cov,"refs":sorted(set(z.RefCode)),"traits":tc}
    return out,{"status":"PASS","excluded_refs":len(ban),"species":ledger}
def weights(rows):
    if not len(rows):return np.zeros(0)
    r=pd.DataFrame(rows);w=np.zeros(len(rows))
    for country,a in r.groupby("country"):
        for landscape,b in a.groupby("landscape"):
            for panel,c in b.groupby("panel"):w[c.index]=1/(r.country.nunique()*a.landscape.nunique()*b.panel.nunique()*len(c))
    req(abs(w.sum()-1)<1e-10,"weights");return w
def pairrows(a,R,trait=False,cut=5,old=False,equal=False):
    a=a[(a.n>=cut)&a.species.isin(R)].copy()
    if trait:a=a[a.species.map(lambda s:R[s]["trait_ok"])]
    if old:a=a[~a.species.isin(HIST)]
    if equal:a=a[np.abs(a.effort_ratio-1)<1e-8]
    rows=[];excluded=0
    for panel,q in a.groupby("panel"):
        q=q.sort_values("species");req(q.species.is_unique,"panel unique")
        for x,y in itertools.combinations(q.itertuples(),2):
            if x.high+y.high==0 or x.low+y.low==0:excluded+=1;continue
            rows.append({"country":x.country,"landscape":x.landscape,"panel":panel,"a":x.species,"b":y.species,
                        "a_low":int(x.low),"a_high":int(x.high),"b_low":int(y.low),"b_high":int(y.high),
                        "y":math.log((x.high+.5)/(x.low+.5))-math.log((y.high+.5)/(y.low+.5))})
    return rows,excluded
def support(rows):
    return {"rows":len(rows),"countries":len({r["country"] for r in rows}),"landscapes":len({r["landscape"] for r in rows}),
            "species":len({r[k] for r in rows for k in ["a","b"]}),"panels":len({r["panel"] for r in rows})}
def trainok(s):return s["landscapes"]>=4 and s["species"]>=10 and s["rows"]>=30
def testok(s):return s["landscapes"]>=1 and s["species"]>=3 and s["rows"]>=3
def data(rows,R,training,trait=False,perm=None):
    sp=sorted({r[k] for r in training for k in ["a","b"]})
    vals=np.array([[R[s]["mass"],R[s]["size"]]+(R[s]["traits"].tolist() if trait else []) for s in sp])
    sd=vals.std(0);sd=np.where(sd>1e-12,sd,1)
    def vec(s):
        q=R[s];v=np.array([q["mass"],q["size"]]+(q["traits"].tolist() if trait else []))/sd
        g=np.zeros(len(genus));g[gi[q["genus"]]]=1
        dt=R[perm.get(s,s)]["diet"] if perm else q["diet"]
        return {"mass":v[:1],"M0":np.r_[v[:2],g],"M1":np.r_[v[:2],g,dt],
                "diet":dt,"M0T":np.r_[v[:2],g,v[2:]],"M1T":np.r_[v[:2],g,dt,v[2:]]}
    arr={}
    for r in rows:
        a,b=vec(r["a"]),vec(r["b"])
        for k in a:arr.setdefault(k,[]).append(a[k]-b[k])
    return {k:np.array(v) for k,v in arr.items()}
def predict(train,test,R,trait=False,perm=None):
    x=data(train,R,train,trait,perm);z=data(test,R,train,trait,perm);y=np.array([r["y"] for r in train]);w=weights(train)
    out={}
    for k in ["mass","M0","M1","diet"]+(["M0T","M1T"] if trait else []):
        a=x[k];b=z[k]
        # Remove zero-only columns in training; unobserved test levels have zero coefficient.
        ix=np.any(np.abs(a)>1e-14,axis=0);a=a[:,ix];b=b[:,ix]
        beta=np.linalg.solve(a.T@(w[:,None]*a)+.05*np.eye(a.shape[1]),a.T@(w*y))
        out[k]=b@beta
    return out
def cond_ce(r,v):
    n1=r["a_low"]+r["a_high"];n2=r["b_low"]+r["b_high"];k=r["a_high"]+r["b_high"]
    lo=max(0,k-n2);hi=min(n1,k);req(hi>lo,"informative margins")
    l=float(lo);u=float(hi)
    for _ in range(70):
        x=(l+u)/2
        if x==l or x==u:break
        ell=math.log(max(x,1e-300))+math.log(max(n2-k+x,1e-300))-math.log(max(n1-x,1e-300))-math.log(max(k-x,1e-300))
        if ell<v:l=x
        else:u=x
    x=(l+u)/2;p=np.clip([x/n1,(k-x)/n2],1e-15,1-1e-15)
    a=np.array([r["a_high"],r["b_high"]]);n=np.array([n1,n2])
    return float(-np.sum(xlogy(a,p)+xlogy(n-a,1-p))/n.sum())
def metric(rows,p):
    y=np.array([r["y"] for r in rows]);w=weights(rows)
    return {"mse":float(w@((y-p)**2)),"sign":float(w@((np.sign(y)==np.sign(p))&(y!=0))),"ce":float(w@np.array([cond_ce(r,v) for r,v in zip(rows,p)]))}
def evaluate(train,test,R,trait=False,null=False):
    pp=predict(train,test,R,trait)
    m={k:metric(test,v) for k,v in pp.items()};m["M0_minus_M1"]=m["M0"]["mse"]-m["M1"]["mse"]
    m["CE_gain"]=m["M0"]["ce"]-m["M1"]["ce"]
    if trait:m["M1_minus_M1T"]=m["M1"]["mse"]-m["M1T"]["mse"]
    detail=pd.DataFrame(test)
    for k,v in pp.items():detail[k+"_prediction"]=v
    draws=None
    if null:
        rng=np.random.default_rng([SEED,sorted(set(COUNTRY.values())).index(test[0]["country"])])
        species=sorted({r[k] for r in train+test for k in ["a","b"]})
        groups=collections.defaultdict(list)
        for s in species:groups[R[s]["genus"]].append(s)
        pools=[p for p in groups.values() if len(p)>1 and np.max(np.ptp(np.array([R[s]["diet"] for s in p]),axis=0))>1e-12]
        v=[];seen=set();y=np.array([r["y"] for r in test]);w=weights(test)
        for _ in range(DRAWS):
            perm={}
            for p in pools:perm.update(zip(p,rng.permutation(p).tolist()))
            seen.add(tuple(sorted(perm.items())))
            pred=predict(train,test,R,trait,perm)["M1"];v.append(m["M0"]["mse"]-float(w@((y-pred)**2)))
        draws=np.array(v);m["null"]={"movable_species":sum(map(len,pools)),"groups":len(pools),"distinct":len(seen),"mean":float(draws.mean()),"p_upper":float((1+(draws>=m["M0_minus_M1"]-1e-12).sum())/(DRAWS+1)) if draws.std()>1e-12 else None}
    return m,detail,draws
# Source-only Salto matrices. Keep exact observed literal labels and counts.
pins={"Matriz_sub-bosque.txt":"a2c51fce68cac27f920f5cace74395521db1f6af","Matriz_sub-dossel.txt":"9a3fe231f611914a88bb09eb6ecb6d97d294aac2b","Matriz_dossel.txt":"47676a5696d5d00b869b95aa8a4c0055297410d7","Matriz_tres_estratos.txt":"bba476c853eca0602b6321055ec3ce53e2aed60b"}
def tab(f):
    b=(ROOT/f).read_bytes();req(blob(b)==pins[f],f+" pin")
    a=pd.read_csv(io.BytesIO(b),sep="\t",index_col=0)
    a.index=a.index.map(norm);a.columns=a.columns.map(norm)
    req(a.index.is_unique and a.columns.is_unique and np.isfinite(a).all().all() and (a>=0).all().all() and np.equal(a,np.floor(a)).all().all(),"integer matrix "+f)
    return a
tables=[tab(f) for f in pins];labels=sorted(set().union(*(set(t.index) for t in tables)));bats=sorted(set().union(*(set(t.columns) for t in tables)))
Z=np.stack([t.reindex(index=labels,columns=bats,fill_value=0).to_numpy(int) for t in tables[:3]])
pool=tables[-1].reindex(index=labels,columns=bats,fill_value=0).to_numpy(int)
mismatch=np.argwhere(Z.sum(0)!=pool);badplant=sorted({labels[i] for i,j in mismatch})
audit={"stratum_counts":Z.sum((1,2)).tolist(),"pooled_count":int(pool.sum()),"bats":len(bats),"plant_labels":len(labels),
       "mismatches":[{"plant":labels[i],"bat":bats[j],"sum_layers":int(Z[:,i,j].sum()),"pooled":int(pool[i,j])} for i,j in mismatch],"disputed_plant_labels":badplant}
def fecal_groups(strict=False,gen=False):
    keep=[i for i,n in enumerate(labels) if not strict or n not in badplant]
    M=Z[:,keep,:].copy();pl=[labels[i] for i in keep]
    if gen:
        # Only explicit genus + epithet/morphospecies names; unknown Sp labels remain distinct.
        cats=[s.split()[0] if len(s.split())>1 else s for s in pl];names=sorted(set(cats))
        M=np.stack([M[:,[i for i,v in enumerate(cats) if v==g],:].sum(1) for g in names],axis=1)
    a=[]
    for j,b in enumerate(bats):
        t=M[:,:,j];t=t[t.sum(1)>0];t=t[:,t.sum(0)>0]
        if t.sum()>=5 and min(t.shape)>=2:a.append((b,t))
    return a
def mi(t):
    p=t/t.sum(axis=(-2,-1),keepdims=True);u=p.sum(-1,keepdims=True);v=p.sum(-2,keepdims=True)
    return np.sum(xlogy(p,p/np.maximum(u*v,1e-300)),axis=(-2,-1))
def fecal_score(a,seed):
    if not a:return {"status":"SUPPORT_STOP"}
    rng=np.random.default_rng(seed);obs=[];draw=[];nn=[];detail=[]
    for b,t in a:
        n=int(t.sum());r=t.sum(1);c=t.sum(0)
        z=random_table.rvs(r,c,size=1999,random_state=rng)
        req(np.all(z.sum(-1)==r) and np.all(z.sum(-2)==c),"fecal fixed margins")
        v=float(mi(t));q=mi(z);obs.append(v);draw.append(q);nn.append(n)
        detail.append({"bat":b,"count":n,"mi":v,"null_mean":float(q.mean()),"p_upper":float((1+(q>=v-1e-12).sum())/2000)})
    ans={"status":"COUNT_EXCHANGEABILITY_DIAGNOSTIC","eligible_bats":len(a),"counts":sum(nn),"species":detail}
    for name,w in [("equal_bat",np.ones(len(a))/len(a)),("count_weighted",np.array(nn)/sum(nn))]:
        v=float(w@obs);q=w@np.stack(draw);ans[name]={"mi":v,"null_mean":float(q.mean()),"ci95":np.quantile(q,[.025,.975]).tolist(),"p_upper":float((1+(q>=v-1e-12).sum())/2000)}
    return ans
ARMS=[("primary",5,False,False,False),("min10",10,False,False,False),("min20",20,False,False,False),("historical_excluded",5,True,False,False),("equal_effort",5,False,True,False),("trait_complete",5,False,False,True)]
plan={"stage":"B58Q support freeze","effect_scoring":False,"raw_neotropical":{"rows":len(d),"landscapes":d.landscape.nunique(),"counts":int(d.n.sum())},"countries":vocab,"unsafe_refs":len(unsafe),"fecal_audit":audit,"arms":{}}
prepared={}
for tag,cut,old,equal,trait in ARMS:
    plan["arms"][tag]={}
    for country in sorted(set(COUNTRY.values())):
        R,receipt=resources(country);tr,ex1=pairrows(d[d.country!=country],R,trait,cut,old,equal);te,ex2=pairrows(d[d.country==country],R,trait,cut,old,equal)
        info={"train":support(tr),"test":support(te),"supported":trainok(support(tr)) and testok(support(te)),
              "zero_margin_train":ex1,"zero_margin_test":ex2,"external_species":len(R),"source_status":receipt["status"]}
        sig={"train":tr,"test":te,"receipt":receipt};info["identity_sha256"]=sha(json.dumps(sig,sort_keys=True,separators=(",",":")).encode())
        plan["arms"][tag][country]=info;prepared[tag,country]=(tr,te,R,trait)
        if tag=="primary":save(OUT/("resource_"+country.replace(" ","_")+".json"),receipt)
        print("B58Q_SUPPORT",tag,country,json.dumps(info),flush=True)
for tag,strict,gen in [("literal",False,False),("pooled_consistent",True,False),("genus_labels",False,True)]:
    a=fecal_groups(strict,gen);plan.setdefault("fecal_support",{})[tag]=[{"bat":b,"n":int(t.sum()),"shape":list(t.shape)} for b,t in a]
save(OUT/"fecal_source_audit.json",audit)
print("B58Q_FECAL_AUDIT",json.dumps(audit),flush=True)
if MODE=="prepare":save(OUT/"support_plan.json",plan);raise SystemExit(0)
req(MODE=="score","mode")
b=(ROOT/"support_plan.json").read_bytes();req(sha(b)==(ROOT/"support_plan.sha256").read_text().strip() and json.loads(b)==plan,"frozen plan")
out={"stage":"B58Q exploratory","support_plan_sha256":sha(b),"original_H1_H2_supported":False,"arms":{},"fecal_audit":audit}
for tag,cut,old,equal,trait in ARMS:
    result={};allte=[];dr=[]
    for country,info in plan["arms"][tag].items():
        tr,te,R,t=prepared[tag,country]
        if not info["supported"]:result[country]={"status":"SUPPORT_STOP",**info};continue
        m,detail,draw=evaluate(tr,te,R,trait,tag=="primary")
        result[country]={"status":"COMPUTED",**info,**m};allte+=te
        detail.to_csv(OUT/(tag+"_"+country.replace(" ","_")+"_held.csv"),index=False)
        if draw is not None:dr.append(draw)
    s=support(allte);valid=[r for r in result.values() if r["status"]=="COMPUTED"];broad=s["countries"]>=3 and s["landscapes"]>=8 and s["species"]>=10 and s["rows"]>=30
    ans={"status":"BROAD_SUPPORT_PASS" if broad else "BROAD_SUPPORT_STOP","held_support":s,"folds":result}
    if valid:
        ans.update(mean_gain=float(np.mean([v["M0_minus_M1"] for v in valid])),positive_countries=sum(v["M0_minus_M1"]>0 for v in valid),
                   M0=float(np.mean([v["M0"]["mse"] for v in valid])),M1=float(np.mean([v["M1"]["mse"] for v in valid])),
                   CE_gain=float(np.mean([v["CE_gain"] for v in valid])))
        if dr:
            v=np.mean(dr,axis=0);ans["genus_null"]={"mean":float(v.mean()),"p_upper":float((1+(v>=ans["mean_gain"]-1e-12).sum())/(DRAWS+1)) if v.std()>1e-12 else None,"draws":DRAWS}
            pd.DataFrame({"gain":v}).to_csv(OUT/"primary_genus_null.csv",index=False)
    out["arms"][tag]=ans
    print("B58Q_ARM",tag,json.dumps(ans,allow_nan=False),flush=True)
out["fecal"]={}
for k,strict,gen in [("literal",False,False),("pooled_consistent",True,False),("genus_labels",False,True)]:
    out["fecal"][k]=fecal_score(fecal_groups(strict,gen),[SEED,int(strict),int(gen)])
    print("B58Q_FECAL",k,json.dumps(out["fecal"][k]),flush=True)
# A different observation endpoint, same original Salto campaign, entirely Brazil-held training.
tr,te,R,_=prepared["primary","brazil"]
f=pd.DataFrame({"species":bats,"low":Z[0].sum(0),"high":Z[1:].sum((0,1))})
f["n"]=f.low+f.high;f["country"]="brazil";f["landscape"]="SaltoMorato_fecal";f["panel"]="SaltoMorato_fecal|pooled";f["effort_ratio"]=1.
target,ex=pairrows(f,R,cut=5)
out["fecal_external"]={"train":support(tr),"test":support(target),"status":"SUPPORT_STOP"}
if trainok(support(tr)) and testok(support(target)):
    m,dd,_=evaluate(tr,target,R);out["fecal_external"].update(status="COMPUTED",**m)
    dd.to_csv(OUT/"fecal_external_predictions.csv",index=False)
print("B58Q_FECAL_EXTERNAL",json.dumps(out["fecal_external"]),flush=True)
save(OUT/"result.json",out)
