"""B59I: exact prey species matching and conditional prey-trait transfer.
Taxon trait potential only; consumed stage, size, biomass and flight height unobserved.
"""
import io,json,sys,hashlib,zipfile,re,collections
from pathlib import Path
import numpy as np
import pandas as pd
import requests
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)))
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def recover(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" SHA256")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");d={}
        for n in ns:
            a=[k for k in z.namelist() if k.endswith(n)];req(len(a)==1,n+" unique");d[n]=z.read(a[0])
    return d
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def key(s):return norm(s).replace(" ","_")
def exact(s):return bool(re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+",str(s).strip()))
def path(s):return [x.strip() for x in str(s).split("|")]
def ratio(a,b):return float(a/b) if b>0 else None
H=recover("b59h.zip","3d1d47943852a3c53e46ebf03174a25b004f0fadb75e2a72932dba659a03f4c5",["NW_Europe_arthropod_dwca.zip","receipt.json"])
E=recover("b59e.zip","b4609c2fbaf40670a6f6ba1cf3623554c9454914077fc59a9bd685ce63b0a394",["Alberdi2020_source_data.zip"])
F=recover("b59f.zip","9d6e43cd65708d6b2af5711c6b9c905880283328f86e485f1f7ec56173decffe",["batbase_source_eligibility.csv.gz","epp_individual_equal_order_profiles.csv","zeale_individual_equal_order_profiles.csv","result.json"])
B=recover("batbase.zip","f46b8fcfd3ee70adb1dd44a8eaf72ccb3b67f5100cb00e9085b3574d553d25cf",["batbase_query.csv"])
Y=recover("b58y.zip","8ad581051d914d8bee4a9705fd42013c59fae1b74fc3f64c63b7b561608cd196",["matched_source_catalogue.csv"])
req(sha(H["NW_Europe_arthropod_dwca.zip"])=="ffc505f8f642925a3323ce28228178d36a1e9d4aab24b55298d674a1d9f8873d","NW archive")
req(sha(E["Alberdi2020_source_data.zip"])=="d188f933eecdef688d47c1631dfe20d245c4066e2d739f4a957cc65301a1f675","Alberdi archive")
with zipfile.ZipFile(io.BytesIO(H["NW_Europe_arthropod_dwca.zip"])) as z:
    req(z.testzip() is None,"NW CRC")
    t=csv(z.read("taxon.txt"),sep="\t",dtype=str,keep_default_na=False)
    m=csv(z.read("measurementorfacts.txt"),sep="\t",dtype=str,keep_default_na=False)
    desc=csv(z.read("description.txt"),sep="\t",dtype=str,keep_default_na=False)
    req(len(t)==4874 and t.id.is_unique and len(m)==30603 and len(desc)==66606,"source census")
    req(m.id.isin(t.id).all() and desc.id.isin(t.id).all(),"extension keys")
    (OUT/"NW_meta.xml").write_bytes(z.read("meta.xml"))
# In source scientificName, first two tokens are valid canonical species followed by authority;
# only source rank species, no ambiguous name or conflicting species IDs.
a=t[t["class"].eq("Insecta")&t.taxonRank.str.casefold().eq("species")&t.phylum.eq("Arthropoda")].copy()
a["binomial"]=a.scientificName.str.extract(r"^([A-Z][a-z-]+ [a-z][a-z-]+)(?:\s|$)",expand=False).fillna("").map(norm)
a=a[a.binomial.ne("")&~a.binomial.duplicated(keep=False)&a.order.ne("")&a.family.ne("")].copy()
a=a.set_index("id")
for tag,typ,unit in [("size","Body_size","mm"),("dispersal","Dispersal_ability","ratio within order")]:
    d=m[m.measurementType.eq(typ)&m.id.isin(a.index)]
    req(set(d.measurementUnit)=={unit},"source unit "+tag)
    v={}
    for k,q in d.groupby("id"):
        x=pd.to_numeric(q.measurementValue,errors="coerce").to_numpy(float)
        if len(x) and np.isfinite(x).all() and len(set(x))==1 and (x[0]>0 if tag=="size" else x[0]>=0):v[k]=float(x[0])
    a[tag]=pd.Series(v,dtype=float)
a["log_size"]=np.log(a["size"]);a["size_centered"]=a.log_size-a.groupby("order").log_size.transform("mean")
# Relative rank within source order, not a cross-order dispersal distance.
a["disp_rank"]=a.groupby("order").dispersal.transform(lambda x:(x.rank(method="average")-.5)/x.notna().sum()-.5 if x.notna().any() else x)
a=a.set_index("binomial");req(a.index.is_unique,"unique trait taxa")
source={"raw_taxa":len(t),"eligible_insect_species":len(a),"size_known":int(a.log_size.notna().sum()),"dispersal_known":int(a.disp_rank.notna().sum()),
        "joint_known":int(a[["log_size","disp_rank"]].notna().all(1).sum()),"by_order":a.groupby("order")[["log_size","disp_rank"]].count().to_dict("index"),
        "size_range_mm":[float(a["size"].min()),float(a["size"].max())],"dispersal_raw_range":[float(a.dispersal.min()),float(a.dispersal.max())],
        "source_measurement_types":m.measurementType.value_counts().to_dict(),"source_description_types":desc.type.value_counts().to_dict()}
emit("B59I_TRAIT_SOURCE",source)
# Aquatic source collection metadata and actual tabular data; no aquatic-negative imputation.
aq={"status":"SOURCE_STOP"}
try:
    def get(url,cap=5000000):
        with requests.get(url,stream=True,timeout=(10,30)) as r:
            r.raise_for_status();b=bytearray()
            for q in r.iter_content(65536):
                b.extend(q)
                if len(b)>cap:raise ValueError("byte cap")
            return bytes(b)
    collection=json.loads(get("https://api.figshare.com/v2/collections/5000633/articles?page_size=100"))
    req(isinstance(collection,list),"collection metadata")
    (OUT/"DISPERSE_collection.json").write_text(json.dumps(collection,indent=2))
    found=[]
    for x in collection:
        detail=json.loads(get("https://api.figshare.com/v2/articles/"+str(x["id"])))
        for f in detail.get("files",[]):
            if f["id"]==24964340:found.append((detail,f))
    req(len(found)==1,"official collection file24964340")
    detail,f=found[0];raw=get(f.get("downloadUrl") or f.get("download_url") or "https://figshare.com/ndownloader/files/24964340")
    req(len(raw)==f["size"] and hashlib.md5(raw).hexdigest()==(f.get("computed_md5") or f.get("supplied_md5")),"official DISPERSE checksum")
    (OUT/"DISPERSE_original.csv").write_bytes(raw);save(OUT/"DISPERSE_article_metadata.json",detail)
    d=csv(raw,dtype=str,keep_default_na=False)
    aq={"status":"SOURCE_RECOVERED_SCHEMA_REVIEW","doi":detail.get("doi"),"file":f["name"],"sha256":sha(raw),"rows":len(d),"columns":list(d),"first_rows":d.head(4).to_dict("records")}
except Exception as e:aq={"status":"SOURCE_STOP","reason":type(e).__name__+": "+str(e)[:220]}
save(OUT/"aquatic_source_receipt.json",aq);emit("B59I_AQUATIC_SOURCE",aq)
# Exact previous prey eligibility and original life-stage join.
old=csv(B["batbase_query.csv"],dtype=str,keep_default_na=False).set_index("study_title")
d=csv(F["batbase_source_eligibility.csv.gz"],compression="gzip",dtype=str,keep_default_na=False)
req(len(d)==5579 and d.study_title.is_unique and set(d.study_title)==set(old.index),"original IDs")
o=old.loc[d.study_title]
for k in ["source_taxon_name","target_taxon_name","target_taxon_path","interaction_type","latitude","longitude"]:
    req(np.array_equal(o[k],d[k]),"exact prey row "+k)
d["prey_stage"]=o.target_specimen_life_stage.to_numpy()
p=d[d.primary_order_record=="True"].copy();req(len(p)==3229,"prior primary records")
st={"all_records":d.prey_stage.value_counts().to_dict(),"primary":p.prey_stage.value_counts().to_dict(),
    "primary_nonblank":int(p.prey_stage.str.strip().ne("").sum()),"DNA_consumed_stage":"NOT_RECORDED"}
emit("B59I_STAGE",st)
# Taxonomic order and family must agree with source species. Unknown labels count in denominator.
def match(name,order,family):
    nm=norm(name)
    if nm not in a.index:return ""
    r=a.loc[nm]
    return nm if r.order==order and r.family==family else ""
orders="Archaeognatha Zygentoma Ephemeroptera Odonata Plecoptera Dermaptera Orthoptera Phasmatodea Embioptera Zoraptera Grylloblattodea Mantophasmatodea Mantodea Blattodea Psocodea Thysanoptera Hemiptera Neuroptera Megaloptera Raphidioptera Coleoptera Strepsiptera Diptera Mecoptera Siphonaptera Trichoptera Lepidoptera Hymenoptera".split()
oi={x.casefold():x for x in orders};oi.update({"isoptera":"Blattodea","psocoptera":"Psocodea","phthiraptera":"Psocodea","homoptera":"Hemiptera"})
# Exact named species records grouped only when consistent order/family in this primer;
# unresolved labels retained as separate OTU detection units.
with zipfile.ZipFile(io.BytesIO(E["Alberdi2020_source_data.zip"])) as z:
    req(z.testzip() is None,"DNA source CRC")
    def member(n):
        h=[v for v in z.namelist() if Path(v).name==n and not v.startswith("__MACOSX")];req(len(h)==1,n);return z.read(h[0])
    meta=csv(member("sample.info.csv"),dtype=str,keep_default_na=False).set_index("Sample")
    req(len(meta)==376 and meta.index.is_unique,"original metadata")
    meta["bat"]=meta.Species.map(key);bad=set(meta.groupby("Site").Region.nunique().loc[lambda x:x>1].index)
    req(bad=={"Montemor"},"same inconsistent site quarantine")
    DNA={};source_rows=[];taxonledger=[]
    for primer,expected in [("epp",257),("zeale",325)]:
        raw=member(primer+".taxonomy.TSS.tsv");h=raw.splitlines()[0].decode("utf-8-sig").split("\t")
        if h[0]=="" or h[0].lower() in ["otu","id"]:h=h[1:]
        req(h[-7:]==["Identity","Phylum","Class","Order","Family","Genus","Species"] and len(h)==len(set(h)),"OTU header")
        samples=h[:-7];req(set(samples)<=set(meta.index),"sample keys")
        t0=csv(raw,sep="\t",header=None,skiprows=1,names=["OTU"]+h,dtype=str,keep_default_na=False)
        req(t0.OTU.is_unique,"unique OTUs")
        V=t0[samples].apply(pd.to_numeric,errors="coerce").to_numpy(float);req(np.isfinite(V).all() and (V>=0).all(),"finite TSS")
        t0["order"]=t0.Order.map(lambda s:oi.get(norm(s),""))
        ok=t0.Phylum.str.casefold().eq("arthropoda")&t0.Class.str.casefold().eq("insecta")&t0.order.ne("")&~t0.order.eq("Siphonaptera")&~t0.Order.str.casefold().eq("phthiraptera")&~t0.Family.str.casefold().isin(["streblidae","nycteribiidae"])
        V=V[ok.to_numpy()];t0=t0[ok].reset_index(drop=True)
        t0["exact"]=t0.Species.map(exact)
        t0["binomial"]=t0.Species.map(norm)
        conflicts={n for n,q in t0[t0.exact].groupby("binomial") if len(q[["order","Family"]].drop_duplicates())!=1}
        t0.loc[t0.binomial.isin(conflicts),"exact"]=False
        t0["label"]=[n if x else "OTU:"+ot for n,x,ot in zip(t0.binomial,t0.exact,t0.OTU)]
        t0["matched"]=[match(n,o,f) if x else "" for n,o,f,x in zip(t0.binomial,t0.order,t0.Family,t0.exact)]
        labels=[]
        for lab,q in t0.groupby("label"):
            req(len(q[["order","matched"]].drop_duplicates())==1,"label taxonomy")
            labels.append({"label":lab,"order":q.order.iloc[0],"family":q.Family.iloc[0],"matched":q.matched.iloc[0],"genus":q.Genus.iloc[0],"exact":bool(q.exact.iloc[0]),"indices":q.index.to_numpy(int)})
        oldp=csv(F[primer+"_individual_equal_order_profiles.csv"]).set_index("sample")
        dd={}
        for j,s in enumerate(samples):
            if meta.loc[s,"Site"] in bad:continue
            active=[r for r in labels if (V[r["indices"],j]>0).any()]
            if not active:continue
            # Reconstruct old detected-order profile precisely.
            present={r["order"] for r in active}
            req(s in oldp.index,"B59F valid sample")
            for k in orders:req(abs(float(oldp.loc[s,k])-(1/len(present) if k in present else 0))<1e-10,"B59F order replay")
            dd[s]=active
        req(len(dd)==expected and set(dd)==set(oldp.index),"exact B59F valid samples")
        DNA[primer]=dd
        for r in labels:
            taxonledger.append({"source":primer,**{k:v for k,v in r.items() if k!="indices"}})
        all_labels=[r for r in labels if any(r["label"]==u["label"] for v in dd.values() for u in v)]
        source_rows.append({"source":primer,"samples":len(dd),"detected_labels":len(all_labels),"named_species":sum(r["exact"] for r in all_labels),
                            "size_known_species":sum(bool(r["matched"] and np.isfinite(a.loc[r["matched"],"log_size"])) for r in all_labels),
                            "dispersal_known_species":sum(bool(r["matched"] and np.isfinite(a.loc[r["matched"],"disp_rank"])) for r in all_labels),
                            "conflicting_species":len(conflicts),"detected_by_order":dict(collections.Counter(r["order"] for r in all_labels))})
common=sorted(set(DNA["epp"])&set(DNA["zeale"]));req(len(common)==246,"common primer roster")
pd.DataFrame(taxonledger).to_csv(OUT/"DNA_prey_taxon_ledger.csv",index=False)
# Europe-only source citations, all coordinates resolved to the same fixed window.
la=pd.to_numeric(d.latitude,errors="coerce");lo=pd.to_numeric(d.longitude,errors="coerce")
d["europe"]=np.isfinite(la)&np.isfinite(lo)&(lo>=-12)&(lo<40)&(la>=35)&(la<72)
safe={r for r,q in d.groupby("ref") if r and q.europe.all()}
p=p[p.ref.isin(safe)].copy()
L=[]
for (bat,ref),q in p.groupby(["bat","ref"]):
    rr=[]
    for label,g in q.groupby("target_taxon_name"):
        nm=norm(label);o0=set(g.order);req(len(o0)==1,"unique target order in publication")
        oo=next(iter(o0));ff=set();sp=True
        for z in g.itertuples():
            nm0=path(z.target_taxon_path);rk=path(z.target_taxon_path_ranks)
            if len(nm0)!=len(rk):sp=False;continue
            ff.update(v for v,k in zip(nm0,rk) if k.casefold()=="family")
            sp&=any(k.casefold()=="species" and norm(v)==nm for v,k in zip(nm0,rk))
        mt=match(nm,oo,next(iter(ff))) if sp and len(ff)==1 and exact(label) else ""
        rr.append({"label":label,"order":oo,"matched":mt,"exact":bool(sp and exact(label))})
    L.append({"bat":bat,"unit":ref,"region":ref,"prey":rr})
source_rows.append({"source":"literature_Europe","species_publication_rows":len(L),"species":len({x["bat"] for x in L}),"citations":len({x["unit"] for x in L}),"eligible_raw_records":len(p),
                    "matched_size_labels":len({u["matched"] for r in L for u in r["prey"] if u["matched"] and np.isfinite(a.loc[u["matched"],"log_size"])}),
                    "matched_dispersal_labels":len({u["matched"] for r in L for u in r["prey"] if u["matched"] and np.isfinite(a.loc[u["matched"],"disp_rank"])})})
emit("B59I_MATCH_SOURCE",source_rows)
# Trait profiles conditional on matched labels, retaining the denominator and source range envelope.
DOM={"size":["log_size","size_centered"],"dispersal":["disp_rank"]}
def summary(prey,dom,order="all"):
    d0=[r for r in prey if order=="all" or r["order"]==order]
    n=len(d0);cols=DOM[dom];vals=[]
    for r in d0:
        if r["matched"]:
            v=a.loc[r["matched"],cols].to_numpy(float)
            if np.isfinite(v).all():vals.append(v)
    k=len(vals);v=np.array(vals).reshape(-1,len(cols));avg=v.mean(0).tolist() if k else None
    # Hypothetical missing taxa bounded by full measured source range, not an empirical CI.
    source0=a if order=="all" else a[a.order==order]
    source0=source0[cols].dropna()
    bounds=None
    if n and len(source0):
        lo=(v.sum(0)+(n-k)*source0.min().to_numpy(float))/n;hi=(v.sum(0)+(n-k)*source0.max().to_numpy(float))/n
        bounds=[lo.tolist(),hi.tolist()]
    return {"n_detected":n,"n_known":k,"coverage":k/n if n else 0.,"value":avg,"source_range_bounds":bounds}
ORDER_ARMS=["all","Orthoptera","Coleoptera","Diptera","Lepidoptera"]
profiles=[];A={}
for dom in DOM:
    for o0 in ORDER_ARMS:
        for min_n,cov,min_site,label in [(3,.5,3,"primary"),(2,.25,2,"relaxed")] if o0=="all" else [(2,.5,2,"within_order")]:
            tag=dom+"_"+o0+"_"+label
            sample=[]
            for s in common:
                se=summary(DNA["epp"][s],dom,o0);sz=summary(DNA["zeale"][s],dom,o0)
                ok=all(x["n_known"]>=min_n and x["coverage"]>=cov for x in [se,sz])
                bat=meta.loc[s,"bat"];site=meta.loc[s,"Site"];rg=meta.loc[s,"Region"]
                profiles.append({"arm":tag,"sample":s,"bat":bat,"site":site,"region":rg,"eligible":ok,
                                 "epp_n":se["n_detected"],"epp_known":se["n_known"],"zeale_n":sz["n_detected"],"zeale_known":sz["n_known"],
                                 "epp_value":se["value"],"zeale_value":sz["value"],"epp_bounds":se["source_range_bounds"],"zeale_bounds":sz["source_range_bounds"]})
                if ok:sample.append({"bat":bat,"unit":site,"region":rg,"v":(np.array(se["value"])+np.array(sz["value"]))/2,
                                     "coverage":(se["coverage"]+sz["coverage"])/2})
            by=collections.defaultdict(list)
            for r in sample:by[r["bat"],r["unit"],r["region"]].append(r)
            rows=[{"bat":bat,"unit":site,"region":rg,"v":np.mean([r["v"] for r in q],axis=0),"n":len(q),"coverage":float(np.mean([r["coverage"] for r in q]))} for (bat,site,rg),q in by.items() if len(q)>=min_site]
            ll=[]
            for r in L:
                x=summary(r["prey"],dom,o0)
                if x["n_known"]>=min_n and x["coverage"]>=cov:ll.append({"bat":r["bat"],"unit":r["unit"],"region":r["unit"],"v":np.array(x["value"]),"coverage":x["coverage"],"n":x["n_known"]})
            A[tag]={"DNA":rows,"literature":ll,"DNA_samples_eligible":len(sample)}
pd.DataFrame(profiles).to_csv(OUT/"DNA_sample_trait_eligibility.csv.gz",index=False,compression={"method":"gzip","mtime":0})
def support(rows):
    return {"rows":len(rows),"species":len({r["bat"] for r in rows}),"genera":len({r["bat"].split("_")[0] for r in rows}),
            "units":len({r["unit"] for r in rows}),"regions":len({r["region"] for r in rows})}
def foldplan(rows,held,source):
    folds=[]
    for h in sorted({r[held] for r in rows}):
        tr=[r for r in rows if r[held]!=h];te=[r for r in rows if r[held]==h]
        req(not set(r["unit"] for r in tr)&set(r["unit"] for r in te),"whole unit holdout")
        by=collections.defaultdict(list)
        for r in tr:by[r["bat"]].append(r)
        by={s:q for s,q in by.items() if len({r["unit"] for r in q})>=2}
        for row in te:
            s=row["bat"];g=s.split("_")[0]
            oth=[t for t in by if t!=s and t.split("_")[0]==g]
            if s in by and oth:folds.append((row,by[s],[by[t] for t in sorted(oth)]))
    q=support([f[0] for f in folds])
    ok=(q["genera"]>=5 and q["species"]>=15 and q["units"]>=10 and q["rows"]>=30) if source=="literature" else (q["genera"]>=2 and q["species"]>=5 and q["units"]>=5 and q["rows"]>=10)
    if source=="DNA" and held=="region":ok&=q["regions"]>=3
    return folds,{"input":support(rows),"held":q,"admitted":bool(ok)}
plan={};prepared={}
for tag,v in A.items():
    plan[tag]={"DNA_samples_eligible":v["DNA_samples_eligible"]}
    for source,held in [("DNA","unit"),("DNA","region"),("literature","unit")]:
        folds,inf=foldplan(v[source],held,source);name=source+"_"+held
        plan[tag][name]=inf;prepared[tag,name]=folds
save(OUT/"support_plan.json",plan);emit("B59I_SUPPORT",plan)
# Score only on predeclared support. Raw and order-centered size use identical rows.
result={"stage":"B59I conditional prey trait profiles","height_calibrated":False,"source":source_rows,"trait_source":source if False else {"NW":True},"life_stage":st,"aquatic":aq,"arms":{}}
pred=[];rowout=[]
for tag,v in A.items():
    for origin in ["DNA","literature"]:
        for r in v[origin]:rowout.append({"arm":tag,"source":origin,**r,"v":r["v"].tolist()})
    dom=tag.split("_")[0];ans={"DNA_samples_eligible":v["DNA_samples_eligible"],"comparisons":{}}
    for name,inf in plan[tag].items():
        if name=="DNA_samples_eligible":continue
        res={"status":"SUPPORT_STOP",**inf}
        if inf["admitted"]:
            data=[]
            for row,own,others in prepared[tag,name]:
                yy=row["v"];pr=np.mean([r["v"] for r in own],axis=0);base=np.mean([pr]+[np.mean([r["v"] for r in q],axis=0) for q in others],axis=0)
                b=(yy-base)**2;c=(yy-pr)**2
                data.append({"bat":row["bat"],"genus":row["bat"].split("_")[0],"unit":row["unit"],"region":row["region"],"baseline":b,"species":c})
                pred.append({"arm":tag,"comparison":name,"bat":row["bat"],"unit":row["unit"],"region":row["region"],"observed":yy.tolist(),"genus_prediction":base.tolist(),"species_prediction":pr.tolist()})
            genmeans=[]
            for g in sorted({r["genus"] for r in data}):
                s=[]
                for bat in sorted({r["bat"] for r in data if r["genus"]==g}):
                    q=[r for r in data if r["bat"]==bat]
                    s.append(np.array([np.mean([r["baseline"] for r in q],axis=0),np.mean([r["species"] for r in q],axis=0)]))
                genmeans.append(np.mean(s,axis=0))
            gm=np.array(genmeans);loss=gm.mean(0);gain=loss[0]-loss[1];pos=(gm[:,0]-gm[:,1]>0).sum(0)
            res.update(status="COMPUTED",axes=DOM[dom],baseline=loss[0].tolist(),species_loss=loss[1].tolist(),gain=gain.tolist(),
                       percent_gain=[ratio(100*x,y) for x,y in zip(gain,loss[0])],positive_genera=pos.tolist(),
                       screen_pass=bool((gain>0).all() and (pos>=2*len(gm)/3).all()))
        ans["comparisons"][name]=res
    # Descriptive conditional per-species averages, not prey abundance or evidence beyond coverage.
    desc={}
    for origin in ["DNA","literature"]:
        v0=v[origin];p0=[]
        for s in sorted({r["bat"] for r in v0}):
            q=[r for r in v0 if r["bat"]==s]
            p0.append({"bat":s,"units":len(q),"mean":np.mean([r["v"] for r in q],axis=0).tolist(),"mean_coverage":float(np.mean([r["coverage"] for r in q]))})
        desc[origin]=p0
    ans["descriptive_species"]=desc
    result["arms"][tag]=ans
    emit("B59I_ARM",{"arm":tag,"DNA_samples_eligible":ans["DNA_samples_eligible"],"comparisons":ans["comparisons"],"descriptive_species":desc if tag.endswith("primary") else None})
pd.DataFrame(pred).to_csv(OUT/"held_predictions.csv",index=False)
pd.DataFrame(rowout).to_csv(OUT/"eligible_trait_profiles.csv",index=False)
result["trait_source_census"]={"eligible_insect_species":len(a),"size_known":int(a.log_size.notna().sum()),"dispersal_known":int(a.disp_rank.notna().sum()),"by_order":a.groupby("order")[["log_size","disp_rank"]].count().to_dict("index")}
result["limits"]="No consumed stage inferred. Conditional taxon-size and dispersal rank on exact matched prey only. Aquatic source intake separate from ecological evidence."
save(OUT/"result.json",result);print("B59I_DONE",flush=True)
