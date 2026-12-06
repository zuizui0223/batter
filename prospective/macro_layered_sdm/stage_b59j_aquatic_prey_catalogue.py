"""B59J: aquatic catalogue correspondence and conditional adult trait profiles.
No inference of consumed stage, actual aquatic proportion, biomass, or flight height.
"""
import io,json,zipfile,hashlib,sys,re,collections
from pathlib import Path
import numpy as np
import pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def load(f,pin,ns):
    b=(ROOT/f).read_bytes();req(sha(b)==pin,f+" pin")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,f+" CRC");out={}
        for n in ns:
            h=[x for x in z.namelist() if x.endswith(n)];req(len(h)==1,n+" unique");out[n]=z.read(h[0])
        return out
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
I=load("b59i.zip","2511854a6ee2e72656f14c888e8d55f0e38d66a309a16944d2f9fe94f2dde82a",["DISPERSE_original.csv","DISPERSE_article_metadata.json","DNA_prey_taxon_ledger.csv","result.json"])
E=load("b59e.zip","b4609c2fbaf40670a6f6ba1cf3623554c9454914077fc59a9bd685ce63b0a394",["Alberdi2020_source_data.zip"])
F=load("b59f.zip","9d6e43cd65708d6b2af5711c6b9c905880283328f86e485f1f7ec56173decffe",["batbase_source_eligibility.csv.gz","epp_individual_equal_order_profiles.csv","zeale_individual_equal_order_profiles.csv"])
req(sha(I["DISPERSE_original.csv"])=="1f0c5244e98e44f1f1bfcfb2fb6df22f9340f044fb04e9d38944924d242aba72","DISPERSE original")
req(sha(E["Alberdi2020_source_data.zip"])=="d188f933eecdef688d47c1631dfe20d245c4066e2d739f4a957cc65301a1f675","DNA source")
meta0=json.loads(I["DISPERSE_article_metadata.json"])
ff=[x for x in meta0["files"] if x["id"]==24964340]
req(len(ff)==1 and hashlib.md5(I["DISPERSE_original.csv"]).hexdigest()==(ff[0].get("computed_md5") or ff[0].get("supplied_md5")),"publisher MD5")
D=csv(I["DISPERSE_original.csv"],dtype=str,keep_default_na=False)
req(len(D)==482,"DISPERSE rows")
orders="Archaeognatha Zygentoma Ephemeroptera Odonata Plecoptera Dermaptera Orthoptera Phasmatodea Embioptera Zoraptera Grylloblattodea Mantophasmatodea Mantodea Blattodea Psocodea Thysanoptera Hemiptera Neuroptera Megaloptera Raphidioptera Coleoptera Strepsiptera Diptera Mecoptera Siphonaptera Trichoptera Lepidoptera Hymenoptera".split()
oi={x.casefold():x for x in orders};oi.update({"isoptera":"Blattodea","psocoptera":"Psocodea","phthiraptera":"Psocodea","homoptera":"Hemiptera"})
# Retain source literal group, no guess that an unrecognized group is an order.
D["order"]=D.Group.map(lambda x:oi.get(norm(x),""));D["family"]=D.Family.map(norm);D["genus"]=D.Genus.map(norm)
def genus_valid(x):
    return bool(re.fullmatch("[a-z][a-z-]+",x)) and x not in {"na","nan","unknown","unidentified","none"} and not x.endswith(("idae","inae","ini"))
ins=D[D.order.ne("")&D.family.ne("")&~D.family.isin(["na","nan"])].copy()
familykeys=set(zip(ins.order,ins.family))
Q=ins[ins.genus.map(genus_valid)&ins.genus.ne(ins.family)].copy()
keycols=["order","family","genus"]
traitcols={"aerial_active":["dis"+str(j) for j in range(1,5)],"short_adult":["life"+str(j) for j in range(1,5)],"wing_class":["fwl"+str(j) for j in range(1,9)]}
mapping={};duplicates=[];conflicts=[]
for k,g in Q.groupby(keycols):
    if len(g)>1:duplicates.append({"key":k,"rows":len(g)})
    vals={}
    for name,cols in traitcols.items():
        v=g[cols].apply(pd.to_numeric,errors="coerce").to_numpy(float)
        # One exact complete fuzzy vector; conflicts/missing not repaired.
        if np.isfinite(v).all() and (v>=0).all() and (v<=3).all() and np.equal(v,np.floor(v)).all() and (v.sum(1)>0).all() and np.array_equal(v,np.repeat(v[:1],len(v),axis=0)):
            v=v[0]/v[0].sum();vals[name]={"value":float(v[3] if name=="aerial_active" else v[0] if name=="short_adult" else v@np.arange(1,9)),"profile":v.tolist()}
        else:
            vals[name]=None
            if len(g)>1 and len(g[cols].drop_duplicates())>1:conflicts.append({"key":k,"trait":name})
    mapping[k]=vals
source={"rows":len(D),"literal_groups":D.Group.value_counts().to_dict(),"canonical_order_rows":len(ins),"unique_candidate_genus_keys":len(mapping),"family_keys":len(familykeys),
        "duplicate_keys":duplicates,"trait_conflicts":conflicts,"complete_blocks":{k:sum(x[k] is not None for x in mapping.values()) for k in traitcols},
        "codebook":"Sarremejane et al. 2020 final Fig4: fuzzy 0–3 affinity, dis4 aerial active, life1 adult <1wk, fwl1–8 ordinal wing length"}
emit("B59J_SOURCE",source)
ledger=csv(I["DNA_prey_taxon_ledger.csv"],dtype=str,keep_default_na=False);req(not ledger.duplicated(["source","label"]).any(),"original label ledger")
def exact(s):return bool(re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+",str(s).strip()))
def make_label(prey,order,family,genus):
    g=norm(genus);f=norm(family)
    resolved=genus_valid(g) and f not in {"","na","nan","unknown"} and g!=f
    k=(order,f,g) if resolved else None
    return {"prey":prey,"order":order,"family":f,"genus":g,"resolved_genus":bool(resolved),"catalogue_match":bool(k in mapping),"family_match":(order,f) in familykeys,"key":k}
DNA={};labelrows=[]
with zipfile.ZipFile(io.BytesIO(E["Alberdi2020_source_data.zip"])) as z:
    req(z.testzip() is None,"DNA CRC")
    def member(n):
        h=[x for x in z.namelist() if Path(x).name==n and not x.startswith("__MACOSX")];req(len(h)==1,n);return z.read(h[0])
    md=csv(member("sample.info.csv"),dtype=str,keep_default_na=False).set_index("Sample")
    req(md.index.is_unique and len(md)==376,"sample IDs")
    md["bat"]=md.Species.map(lambda s:norm(s).replace(" ","_"))
    bad=set(md.groupby("Site").Region.nunique().loc[lambda s:s>1].index);req(bad=={"Montemor"},"same quarantine")
    for pr,expected in [("epp",257),("zeale",325)]:
        raw=member(pr+".taxonomy.TSS.tsv");h=raw.splitlines()[0].decode("utf-8-sig").split("\t")
        if h[0]=="" or h[0].lower() in ["otu","id"]:h=h[1:]
        req(h[-7:]==["Identity","Phylum","Class","Order","Family","Genus","Species"],"OTU schema")
        samples=h[:-7];q=csv(raw,sep="\t",header=None,skiprows=1,names=["OTU"]+h,dtype=str,keep_default_na=False)
        V=q[samples].apply(pd.to_numeric,errors="coerce").to_numpy(float)
        req(q.OTU.is_unique and np.isfinite(V).all() and (V>=0).all(),"unique finite OTUs")
        q["order"]=q.Order.map(lambda s:oi.get(norm(s),""))
        ok=q.Phylum.str.casefold().eq("arthropoda")&q.Class.str.casefold().eq("insecta")&q.order.ne("")&~q.order.eq("Siphonaptera")&~q.Order.str.casefold().eq("phthiraptera")&~q.Family.str.casefold().isin(["streblidae","nycteribiidae"])
        V=V[ok.to_numpy()];q=q[ok].reset_index(drop=True)
        q["exact"]=q.Species.map(exact);q["binomial"]=q.Species.map(norm)
        cf={k for k,g in q[q.exact].groupby("binomial") if len(g[["order","Family"]].drop_duplicates())!=1}
        q.loc[q.binomial.isin(cf),"exact"]=False
        q["label"]=[s if b else "OTU:"+o for s,b,o in zip(q.binomial,q.exact,q.OTU)]
        old=ledger[ledger.source==pr].set_index("label")
        req(set(q.label)==set(old.index),"exact B59I label universe")
        labels=[]
        for k,g in q.groupby("label"):
            req(len(g[["order","Family"]].drop_duplicates())==1,"label family")
            req(old.loc[k,"order"]==g.order.iloc[0] and old.loc[k,"family"]==g.Family.iloc[0],"ledger identity")
            gg=g.Genus.map(norm).unique()
            rr=make_label(k,g.order.iloc[0],g.Family.iloc[0],gg[0] if len(gg)==1 else "")
            # Species genus and explicit source genus must agree if exact species label.
            if g.exact.iloc[0] and rr["resolved_genus"] and k.split()[0]!=rr["genus"]:
                rr=make_label(k,g.order.iloc[0],g.Family.iloc[0],"")
            labelrows.append({"source":pr,**rr});labels.append((g.index.to_numpy(int),rr))
        oldp=csv(F[pr+"_individual_equal_order_profiles.csv"]).set_index("sample");res={}
        for j,s in enumerate(samples):
            if md.loc[s,"Site"] in bad:continue
            p=[r for ii,r in labels if (V[ii,j]>0).any()]
            if not p:continue
            oo={r["order"] for r in p};req(s in oldp.index,"B59F sample")
            req(all(abs(float(oldp.loc[s,o])-(1/len(oo) if o in oo else 0))<1e-10 for o in orders),"order profile replay")
            res[s]=p
        req(len(res)==expected and set(res)==set(oldp.index),"exact B59F samples")
        DNA[pr]=res
common=sorted(set(DNA["epp"])&set(DNA["zeale"]));req(len(common)==246,"common sample IDs")
# Literature exact previous Europe-only support, prey ranks not guessed.
B=csv(F["batbase_source_eligibility.csv.gz"],compression="gzip",dtype=str,keep_default_na=False)
lat=pd.to_numeric(B.latitude,errors="coerce");lon=pd.to_numeric(B.longitude,errors="coerce")
B["europe"]=np.isfinite(lat)&np.isfinite(lon)&(lon>=-12)&(lon<40)&(lat>=35)&(lat<72)
safe={r for r,q in B.groupby("ref") if r and q.europe.all()}
p=B[B.primary_order_record.eq("True")&B.ref.isin(safe)]
req(len(p)==766 and p.bat.nunique()==26 and p.ref.nunique()==41,"B59I Europe support")
L=[]
for (bat,ref),q in p.groupby(["bat","ref"]):
    pp=[]
    for s,g in q.groupby("target_taxon_name"):
        oo=set(g.order);req(len(oo)==1,"target order")
        fam=set();gen=set()
        for r in g.itertuples():
            n=[x.strip() for x in r.target_taxon_path.split("|")];k=[x.strip().casefold() for x in r.target_taxon_path_ranks.split("|")]
            if len(n)!=len(k):continue
            fam.update(v for v,j in zip(n,k) if j=="family");gen.update(v for v,j in zip(n,k) if j=="genus")
        pp.append(make_label(s,next(iter(oo)),next(iter(fam)) if len(fam)==1 else "",next(iter(gen)) if len(gen)==1 else ""))
    L.append({"bat":bat,"unit":ref,"region":ref,"prey":pp})
pd.DataFrame(labelrows).to_csv(OUT/"prey_label_catalogue_matches.csv",index=False)
def profile(p):
    n=len(p);req(n>0,"nonempty labels")
    n0=sum(r["resolved_genus"] for r in p);nm=sum(r["catalogue_match"] for r in p)
    keys=sorted({r["key"] for r in p if r["catalogue_match"]})
    r={"n":n,"resolved":n0,"matched":nm,"genus_count":len(keys),"catalogue_share":nm/n,"family_share":sum(x["family_match"] for x in p)/n,
        "genus_resolution":n0/n}
    for name in traitcols:
        vals=[mapping[k][name] for k in keys if mapping[k][name] is not None]
        r[name+"_n"]=len(vals);r[name+"_coverage"]=len(vals)/len(keys) if keys else 0.
        r[name]=float(np.mean([v["value"] for v in vals])) if len(vals)>=2 and len(vals)/len(keys)>=.5 else None
        r[name+"_profile"]=np.mean([v["profile"] for v in vals],axis=0).tolist() if vals else None
    return r
def get(p,name):
    if name=="Diptera":
        q=[r for r in p if r["order"]=="Diptera"]
        if len(q)<2:return None
        v=profile(q);return v["catalogue_share"] if v["genus_resolution"]>=.5 else None
    v=profile(p);return v[name]
all_profiles={pr:{s:profile(p) for s,p in q.items()} for pr,q in DNA.items()}
# All order-level descriptive coverage, no selected order replaced by outcome.
orderrows=[]
for pr in DNA:
    for s in common:
        p=DNA[pr][s]
        for order in sorted({r["order"] for r in p}):
            orderrows.append({"primer":pr,"sample":s,"order":order,"bat":md.loc[s,"bat"],"site":md.loc[s,"Site"],**profile([r for r in p if r["order"]==order])})
pd.DataFrame(orderrows).to_csv(OUT/"all_order_catalogue_matches.csv.gz",index=False,compression={"method":"gzip","mtime":0})
emit("B59J_MATCH",{"common_samples":len(common),"primer_profiles":{pr:{"samples":len(q),"detected_labels_sum":sum(v["n"] for v in q.values()),
    "matched_labels_sum":sum(v["matched"] for v in q.values()),"resolved_genus_sum":sum(v["resolved"] for v in q.values()),
    "matched_distinct_genera":len({r["key"] for p in DNA[pr].values() for r in p if r["catalogue_match"]}),
    "mean_catalogue_share":float(np.mean([v["catalogue_share"] for v in q.values()])),
    "mean_family_share":float(np.mean([v["family_share"] for v in q.values()])),
    "trait_eligible_samples":{k:sum(v[k] is not None for v in q.values()) for k in traitcols}} for pr,q in all_profiles.items()},
    "literature_rows":len(L)})
# Common sample support fixed for Epp, Zeale and consensus.
arms={};sample_rows=[];site_rows=[]
for name in ["catalogue_share","family_share","Diptera","aerial_active","short_adult","wing_class"]:
    vv={}
    for s in common:
        a=get(DNA["epp"][s],name);b=get(DNA["zeale"][s],name)
        sample_rows.append({"sample":s,"bat":md.loc[s,"bat"],"site":md.loc[s,"Site"],"region":md.loc[s,"Region"],"metric":name,"epp":a,"zeale":b,
                            "epp_n":all_profiles["epp"][s]["n"],"zeale_n":all_profiles["zeale"][s]["n"],"epp_matched":all_profiles["epp"][s]["matched"],"zeale_matched":all_profiles["zeale"][s]["matched"]})
        if a is not None and b is not None:vv[s]={"epp":a,"zeale":b,"consensus":(a+b)/2}
    for mn in [3,2]:
        for pr in ["epp","zeale","consensus"]:
            by=collections.defaultdict(list)
            for s,v in vv.items():
                r=md.loc[s];by[r.bat,r.Site,r.Region].append(v[pr])
            rows=[{"bat":b,"unit":s,"region":r,"v":float(np.mean(x)),"samples":len(x)} for (b,s,r),x in by.items() if len(x)>=mn]
            tag=name+"_"+pr+"_"+str(mn)
            arms[tag]={"rows":rows,"source":"DNA","eligible_samples":len(vv),"metric":name}
    # Literature profile counts use same original positive matched-label semantics.
    q=[]
    for r in L:
        if len(r["prey"])<3:continue
        v=get(r["prey"],name)
        if v is not None:q.append({"bat":r["bat"],"unit":r["unit"],"region":r["region"],"v":v,"samples":len(r["prey"])})
    arms[name+"_literature"]={"rows":q,"source":"literature","eligible_samples":None,"metric":name}
pd.DataFrame(sample_rows).to_csv(OUT/"common_sample_metrics.csv",index=False)
def support(rows):
    return {"rows":len(rows),"species":len({r["bat"] for r in rows}),"genera":len({r["bat"].split("_")[0] for r in rows}),"units":len({r["unit"] for r in rows}),"regions":len({r["region"] for r in rows})}
def folds(rows,held,source):
    plans=[]
    for h in sorted({r[held] for r in rows}):
        tr=[r for r in rows if r[held]!=h];te=[r for r in rows if r[held]==h]
        req(not set(r["unit"] for r in tr)&set(r["unit"] for r in te),"whole unit holdout")
        d=collections.defaultdict(list)
        for r in tr:d[r["bat"]].append(r)
        d={k:v for k,v in d.items() if len({r["unit"] for r in v})>=2}
        for r in te:
            s=r["bat"];g=s.split("_")[0];other=[k for k in d if k!=s and k.split("_")[0]==g]
            if s in d and other:plans.append((r,d[s],[d[k] for k in sorted(other)]))
    q=support([r[0] for r in plans])
    ok=q["genera"]>=2 and q["species"]>=5 and q["rows"]>=10 and q["units"]>=5 if source=="DNA" else q["genera"]>=5 and q["species"]>=15 and q["units"]>=10 and q["rows"]>=30
    if source=="DNA" and held=="region":ok&=q["regions"]>=3
    return plans,{"input":support(rows),"held":q,"admitted":bool(ok)}
plan={};prepared={}
for tag,a in arms.items():
    for held in (["unit","region"] if a["source"]=="DNA" else ["unit"]):
        f,info=folds(a["rows"],held,a["source"]);name=tag+"_"+held
        plan[name]=info;prepared[name]=f
save(OUT/"support_plan.json",plan)
def score(rows):
    d=pd.DataFrame(rows)
    a=d.groupby(["genus","bat"])[["baseline_loss","species_loss"]].mean().groupby(level=0).mean()
    b=a.mean();g=a.baseline_loss-a.species_loss
    gain=float(b.baseline_loss-b.species_loss)
    return {"rows":len(d),"baseline":float(b.baseline_loss),"species_loss":float(b.species_loss),"gain":gain,
            "percent_gain":float(100*gain/b.baseline_loss) if b.baseline_loss>1e-14 else None,"genus_gains":g.to_dict(),
            "screen_pass":bool(gain>0 and (g>0).sum()>=2*len(g)/3)}
res={"stage":"B59J catalogue correspondence only","source":source,"support":plan,"arms":{},"species_profiles":{},"same_target":{}}
preds={}
for name,inf in plan.items():
    out={"status":"SUPPORT_STOP",**inf}
    if inf["admitted"]:
        rows=[]
        for r,own,others in prepared[name]:
            y=r["v"];v=float(np.mean([x["v"] for x in own]));b=float(np.mean([v]+[np.mean([x["v"] for x in q]) for q in others]))
            rows.append({"bat":r["bat"],"genus":r["bat"].split("_")[0],"unit":r["unit"],"region":r["region"],"observed":y,"baseline":b,"species":v,
                         "baseline_loss":(y-b)**2,"species_loss":(y-v)**2})
        out.update(status="COMPUTED",**score(rows));preds[name]=rows
    res["arms"][name]=out
    if name.endswith("consensus_3_unit") or name.endswith("consensus_3_region") or name.endswith("literature_unit"):emit("B59J_ARM",{"arm":name,**out})
for tag,a in arms.items():
    for r in a["rows"]:site_rows.append({"arm":tag,**r})
    if tag.endswith("consensus_3"):
        p=[]
        for b in sorted({x["bat"] for x in a["rows"]}):
            q=[x for x in a["rows"] if x["bat"]==b]
            p.append({"bat":b,"units":len(q),"samples":sum(x["samples"] for x in q),"value":float(np.mean([x["v"] for x in q]))})
        res["species_profiles"][tag]=p;emit("B59J_SPECIES",{"arm":tag,"eligible_samples":a["eligible_samples"],"species":p})
    if tag+"_unit" in preds and tag+"_region" in preds:
        a0=preds[tag+"_unit"];b0=preds[tag+"_region"];k={(r["bat"],r["unit"]) for r in a0}&{(r["bat"],r["unit"]) for r in b0}
        if k:
            res["same_target"][tag]={"site":score([r for r in a0 if (r["bat"],r["unit"]) in k]),"region":score([r for r in b0 if (r["bat"],r["unit"]) in k])}
pd.DataFrame(site_rows).to_csv(OUT/"site_reference_profiles.csv",index=False)
pd.DataFrame([{"arm":k,**r} for k,v in preds.items() for r in v]).to_csv(OUT/"held_predictions.csv",index=False)
res["limits"]="Catalogue membership only; unmatched taxa biological status unknown. Fuzzy scores are affinity, not probability, and no consumed life stage recorded."
save(OUT/"result.json",res)
emit("B59J_SAME_TARGET",{k:v for k,v in res["same_target"].items() if k.endswith("_3")})
print("B59J_DONE",flush=True)
