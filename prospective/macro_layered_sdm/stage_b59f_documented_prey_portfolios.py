"""B59F: citation-held documented prey order profiles and original DNA site transfer.
No diet frequency/biomass, local competition, capture method or height inference.
"""
import io,json,sys,hashlib,zipfile,re,unicodedata,collections,math
from pathlib import Path
import numpy as np
import pandas as pd
import requests
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
SEED=20261206;DRAWS=1999
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return "_".join(str(s).strip().casefold().replace("_"," ").split())
def txt(s):return " ".join(str(s).strip().casefold().split())
def deaccent(s):return "".join(x for x in unicodedata.normalize("NFKD",txt(s)) if not unicodedata.combining(x))
def save(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
def emit(k,x):print(k,json.dumps(x,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def recover(f,pin,ns):
    raw=(ROOT/f).read_bytes();req(sha(raw)==pin,f+" SHA256")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        req(z.testzip() is None,f+" CRC");o={}
        for n in ns:
            h=[v for v in z.namelist() if v.endswith(n)];req(len(h)==1,n+" unique");o[n]=z.read(h[0])
    return o
def csv(b,**kw):return pd.read_csv(io.BytesIO(b),**kw)
def close(a,b,m,tol=1e-9):req(np.allclose(a,b,atol=tol,rtol=tol,equal_nan=True),m)
def ratio(a,b):return float(a/b) if b>1e-14 else None
B=recover("batbase.zip","f46b8fcfd3ee70adb1dd44a8eaf72ccb3b67f5100cb00e9085b3574d553d25cf",["batbase_query.csv"])
E=recover("b59e.zip","b4609c2fbaf40670a6f6ba1cf3623554c9454914077fc59a9bd685ce63b0a394",["Alberdi2020_source_data.zip","globi_fields.csv","receipt.json"])
Y=recover("b58y.zip","8ad581051d914d8bee4a9705fd42013c59fae1b74fc3f64c63b7b561608cd196",["matched_source_catalogue.csv","matched_congeneric_pairs.csv.gz","result.json"])
R=recover("range.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",["all_bat_range_cache.npz"])
S=recover("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a",["strategy_source_mapping.json"])
req(sha(B["batbase_query.csv"])=="e91757a108a8c362ed9d21b96b032d936dd37ba94f356ac81485c82d060eec7f","original query")
req(sha(E["Alberdi2020_source_data.zip"])=="d188f933eecdef688d47c1631dfe20d245c4066e2d739f4a957cc65301a1f675","Alberdi source")
req(sha(R["all_bat_range_cache.npz"])=="dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8","range source")
with np.load(io.BytesIO(R["all_bat_range_cache.npz"]),allow_pickle=False) as a:
    names=a["names"];family=a["family"];genus=a["genus"];req(len(names)==1141 and len(set(names))==1141,"range roster")
tax={str(s):(str(g),str(f)) for s,g,f in zip(names,genus,family)}
strategy={}
for a in json.loads(S["strategy_source_mapping.json"]):
    s=a["species"];req(s in tax and s not in strategy and tax[s]==(a["genus"],a["family"]),"source strategy")
    v=tuple(float(x) for x in a["diet"]);req(min(v)>=0 and abs(sum(v)-1)<1e-10,"diet closure")
    strategy[s]=(a["stratum"],)+v
req(len(strategy)==1035,"strategy roster")
wing=csv(Y["matched_source_catalogue.csv"]).set_index("species");req(len(wing)==264 and wing.index.is_unique,"wing roster")
req(all(tax[s]==(g,f) for s,g,f in zip(wing.index,wing.genus,wing.family)),"exact wing taxonomy")
old=csv(B["batbase_query.csv"],dtype=str,keep_default_na=False)
req(len(old)==5579 and old.study_title.is_unique and old.study_title.str.startswith("batbase:interaction:").all(),"original snapshot IDs")
fields=csv(E["globi_fields.csv"],dtype=str,keep_default_na=False)
cols=["source_taxon_name","source_taxon_path","source_taxon_path_ranks","target_taxon_name","target_taxon_path","target_taxon_path_ranks","interaction_type","latitude","longitude","study_title","study_citation","study_source_citation"]
req(set(cols)<=set(fields["name"]),"documented snake_case fields")
query=[("includeObservations","true"),("sourceTaxon","Chiroptera"),("targetTaxon","Arthropoda"),("accordingTo","globi:globalbioticinteractions/batbase"),("limit","50000")]+[("field",f) for f in cols]
ref_gate=False;D=old.copy()
provenance={"status":"SOURCE_STOP","query":query}
try:
    with requests.get("https://api.globalbioticinteractions.org/interaction.csv",params=query,timeout=(12,45),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for k in r.iter_content(65536):
            b.extend(k)
            if len(b)>30000000:raise ValueError("byte cap")
        b=bytes(b)
    (OUT/"batbase_enriched_original.csv").write_bytes(b)
    q=csv(b,dtype=str,keep_default_na=False)
    req(set(cols)<=set(q.columns),"documented returned fields")
    req(len(q)==len(old) and q.study_title.is_unique and set(q.study_title)==set(old.study_title),"same snapshot ID set")
    p=q.set_index("study_title").loc[old.study_title].reset_index()
    for k in ["source_taxon_name","source_taxon_path","target_taxon_name","target_taxon_path","interaction_type","latitude","longitude"]:
        req(np.array_equal(old[k],p[k]),"snapshot field "+k)
    src=p.study_source_citation.str.casefold()
    req((src.str.contains("batbase")|src.str.contains("bat eco-interactions")).all(),"Batbase source citation")
    D=p;D["ref"]=D.study_citation.map(txt)
    req(D.ref.ne("").any() and D.ref.nunique()>10,"actual publication citation support")
    ref_gate=True
    provenance={"status":"PASS","query":query,"sha256":sha(b),"rows":len(q),"reference_strings":int(D.ref.nunique()),"missing_reference_rows":int(D.ref.eq("").sum()),"source_citations":p.study_source_citation.value_counts().to_dict(),"first_citations":D.study_citation.drop_duplicates().head(5).tolist()}
except Exception as e:
    D=old.copy();D["ref"]="";provenance["reason"]=type(e).__name__+": "+str(e)[:280]
save(OUT/"provenance.json",provenance);emit("B59F_PROVENANCE",provenance)
# Fixed explicitly named insect orders; preserve original taxonomy and unqualified rows.
orders="Archaeognatha Zygentoma Ephemeroptera Odonata Plecoptera Dermaptera Orthoptera Phasmatodea Embioptera Zoraptera Grylloblattodea Mantophasmatodea Mantodea Blattodea Psocodea Thysanoptera Hemiptera Neuroptera Megaloptera Raphidioptera Coleoptera Strepsiptera Diptera Mecoptera Siphonaptera Trichoptera Lepidoptera Hymenoptera".split()
oi={k.casefold():k for k in orders};oi.update({"isoptera":"Blattodea","psocoptera":"Psocodea","phthiraptera":"Psocodea","homoptera":"Hemiptera"})
idx={o:i for i,o in enumerate(orders)}
def vector(a):
    v=np.zeros(len(orders))
    for k in set(a):v[idx[k]]=1
    req(v.sum()>0,"nonempty documented vector");return v/v.sum()
def path(s):return [v.strip() for v in str(s).split("|")]
def resolve(row):
    raw=path(row.target_taxon_path)
    q={x.casefold() for x in raw}
    if not {"insecta","arthropoda"}<=q:return "",False,"not_explicit_insect_path"
    cand={oi[x] for x in q if x in oi}
    if len(cand)!=1:return "",False,"no_unique_order"
    order=next(iter(cand));ranks=path(getattr(row,"target_taxon_path_ranks",""))
    ranked=[oi[x.casefold()] for x,r in zip(raw,ranks) if r.casefold()=="order" and x.casefold() in oi] if len(raw)==len(ranks) else []
    if len(set(ranked))>1 or (ranked and ranked[0]!=order):return "",False,"rank_conflict"
    ecto=order=="Siphonaptera" or "phthiraptera" in q or bool({"streblidae","nycteribiidae"}&q)
    return order,ecto,"rank" if ranked else "literal_path"
D["bat"]=D.source_taxon_name.map(norm)
D["exact_species"]=D.bat.isin(tax)&D.source_taxon_path.map(lambda s:"Chiroptera" in path(s))
rr=[resolve(r) for r in D.itertuples()]
D["order"]=[r[0] for r in rr];D["excluded_ecto"]=[r[1] for r in rr];D["order_status"]=[r[2] for r in rr]
D["insectivore"]=D.bat.map(lambda s:s in strategy and strategy[s][-1]>=.9)
D["predation"]=D.interaction_type.eq("preysOn")
D["prey_both"]=D.interaction_type.isin(["preysOn","eats"])
D["primary_order_record"]=D.predation&D.exact_species&D.insectivore&D.order.ne("")&~D.excluded_ecto
D.to_csv(OUT/"batbase_source_eligibility.csv.gz",index=False,compression={"method":"gzip","mtime":0})
src={"raw_rows":len(D),"all_types":D.interaction_type.value_counts().to_dict(),"all_bat_labels":int(D.bat.nunique()),"reference_gate":ref_gate,
     "primary_order_rows":int(D.primary_order_record.sum()),"primary_species":int(D.loc[D.primary_order_record,"bat"].nunique()),"primary_orders":D.loc[D.primary_order_record,"order"].value_counts().to_dict(),
     "order_status_all_predation":D.loc[D.predation,"order_status"].value_counts().to_dict(),"primary_rank_resolution":D.loc[D.primary_order_record,"order_status"].value_counts().to_dict()}
def literature(minorders=3,both=False,allmatched=False,include_ecto=False):
    m=D.prey_both if both else D.predation
    ok=m&D.exact_species&D.order.ne("")
    if not allmatched:ok&=D.insectivore
    if not include_ecto:ok&=~D.excluded_ecto
    a=D[ok].copy()
    if not ref_gate:return [],a
    rows=[]
    for (bat,ref),d in a[a.ref.ne("")].groupby(["bat","ref"]):
        v=sorted(set(d.order))
        if len(v)>=minorders:rows.append({"bat":bat,"genus":tax[bat][0],"unit":ref,"group":ref,"v":vector(v),"n":len(v)})
    return rows,a
# No unobserved diet assigned: list unions even if citation gate fails are descriptive only.
p0,a0=literature()
union=a0.groupby("bat").order.agg(lambda v:sorted(set(v))).reset_index(name="orders")
union["order_count"]=union.orders.map(len);union["genus"]=union.bat.map(lambda s:tax[s][0])
union["wing_known"]=union.bat.isin(wing.index)
union.to_csv(OUT/"documented_species_order_unions.csv",index=False)
src["primary_species_order_edges"]=int(union.order_count.sum());src["primary_wing_species"]=int(union.wing_known.sum())
src["qualifying_publication_species_rows"]=len(p0);src["qualifying_citations"]=len({r["unit"] for r in p0})
emit("B59F_LITERATURE_SOURCE",src)
def pool(rows):
    by=collections.defaultdict(list)
    for r in rows:by[r["bat"]].append(r["v"])
    return {s:np.mean(v,axis=0) for s,v in by.items() if len(v)>=2}
def hell(a,b):return .5*float(np.sum((np.sqrt(a)-np.sqrt(b))**2))
def aggregate_scores(rows,mode):
    if not rows:return {"status":"SUPPORT_STOP","rows":0,"species":0,"genera":0,"held_units":0,"held_groups":0}
    d=pd.DataFrame(rows)
    ss=d.groupby(["genus","bat"])[["baseline_loss","species_loss","other_only_loss"]].mean()
    gg=ss.groupby(level=0).mean();g=gg.baseline_loss-gg.species_loss;gain=float(g.mean());n=len(gg)
    a={"rows":len(d),"species":d.bat.nunique(),"genera":d.genus.nunique(),"held_units":d.unit.nunique(),"held_groups":d.held.nunique(),
       "baseline":float(gg.baseline_loss.mean()),"species_loss":float(gg.species_loss.mean()),"other_only_loss":float(gg.other_only_loss.mean()),
       "gain":gain,"percent_gain":ratio(100*gain,float(gg.baseline_loss.mean())),"positive_genera":int((g>0).sum()),
       "genus_gains":g.to_dict(),"omit_one_genus_range":[float(min((g.sum()-v)/(n-1) for v in g)),float(max((g.sum()-v)/(n-1) for v in g))] if n>1 else None}
    ok=(n>=5 and a["species"]>=15 and a["held_units"]>=10 and len(d)>=30) if mode=="literature" else (n>=2 and a["species"]>=5 and len(d)>=10 and a["held_units"]>=5)
    if mode=="dna_region":ok&=a["held_groups"]>=3
    a["status"]="COMPUTED" if ok else "SUPPORT_STOP_DESCRIPTIVE_ONLY"
    a["screen_pass"]=bool(ok and gain>0 and a["positive_genera"]>=2*n/3)
    return a
def predict_one(row,profiles,samecoarse):
    s=row["bat"]
    if s not in profiles:return None
    others=[t for t in profiles if t!=s and tax[t][0]==tax[s][0] and (not samecoarse or s in strategy and t in strategy and strategy[t]==strategy[s])]
    if not others:return None
    vals=np.stack([profiles[s]]+[profiles[t] for t in sorted(others)])
    base=vals.mean(0);other=vals[1:].mean(0);y=row["v"]
    return {"bat":s,"genus":tax[s][0],"unit":row["unit"],"held":row["group"],"donors":"|".join(sorted(others)),
            "baseline_loss":hell(y,base),"species_loss":hell(y,profiles[s]),"other_only_loss":hell(y,other),"observed":y.tolist(),"genus_prediction":base.tolist(),"species_prediction":profiles[s].tolist()}
def cv(rows,mode,samecoarse=False):
    res=[]
    for h in sorted({r["group"] for r in rows}):
        tr=[r for r in rows if r["group"]!=h];te=[r for r in rows if r["group"]==h]
        p=pool(tr)
        req(not set(r["unit"] for r in tr)&set(r["unit"] for r in te),"held unit leakage")
        for row in te:
            a=predict_one(row,p,samecoarse)
            if a is not None:res.append(a)
    return aggregate_scores(res,mode),res
results={"stage":"B59F documented prey portfolios","height_calibrated":False,"source":src,"provenance":provenance,"literature":{},"wing":{},"DNA":{},"external":{}}
PRED=[]
if ref_gate:
    for tag,mo,both,allmatched,ecto,samec in [("primary",3,False,False,False,True),("min2",2,False,False,False,True),("all_congeners",3,False,False,False,False),("both_relations",3,True,False,False,True),("all_insect_predators",3,False,True,False,False),("including_ecto",3,False,False,True,True)]:
        rows,_=literature(mo,both,allmatched,ecto)
        a,pr=cv(rows,"literature",samec);a["eligible_rows"]=len(rows);a["eligible_species"]=len({r["bat"] for r in rows});a["eligible_citations"]=len({r["unit"] for r in rows})
        results["literature"][tag]=a;PRED.extend([{"analysis":"literature_"+tag,**r} for r in pr]);emit("B59F_LITERATURE",{"arm":tag,**a})
    # Geographic transfer only on references with uniquely resolved full-source geographic group.
    windows={"Europe":(-12,40,35,72),"North_America":(-170,-50,15,70),"East_Asia":(73,146,15,60),
             "South_America":(-90,-30,-60,15),"Africa":(-20,52,-35,35),"Australasia":(110,180,-50,-10)}
    la=pd.to_numeric(D.latitude,errors="coerce");lo=pd.to_numeric(D.longitude,errors="coerce")
    reg=np.full(len(D),"",dtype=object)
    for g,(x0,x1,y0,y1) in windows.items():
        j=(lo>=x0)&(lo<x1)&(la>=y0)&(la<y1)
        req((reg[j]=="").all(),"nonoverlapping fixed windows");reg[j]=g
    geo=D[["ref"]].copy();geo["region"]=reg
    safe={r:next(iter(set(q.region))) for r,q in geo[geo.ref.ne("")].groupby("ref") if len(set(q.region))==1 and q.region.iloc[0]!=""}
    geo_rows=[{**r,"group":safe[r["unit"]]} for r in p0 if r["unit"] in safe]
    a,pr=cv(geo_rows,"literature",True)
    a["eligible_rows"]=len(geo_rows);a["safe_citations"]=len(safe);a["available_regions"]=len(set(safe.values()))
    if a["held_groups"]<3:a["status"]="SUPPORT_STOP_DESCRIPTIVE_ONLY";a["screen_pass"]=False
    results["literature"]["held_region"]=a;PRED.extend([{"analysis":"literature_held_region",**r} for r in pr]);emit("B59F_LITERATURE",{"arm":"held_region",**a})
else:results["literature"]["primary"]={"status":"SOURCE_STOP","reason":"Original publication grouping not recovered"}
# Saved same-coded pairs; no refit or reweighting of B58Y source geometry.
p=csv(Y["matched_congeneric_pairs.csv.gz"],compression="gzip")
key=["genus","species_a","species_b"]
aa=p[(p.scope=="global_all")&(p.domain=="stratum")].set_index(key)
bb=p[(p.scope=="global_all")&(p.domain=="diet")].set_index(key)
req(len(aa)==252 and aa.index.is_unique and set(aa.index)==set(bb.index),"original coarse pairs")
bb=bb.loc[aa.index];close(aa.original_WG_Q_contribution,bb.original_WG_Q_contribution,"same Q source")
pairs=aa[(aa.outcome_distance==0)&(bb.outcome_distance<=1e-12)].reset_index()
req(len(pairs)==217,"original same-code pairs")
close(np.array([pairs.original_WG_Q_contribution.sum()]),np.array([.036745354992835134]),"B58Z same-code Q")
def wing_assoc(rows,tag,eq=False,do_null=False):
    profiles=pool(rows);nref=collections.Counter(r["bat"] for r in rows)
    p=pairs[pairs.species_a.isin(profiles)&pairs.species_b.isin(profiles)].copy()
    p["prey_distance"]=[hell(profiles[a],profiles[b]) for a,b in zip(p.species_a,p.species_b)]
    p["reference_count_a"]=[nref[a] for a in p.species_a];p["reference_count_b"]=[nref[a] for a in p.species_b]
    p["mass_squared_difference"]=[(wing.loc[a,"log_mass_z"]-wing.loc[b,"log_mass_z"])**2 for a,b in zip(p.species_a,p.species_b)]
    info={"pairs":len(p),"species":len(set(p.species_a)|set(p.species_b)),"genera":p.genus.nunique(),"same_coded_original_Q":float(pairs.original_WG_Q_contribution.sum()),
          "matched_Q":float(p.original_WG_Q_contribution.sum()),"matched_Q_fraction":ratio(float(p.original_WG_Q_contribution.sum()),float(pairs.original_WG_Q_contribution.sum())),
          "distinct_prey_pair_count":int((p.prey_distance>1e-12).sum()),"distinct_prey_Q_fraction":ratio(float(p.loc[p.prey_distance>1e-12,"original_WG_Q_contribution"].sum()),float(p.original_WG_Q_contribution.sum()))}
    stats=[];nulls=[];inform=[];rng=np.random.default_rng([SEED,7]);genrows=[]
    for g,d in p.groupby("genus"):
        s=sorted(set(d.species_a)|set(d.species_b));w0=np.ones(len(d))/len(d) if eq else d.pair_mass.to_numpy(float)/d.pair_mass.sum()
        x=d.wing_distance.to_numpy(float);y=d.prey_distance.to_numpy(float);x=x-w0@x;y=y-w0@y
        A=np.array([profiles[t] for t in s]);H=.5*np.sum((np.sqrt(A[:,None,:])-np.sqrt(A[None,:,:]))**2,2)
        can=len(s)>=3 and len(d)>=3 and w0@(x*x)>1e-12 and np.ptp(H[np.triu_indices(len(s),1)])>1e-12
        if not can:continue
        v=np.c_[x,y];c=v.T@(w0[:,None]*v);stats.append(c)
        ginfo={"genus":g,"species":len(s),"pairs":len(d),"r":ratio(c[0,1],np.sqrt(c[0,0]*c[1,1])),"covariance":float(c[0,1])}
        if do_null:
            look={t:i for i,t in enumerate(s)};i=np.array([look[t] for t in d.species_a]);j=np.array([look[t] for t in d.species_b]);coef=w0*x
            close(np.array([coef.sum()]),np.zeros(1),"zero centered covariance")
            perm=np.stack([rng.permutation(len(s)) for _ in range(DRAWS)])
            dr=H[perm[:,i],perm[:,j]]@coef;nulls.append(dr);sd=float(dr.std())
            if sd>1e-12:inform.append((g,len(s),len(d)))
            ginfo["null_sd"]=sd
        genrows.append(ginfo)
    info["association_genera"]=len(stats);info["r"]=None;info["genus_results"]=genrows
    if stats:
        C=np.mean(stats,axis=0);info["covariance"]=float(C[0,1]);info["r"]=ratio(C[0,1],np.sqrt(C[0,0]*C[1,1]))
    # Descriptive partial correlation on common finite mass and citation-count support.
    mats=[]
    for g,d0 in p[np.isfinite(p.mass_squared_difference)].groupby("genus"):
        if len(set(d0.species_a)|set(d0.species_b))<3 or len(d0)<3:continue
        w0=np.ones(len(d0))/len(d0) if eq else d0.pair_mass.to_numpy(float)/d0.pair_mass.sum()
        v=np.c_[d0.wing_distance,d0.prey_distance,d0.mass_squared_difference,abs(np.log(d0.reference_count_a)-np.log(d0.reference_count_b))]
        v=v-w0@v
        if min(w0@(v[:,:2]**2))<=1e-12:continue
        mats.append(v.T@(w0[:,None]*v))
    if mats:
        C=np.mean(mats,axis=0);res=C[:2,:2]-C[:2,2:]@np.linalg.pinv(C[2:,2:])@C[2:,:2];info["partial_r_mass_reference_count"]=ratio(res[0,1],np.sqrt(max(0,res[0,0]*res[1,1])));info["partial_genera"]=len(mats)
    if do_null:
        ok=len(inform)>=5 and sum(x[1] for x in inform)>=20 and sum(x[2] for x in inform)>=30 and bool(stats)
        n={"status":"SUPPORT_STOP","informative_genera":len(inform),"informative_species":sum(x[1] for x in inform),"informative_pairs":sum(x[2] for x in inform),"p_two_sided":None}
        if nulls:
            z=np.mean(nulls,axis=0);ob=info["covariance"];n.update(null_mean=float(z.mean()),null_sd=float(z.std()),null_interval=np.quantile(z,[.025,.975]).tolist())
            if ok and z.std()>1e-12:n.update(status="COMPUTED",p_two_sided=float((1+np.sum(abs(z)>=abs(ob)-1e-12))/(DRAWS+1)))
            pd.DataFrame({"covariance":z}).to_csv(OUT/"wing_primary_null.csv",index=False)
        info["null"]=n
    p.to_csv(OUT/("wing_"+tag+"_pairs.csv"),index=False)
    return info
if ref_gate:
    for tag,rows,eq,do in [("primary",p0,False,True),("min2",literature(2)[0],False,False),("equal_pair",p0,True,False)]:
        ans=wing_assoc(rows,tag,eq,do);results["wing"][tag]=ans;emit("B59F_WING",{"arm":tag,**ans})
else:results["wing"]["primary"]={"status":"SOURCE_STOP"}
# Original published dual-primer individual detections, not relative read abundance.
with zipfile.ZipFile(io.BytesIO(E["Alberdi2020_source_data.zip"])) as z:
    req(z.testzip() is None,"published supplement CRC")
    def member(n):
        h=[v for v in z.namelist() if Path(v).name==n and not v.startswith("__MACOSX")]
        req(len(h)==1,"original "+n);return z.read(h[0])
    md=csv(member("sample.info.csv"),dtype=str,keep_default_na=False)
    req(list(md.columns)==["Sample","Species","Site","Region"] and md.Sample.is_unique,"original sample key/schema")
    md["bat"]=md.Species.map(norm)
    req(md.bat.isin(tax).all() and md.Site.ne("").all() and md.Region.ne("").all(),"exact metadata")
    site_regions=md.groupby("Site").Region.nunique();bad=set(site_regions[site_regions>1].index)
    m=md.set_index("Sample")
    detections={};dna_source={}
    taxcols=["Identity","Phylum","Class","Order","Family","Genus","Species"]
    for pr in ["epp","zeale"]:
        raw=member(pr+".taxonomy.TSS.tsv")
        h=raw.splitlines()[0].decode("utf-8-sig").split("\t")
        if h[0]=="" or h[0].lower() in ["otu","id"]:h=h[1:]
        req(h[-7:]==taxcols and len(h)==len(set(h)),"exact OTU columns")
        sc=h[:-7];req(len(sc)==len(set(sc)) and set(sc)<=set(md.Sample),"exact sample columns")
        d=csv(raw,sep="\t",header=None,skiprows=1,names=["OTU"]+h,dtype=str,keep_default_na=False)
        req(d.OTU.is_unique and d.OTU.str.startswith("OTU").all(),"unique OTU identities")
        vv=d[sc].apply(pd.to_numeric,errors="coerce").to_numpy(float);req(np.isfinite(vv).all() and (vv>=0).all(),"finite positive TSS")
        ord0=d.Order.map(lambda s:oi.get(s.strip().casefold(),""))
        keep=d.Phylum.str.casefold().eq("arthropoda")&d.Class.str.casefold().eq("insecta")&ord0.ne("")&~ord0.eq("Siphonaptera")&~d.Order.str.casefold().eq("phthiraptera")&~d.Family.str.casefold().isin(["streblidae","nycteribiidae"])
        Z=np.zeros((len(sc),len(orders)),bool)
        for o,j in idx.items():Z[:,j]=(vv[(keep&ord0.eq(o)).to_numpy()]>0).any(0)
        vals={}
        for i,s in enumerate(sc):
            if Z[i].any() and m.loc[s,"Site"] not in bad:vals[s]=Z[i].astype(float)/Z[i].sum()
        detections[pr]=vals
        dna_source[pr]={"table_sha256":sha(raw),"OTUs":len(d),"sample_columns":len(sc),"insect_order_OTUs":int(keep.sum()),"valid_samples":len(vals),"valid_species":int(m.loc[list(vals),"bat"].nunique()),"sites":int(m.loc[list(vals),"Site"].nunique()),"detected_orders":int(Z.any(0).sum())}
        pd.DataFrame([{"sample":s,"bat":m.loc[s,"bat"],"site":m.loc[s,"Site"],"region":m.loc[s,"Region"],**{o:v[i] for i,o in enumerate(orders)}} for s,v in vals.items()]).to_csv(OUT/(pr+"_individual_equal_order_profiles.csv"),index=False)
    common=sorted(set(detections["epp"])&set(detections["zeale"]))
    detections["consensus"]={s:(detections["epp"][s]+detections["zeale"][s])/2 for s in common}
    paired_dist=[hell(detections["epp"][s],detections["zeale"][s]) for s in common]
    dna_source.update(metadata_rows=len(md),metadata_species=int(md.bat.nunique()),metadata_sites=int(md.Site.nunique()),metadata_regions=int(md.Region.nunique()),inconsistent_sites=sorted(bad),primer_union_samples=len(set(detections["epp"])|set(detections["zeale"])),both_valid_samples=len(common),same_sample_primer_mean_Hellinger=float(np.mean(paired_dist)) if paired_dist else None)
results["DNA_source"]=dna_source;emit("B59F_DNA_SOURCE",dna_source)
def dna_rows(v,minn,held):
    by=collections.defaultdict(list)
    for s,x in v.items():
        a=m.loc[s];by[a.bat,a.Site,a.Region].append(x)
    return [{"bat":s,"genus":tax[s][0],"unit":site,"group":site if held=="site" else region,"v":np.mean(z,axis=0),"n":len(z),"region":region} for (s,site,region),z in by.items() if len(z)>=minn]
for tag,v in detections.items():
    for minn in [3,2]:
        for held in ["site","region"]:
            name=tag+"_"+str(minn)+"_"+held;rows=dna_rows(v,minn,held)
            ans,pr=cv(rows,"dna_region" if held=="region" else "dna_site")
            ans["eligible_site_species_rows"]=len(rows);ans["eligible_samples"]=sum(r["n"] for r in rows)
            results["DNA"][name]=ans;PRED.extend([{"analysis":"DNA_"+name,**r} for r in pr]);emit("B59F_DNA",{"arm":name,**ans})
# Cross-source source-exclusion sensitivity; do not claim independence from author strings alone.
if ref_gate:
    auth=["alberdi","razgour","aizpurua","novella","aihartza","budinski","garin","ibanez","izagirre","rebelo","russo","vlaschenko","zhelyazkova","zrncic","gilbert"]
    ban1={r for r in set(D.ref)-{""} if "alberdi" in deaccent(r) or "dna metabarcoding and spatial modelling" in deaccent(r)}
    ban2={r for r in set(D.ref)-{""} if any(v in deaccent(r) for v in auth)}
    la=pd.to_numeric(D.latitude,errors="coerce");lo=pd.to_numeric(D.longitude,errors="coerce")
    ban3=set(D.loc[~np.isfinite(la)|~np.isfinite(lo)|((lo>=-12)&(lo<40)&(la>=35)&(la<72)),"ref"])
    for name,ban in [("exclude_alberdi",ban1),("exclude_authors",ban2),("exclude_authors_Europe",ban2|ban3)]:
        pp=pool([r for r in p0 if r["unit"] not in ban]);te=dna_rows(detections["consensus"],3,"site")
        pr=[]
        for r in te:
            a=predict_one(r,pp,False)
            if a is not None:pr.append(a)
        ans=aggregate_scores(pr,"dna_site");ans["excluded_citation_strings"]=len(ban);ans["eligible_DNA_rows"]=len(te);ans["literature_profiles"]=len(pp)
        results["external"][name]=ans;PRED.extend([{"analysis":"external_"+name,**r} for r in pr]);emit("B59F_EXTERNAL",{"arm":name,**ans})
else:results["external"]["primary"]={"status":"SOURCE_STOP"}
pd.DataFrame(PRED).to_csv(OUT/"held_predictions.csv.gz",index=False,compression={"method":"gzip","mtime":0})
if ref_gate:
    pd.DataFrame([{**r,"v":r["v"].tolist()} for r in p0]).to_csv(OUT/"qualified_reference_species_profiles.csv",index=False)
save(OUT/"result.json",results)
print("B59F_DONE",flush=True)
