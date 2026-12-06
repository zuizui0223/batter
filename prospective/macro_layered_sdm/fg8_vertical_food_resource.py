"""FG8: source-pinned guild food-plant stature; no bat outcomes."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
import pyreadr
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,indent=2,allow_nan=False,default=lambda v:v.item() if hasattr(v,"item") else str(v))
def arc(p,pin):
    b=p.read_bytes();req(sha(b)==pin,p.name+" SHA256")
    z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,p.name+" CRC");return z
def mem(z,s):
    q=[n for n in z.namelist() if Path(n).name==s];req(len(q)==1,"unique member "+s);return z.read(q[0])
def csv(z,s,**kwargs):return pd.read_csv(io.BytesIO(mem(z,s)),**kwargs)
def norm(s):return " ".join(str(s).strip().casefold().replace("_"," ").split())
def ident(s):return str(s).strip().removesuffix(".0")
def strict(s):return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s)) and s.split()[1] not in {"sp","spp","indet","cf","aff","unknown"}
def flag(s):return str(s).strip().casefold() in {"true","1","t","yes"}
C=["artibeus obscurus","artibeus lituratus","chiroderma villosum"];U=["rhinophylla pumilio","carollia perspicillata","carollia brevicauda","sturnira tildae"]
S=C+U;G={s:"canopy" if s in C else "understory" for s in S};genera={s:s.split()[0] for s in S}
frames={"core":["79","80","82","83","84"],"broad":["79","80","82","83","84","85"]}
PINS={"fg6_frozen_inputs.zip":"f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e","gift.zip":"9869365a75a854b42265958207c8b5389a7090ec029f4fe9ae6af5af7335bb1b","tallo.zip":"52f25e901028c8573940428467de2d219ee94cd87f021f577347df63c4ac2a07","b60b.zip":"004d2849b065993a63db2d1475566ce0d856487942498ffbca00c294e9df73eb","b60e.zip":"f75b6438266d5a3b4998bc78db1251df66c64338b431b513a7aaaa38128fa607"}
F=arc(Path(__file__).with_name("fg6_frozen_inputs.zip"),PINS["fg6_frozen_inputs.zip"])
print("FG8_FROZEN_MEMBERS",F.namelist(),flush=True)
food=csv(F,"external_food_sets.csv",dtype=str,keep_default_na=False)
food=food[food.arm=="expanded7"].copy();food.accepted_id=food.accepted_id.map(ident)
req(set(food.bat)==set(S) and not food.duplicated(["frame","level2","bat","accepted_id"]).any(),"fixed food keys")
native=csv(F,"native_areas.csv",dtype=str,keep_default_na=False);native.accepted_id=native.accepted_id.map(ident)
ids=set(food.accepted_id);native=native[native.accepted_id.isin(ids)]
req(set(native.accepted_id)==ids,"all food IDs native")
# Use only area support, not bat outcomes or response file.
D=pd.read_csv(Path(__file__).with_name("fg6_results")/"area_predictors.csv",dtype={"area":str,"level2":str},usecols=["area","level2","parent_n"])
req(len(D)==63 and D.area.is_unique,"fixed area census")
A={p:set(q.area) for p,q in native.groupby("accepted_id")}
# Exact original WCVP accepted identity.
p=ROOT/"wcvp_names.rda";req(sha(p.read_bytes())=="162f17d95d59fb1f36dbb8b2b123c65f6286db6f41a75cbc9126c69227180aad","WCVP names pin")
N=pyreadr.read_r(str(p))["wcvp_names"];req(len(N)==1448984,"WCVP name census")
N=N[N.taxon_status.astype(str).str.casefold().eq("accepted")&N.taxon_rank.astype(str).str.casefold().eq("species")].copy()
N["id"]=N.plant_name_id.map(ident);N["name_key"]=N.taxon_name.map(norm)
W=N[N.id.isin(ids)].copy();req(len(W)==len(ids) and W.id.is_unique,"all food accepted species IDs")
counts=N.name_key.value_counts();W["unique_name"]=W.name_key.map(counts).eq(1)&W.name_key.map(strict)
W=W[["id","name_key","taxon_name","taxon_authors","family","lifeform_description","unique_name"]].copy()
# Conservative exact vocabulary; mixed labels are unknown rather than guessing.
def life(s):
    t=norm(s)
    if t=="tree":return "tree"
    if t in {"shrub","herb","climber","epiphyte","liana","vine","subshrub","herbaceous","annual","perennial herb","annual herb","biennial herb","perennial herbaceous","woody climber","hemiepiphyte"}:return "non_tree"
    return "unknown"
W["life_class"]=W.lifeform_description.map(life)
nameid={r.name_key:r.id for r in W.itertuples() if r.unique_name};del N
# Original GIFT raw pages; strict exact accepted-name join without previous alias propagation.
Z=arc(ROOT/"gift.zip",PINS["gift.zip"]);meta=pd.DataFrame(json.loads(mem(Z,"metadata.json")))
h=meta[meta.Lvl3.astype(str).eq("1.6.2")];req(len(h)==1 and h.Trait2.iloc[0]=="Plant_height_max" and h.Units.iloc[0]=="m" and h.type.iloc[0]=="numeric","height metadata")
T=pd.DataFrame(sum([json.loads(Z.read(n)) for n in Z.namelist() if re.fullmatch(r"height_\d+\.json",Path(n).name)],[]))
req(len(T)==70367 and T.work_ID.astype(str).is_unique,"GIFT trait census")
T.work_ID=T.work_ID.astype(str);T["height_m"]=pd.to_numeric(T.trait_value,errors="coerce")
rs=[];allids=set()
for n in Z.namelist():
    if not re.fullmatch(r"species_\d+\.json",Path(n).name):continue
    q=pd.DataFrame(json.loads(Z.read(n)))
    if q.empty:continue
    q.work_ID=q.work_ID.astype(str);req(q.work_ID.is_unique and not set(q.work_ID)&allids,"unique GIFT names")
    allids.update(q.work_ID);q["name_key"]=q.work_species.map(norm);rs.append(q[q.name_key.isin(nameid)].copy())
req(len(allids)==372098 and set(T.work_ID)<=allids,"GIFT species census")
P=pd.concat(rs,ignore_index=True);P["id"]=P.name_key.map(nameid)
# Count all work_IDs, before conditioning on height presence.
dup=set(P.loc[P.id.duplicated(False),"id"])
M=P.merge(T,on="work_ID",how="left",validate="one_to_one")
M.to_csv(OUT/"gift_exact_candidates.csv",index=False)
Q=M[~M.id.isin(dup)&np.isfinite(M.height_m)&M.height_m.gt(0)].copy()
req(Q.id.is_unique,"unique known GIFT ID")
W=W.merge(Q[["id","work_ID","work_species","work_author","height_m","n","coeff_var","references"]],on="id",how="left",validate="one_to_one")
W.to_csv(OUT/"plant_trait_ledger.csv",index=False)
known={r.id:float(r.height_m) for r in W.itertuples() if np.isfinite(r.height_m)}
family=dict(zip(W.id,W.family.astype(str)));lifeclass=dict(zip(W.id,W.life_class))
# Tallo local native trees, exact accepted-name support and >=5 individuals per plant/area.
Z=arc(ROOT/"tallo.zip",PINS["tallo.zip"])
T=pd.read_csv(io.BytesIO(mem(Z,"tallo_resource_heights.csv.gz")),compression="gzip",dtype={"accepted_id":str,"area":str})
T.accepted_id=T.accepted_id.map(ident)
T=T[T.accepted_id.isin(ids)&T.exact_accepted.map(flag)&T.native_area_documented.map(flag)&T.height_outlier.eq("N")&pd.to_numeric(T.height_m,errors="coerce").gt(0)].copy()
req(not T.tree_id.duplicated().any(),"unique Tallo trees")
ta=T.groupby(["accepted_id","area"]).height_m.agg(["size","median"]).reset_index();ta.to_csv(OUT/"tallo_local_support.csv",index=False)
local={(r.accepted_id,r.area):float(r.median) for r in ta.itertuples() if r.size>=5}
# Direct crop position data: inventory only, no transcontinental height assignment.
Z=arc(ROOT/"b60b.zip",PINS["b60b.zip"]);B=csv(Z,"crop_height_table_text_agreement.csv",dtype=str,keep_default_na=False)
B=B[B.strict_name.map(flag)].copy();B["id"]=B.plant.map(norm).map(nameid)
Z=arc(ROOT/"b60e.zip",PINS["b60e.zip"]);E=csv(Z,"ripe_plant_audit.csv",dtype=str,keep_default_na=False)
E=E[E.strict_binomial.map(flag)&E.primary.map(flag)&~E.above_plant.map(flag)].copy();E["id"]=E.taxon.map(norm).map(nameid)
B[B.id.notna()].to_csv(OUT/"direct_borneo_matches.csv",index=False);E[E.id.notna()].to_csv(OUT/"direct_png_matches.csv",index=False)
direct={"Borneo":{"source_exact_taxa":int(B.plant.nunique()),"food_ids":sorted(set(B.id.dropna())),"matched_rows":int(B.id.notna().sum())},"PNG":{"source_exact_taxa":int(E.taxon.nunique()),"food_ids":sorted(set(E.id.dropna())),"matched_rows":int(E.id.notna().sum())},"same_realm_sources":0,"status":"DIRECT_FRUIT_HEIGHT_SUPPORT_STOP"}
def mean(x):return float(np.mean(x))
def eligible(n,k):return n>0 and k>=3 and 2*k>=n
def summary_vals(vals):
    if len(vals)==0:return None
    return mean(vals)
records=[];full=[];areas=[];family_rows=[]
for f,folds in frames.items():
    for fold in folds:
        p=food[(food.frame==f)&(food.level2==fold)]
        sets={s:set(p.loc[p.bat==s,"accepted_id"]) for s in S};req(all(len(v)>0 for v in sets.values()),"all species lists")
        for s,v in sets.items():
            k=v&set(known);l={i for i in v if lifeclass[i]!="unknown"}
            full.append({"frame":f,"fold":fold,"bat":s,"guild":G[s],"n":len(v),"n_height":len(k),"height_coverage":len(k)/len(v),"height_pass":eligible(len(v),len(k)),"log_height":summary_vals([np.log(known[i]) for i in sorted(k)]) if eligible(len(v),len(k)) else None,"n_life":len(l),"life_coverage":len(l)/len(v),"life_pass":eligible(len(v),len(l)),"tree_fraction":summary_vals([lifeclass[i]=="tree" for i in sorted(l)]) if eligible(len(v),len(l)) else None})
        for area in sorted(D.loc[D.level2==fold,"area"]):
            v={s:{i for i in sets[s] if area in A[i]} for s in S}
            k={s:v[s]&set(known) for s in S}
            l={s:{i for i in v[s] if lifeclass[i]!="unknown"} for s in S}
            t={s:{i for i in v[s] if (i,area) in local} for s in S}
            # Same-source matched height species; family centroid from unique plant union.
            admitted=[s for s in S if eligible(len(v[s]),len(k[s]))]
            union=set().union(*(k[s] for s in admitted))
            fams={family[i] for i in union};centroid={a:mean([np.log(known[i]) for i in sorted(union) if family[i]==a]) for a in fams}
            fs={g:set().union(*(k[s] for s in admitted if G[s]==g)) for g in ["canopy","understory"]}
            common=set(family[i] for i in fs["canopy"])&set(family[i] for i in fs["understory"])
            shared={a for a in common if all(len([i for i in fs[g] if family[i]==a])>=2 for g in fs)}
            for s in S:
                hh=eligible(len(v[s]),len(k[s]));ll=eligible(len(v[s]),len(l[s]));tt=eligible(len(v[s]),len(t[s]))
                z={"frame":f,"fold":fold,"area":area,"bat":s,"guild":G[s],"genus":genera[s],"n_native":len(v[s]),"height_n":len(k[s]),"life_n":len(l[s]),"tallo_n":len(t[s]),"height_pass":hh,"life_pass":ll,"tallo_pass":tt,"native_ids":";".join(sorted(v[s])),"missing_height_ids":";".join(sorted(v[s]-k[s]))}
                z.update(log_height=summary_vals([np.log(known[i]) for i in sorted(k[s])]) if hh else None,
                         family_centroid=summary_vals([centroid[family[i]] for i in sorted(k[s])]) if hh else None,
                         family_residual=summary_vals([np.log(known[i])-centroid[family[i]] for i in sorted(k[s])]) if hh else None,
                         tree_fraction=summary_vals([lifeclass[i]=="tree" for i in sorted(l[s])]) if ll else None,
                         tallo_log_height=summary_vals([np.log(local[(i,area)]) for i in sorted(t[s])]) if tt else None)
                if hh:req(abs(z["log_height"]-z["family_centroid"]-z["family_residual"])<1e-12,"family closure")
                records.append(z)
            # Common family-only contrast; use equal species within guild with known >=1 within-family plant.
            for a in sorted(shared):
                u={g:[mean([np.log(known[i]) for i in sorted(k[s]) if family[i]==a]) for s in admitted if G[s]==g and any(family[i]==a for i in k[s])] for g in fs}
                family_rows.append({"frame":f,"fold":fold,"area":area,"family":a,"canopy_taxa":len([i for i in fs["canopy"] if family[i]==a]),"understory_taxa":len([i for i in fs["understory"] if family[i]==a]),"contrast":mean(u["canopy"])-mean(u["understory"]),"eligible_area":len(shared)>=2})
            areas.append({"frame":f,"fold":fold,"area":area,"known_unique":len(union),"common_families":len(common),"shared_families_two_taxa_each":len(shared),"known_taxa_in_common":len([i for i in union if family[i] in common])})
r=pd.DataFrame(records);r.to_csv(OUT/"species_area_trait_support.csv",index=False)
pd.DataFrame(full).to_csv(OUT/"fold_food_list_support.csv",index=False)
pd.DataFrame(areas).to_csv(OUT/"area_family_support.csv",index=False)
pd.DataFrame(family_rows,columns=["frame","fold","area","family","canopy_taxa","understory_taxa","contrast","eligible_area"]).to_csv(OUT/"common_family_contrasts.csv",index=False)
# Fixed paired rows for primary and all secondary measures. No bat mapped responses opened.
def aggregate(z,col,weight,omit=None,fixed_areas=None):
    res=[]
    for (f,fold,area),a in z.groupby(["frame","fold","area"]):
        if fixed_areas is not None and (f,fold,area) not in fixed_areas:continue
        a=a[a[col].notna()].copy()
        if omit:a=a[a.genus!=omit]
        n={g:a[a.guild==g].bat.nunique() for g in ["canopy","understory"]}
        ng={g:a[a.guild==g].genus.nunique() for g in n}
        # Subsets are reporting deletions; one remaining genus allowed, not independent replication.
        if omit is None:
            if min(n.values())<2 or min(ng.values())<2:continue
        elif min(n.values())<1:continue
        def m(g):
            q=a[a.guild==g];return float(q[col].mean() if weight=="species" else q.groupby("genus")[col].mean().mean())
        res.append({"frame":f,"fold":fold,"area":area,"endpoint":col,"weight":weight,"omit":omit or "none","canopy":m("canopy"),"understory":m("understory"),"contrast":m("canopy")-m("understory"),"canopy_bats":int(n["canopy"]),"understory_bats":int(n["understory"]),"canopy_genera":int(ng["canopy"]),"understory_genera":int(ng["understory"])})
    return res
paired=aggregate(r,"log_height","species")
key={(a["frame"],a["fold"],a["area"]) for a in paired}
ar=paired[:]
for col in ["log_height","family_centroid","family_residual","tree_fraction","tallo_log_height"]:
    for weight in ["species","genus"]:
        if col!="log_height" or weight!="species":ar+=aggregate(r,col,weight)
        if col in {"log_height","family_centroid","family_residual"}:
            for omit in sorted(set(genera.values())):ar+=aggregate(r,col,weight,omit,key)
R=pd.DataFrame(ar);R.to_csv(OUT/"paired_area_contrasts.csv",index=False)
def summarize(vals):
    rr={}
    for f in frames:
        a=vals[vals.frame==f];v=a.groupby("fold").contrast.mean()
        n=len(v);z=v.to_numpy(float);loo=[mean(np.delete(z,i)) for i in range(n)] if n>=2 else []
        total=24 if f=="core" else 29
        support=n>=4 and len(a)*2>=total
        rr[f]={"areas":len(a),"held_total":total,"folds":n,"fold_gains":v.to_dict(),"mean_contrast":mean(z) if n else None,"positive_folds":int((z>0).sum()),"loo_min":min(loo) if loo else None,"loo_max":max(loo) if loo else None,"support":bool(support),"pass":bool(support and mean(z)>0 and (z>0).sum()*3>=2*n and min(loo)>0)}
    return rr
summ={}
for (col,w,omit),a in R.groupby(["endpoint","weight","omit"]):summ[col+"|"+w+"|"+omit]=summarize(a)
# Paired-area decomposition checks (same keys and weights).
base=R[R.omit=="none"];q=base[base.endpoint.isin(["log_height","family_centroid","family_residual"])].pivot(index=["frame","fold","area","weight"],columns="endpoint",values="contrast")
req(not q.isna().any().any() and np.max(np.abs(q.log_height-q.family_centroid-q.family_residual))<1e-12,"paired decomposition closure")
# common family diagnostic on distinct support; no pairing to main if not supported.
fc=pd.DataFrame(family_rows,columns=["frame","fold","area","family","canopy_taxa","understory_taxa","contrast","eligible_area"])
cf=fc[fc.eligible_area==True].groupby(["frame","fold","area"],as_index=False).contrast.mean()
summ["common_family_only|family_equal|none"]=summarize(cf)
full=pd.DataFrame(full)
# full list summaries are not geography; all folds with supported >=2 spp and >=2 genera per guild.
fl=[]
for (f,fold),a in full.groupby(["frame","fold"]):
    a=a[a.height_pass]
    if all(a[a.guild==g].bat.nunique()>=2 and a[a.guild==g].bat.str.split().str[0].nunique()>=2 for g in ["canopy","understory"]):
        fl.append({"frame":f,"fold":fold,"contrast":float(a[a.guild=="canopy"].log_height.mean()-a[a.guild=="understory"].log_height.mean())})
pd.DataFrame(fl).to_csv(OUT/"full_list_height_contrasts.csv",index=False)
result={"stage":"FG8","source_pins":PINS,"food_unique_plant_ids":len(ids),"gift_exact_unique_heights":len(known),"gift_ambiguous_ids":sorted(dup),"wcvp_unique_names":int(W.unique_name.sum()),"lifeform_raw_counts":W.lifeform_description.fillna("").value_counts().to_dict(),"lifeform_class_counts":W.life_class.value_counts().to_dict(),"tallo_exact_native_trees":len(T),"tallo_local_id_area_ge5":len(local),"direct_crop_source_census":direct,"full_list_support":full.groupby(["frame","guild"]).height_pass.agg(["sum","size"]).reset_index().to_dict("records"),"full_list_height_contrasts":fl,"paired":summ,"no_bat_responses_read":True,"limits":"Vegetative stature, life form and local tree-only measures are separate proxies. Native area presence not fruit abundance/height; incomplete known plants and nonindependent guilds; actual fruit height gate stopped. No p values."}
(OUT/"result.json").write_text(dump(result)+"\n")
print("FG8_RESULT",dump(result),flush=True)
