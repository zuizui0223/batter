"""B62B: exact fixed-budget deletion on pinned B62A graphs; no trait fit."""
import hashlib,io,json,sys,zipfile,math,itertools
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def dump(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))
def load(n,p):
    b=(ROOT/n).read_bytes();req(sha(b)==p,n+" hash");z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,n+" CRC");return z
def member(z,n):
    a=[v for v in z.namelist() if v.endswith(n)];req(len(a)==1,n+" unique");return z.read(a[0])
def csv(z,n,**kw):return pd.read_csv(io.BytesIO(member(z,n)),**kw)
def boolv(s):
    a=s.astype(str).str.casefold();req(a.isin(["true","false"]).all(),"boolean");return a.eq("true")
Z=load("b62a.zip","87465494d8a994bbd929f15b4af7d5c75cb61658e72e5be07dc5819a92f08dd6")
D=csv(Z,"cell_resource_loss_scenarios.csv",dtype={"group":str,"area":str})
P=csv(Z,"cell_patterns.csv",dtype={"group":str,"area":str})
E=csv(Z,"area_bat_resource_edges.csv",dtype=str,keep_default_na=False)
req(not D.duplicated(["lineage","parent_id"]).any() and P.pattern_id.is_unique and not E.duplicated(["lineage","group","area","bat","plant_id"]).any(),"unique support")
req(len(D)==4242 and len(D[D.local_bats>=2])==3137,"exact cohort")
E["native_present"]=boolv(E.native_present)
lists={}
for key,t in E.groupby(["lineage","group","area","bat"],sort=False):
    lists[key]=(set(t.plant_id),set(t.loc[t.native_present,"plant_id"]))
def combprob(m,k,d):
    req(0<=k<=m and 0<=d<=m,"comb support")
    return math.comb(k,d)/math.comb(m,d) if d<=k else 0.
def scenarios(sets,k):
    n=len(sets);deg=Counter(v for s in sets for v in s);m=len(deg)
    req(1<=k<=m and all(sets),"budget")
    cut=sorted(deg.values(),reverse=True)[k-1]
    high={v for v,a in deg.items() if a>cut};tie={v for v,a in deg.items() if a==cut}
    t=k-len(high);req(1<=t<=len(tie),"tie cutoff")
    rnd=[];hub=[];link=[]
    for s in sets:
        rnd.append(combprob(m,k,len(s)))
        hub.append(combprob(len(tie),t,len(s&tie)) if s<=high|tie else 0.)
        link.append((len(s&high)+len(s&tie)*t/len(tie))/len(s))
    return {"random_loss":float(np.mean(rnd)),"hub_loss":float(np.mean(hub)),"random_link_loss":k/m,"hub_link_loss":float(np.mean(link))}
def enum(sets,k):
    deg=Counter(v for s in sets for v in s);ids=sorted(deg)
    a=list(itertools.combinations(ids,k));scores=np.array([sum(deg[v] for v in s) for s in a])
    loss=np.array([np.mean([u<=set(s) for u in sets]) for s in a]);links=np.array([np.mean([len(u&set(s))/len(u) for u in sets]) for s in a])
    top=scores==scores.max()
    return {"random_loss":float(loss.mean()),"hub_loss":float(loss[top].mean()),"random_link_loss":float(links.mean()),"hub_link_loss":float(links[top].mean())}
for S in [[{1},{1}],[{1},{2}],[{1,2},{2,3},{3}],[{1,2,3},{2,3,4},{4,5}]]:
    for k in range(1,len(set.union(*S))+1):
        a,b=scenarios(S,k),enum(S,k);req(all(abs(a[t]-b[t])<1e-12 for t in a),"synthetic enum")
def bernoulli(S):
    prob=np.array([.5**len(s) for s in S])
    U=np.array([[len(a|b) for b in S] for a in S])
    cov=.5**U-np.outer(prob,prob);return float(prob.mean()),float(cov.mean())
def private(S):
    a=Counter(v for s in S for v in s);return sum(d==1 for d in a.values())/len(a)
# Plant accepted names from exact WCVP IDs. Conflicting mappings are fatal.
N=load("b58f.zip","467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e")
O=load("b59b.zip","dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90")
lookup={}
for tag,z,f in [("new_world",N,"plant_name_resolution.csv"),("old_world",O,"plant_resolution.csv")]:
    v=csv(z,f,dtype=str,keep_default_na=False);v=v[v.accepted_id.ne("")&v.accepted_name.ne("")]
    for k,q in v.groupby("accepted_id"):
        req(q.accepted_name.nunique()==1,"accepted plant name conflict");lookup[tag,k]=q.accepted_name.iloc[0]
grouped={k:t for k,t in D.groupby("pattern_id")}
rows=[];graphs={};enum_count=0
for q in P.itertuples(index=False):
    tag,g,area=q.lineage,q.group,q.area
    species=q.species.split("|");key=q.pattern_id;d=grouped[key]
    req(len(d)==q.cells and d.lineage.eq(tag).all() and d.area.eq(area).all(),"pattern support")
    full,loc=zip(*(lists[tag,g,area,s] for s in species));req(all(loc) and all(a<=b for a,b in zip(loc,full)),"local resource subset")
    req(d.local_bats.eq(len(loc)).all() and len(set.union(*loc))==q.local_plants,"pattern resource identity")
    deg=Counter(v for s in loc for v in s);sing=Counter(next(iter(s)) for s in loc if len(s)==1);m=len(deg);n=len(loc)
    for tag2,S in [("local",loc),("full",full)]:
        a,b=bernoulli(S);req(np.allclose(d[tag2+"_mean_loss_50"],a,atol=1e-12,rtol=0) and np.allclose(d[tag2+"_variance_50"],b,atol=1e-12,rtol=0),"B62A probability replay")
        req(np.allclose(d[tag2+"_mean_breadth"],np.mean([len(s) for s in S]),atol=1e-12,rtol=0),"B62A breadth replay")
    worst=max(sing.values(),default=0)/n
    req(np.allclose(d.local_worst_one_plant_loss,worst,atol=1e-12,rtol=0) and np.allclose(d.local_single_resource_fraction,sum(sing.values())/n,atol=1e-12,rtol=0),"B62A singleton replay")
    z={"pattern_id":key,"lineage":tag,"group":g,"area":area,"bats":n,"plants":m,"cells":q.cells,"local_private_plant_fraction_corrected":private(loc),"full_private_plant_fraction_corrected":private(full),"worst_one":worst,"has_singleton":bool(sing),"singleton_is_max_degree":any(deg[v]==max(deg.values()) for v in sing),"fraction_critical_plants_at_max_degree":sum(deg[v]==max(deg.values()) for v in sing)/len(sing) if sing else 0.}
    for lab,k in [("one",1),("25",math.ceil(.25*m)),("50",math.ceil(.5*m)),("75",math.ceil(.75*m))]:
        a=scenarios(loc,k);z["budget_"+lab]=k/m
        for k2,x in a.items():z[k2+"_"+lab]=x
        z["delta_loss_"+lab]=a["hub_loss"]-a["random_loss"];z["delta_link_loss_"+lab]=a["hub_link_loss"]-a["random_link_loss"]
        if m<=10 and enum_count<160:
            b=enum(loc,k);req(all(abs(a[t]-b[t])<1e-12 for t in a),"observed exact enumeration");enum_count+=1
    req(z["hub_loss_one"]<=worst+1e-12 and z["random_loss_one"]<=worst+1e-12,"single loss bound")
    rows.append(z);graphs[key]=(species,deg,sing)
P2=pd.DataFrame(rows);req(len(P2)==len(P),"all patterns")
P2.to_csv(OUT/"pattern_fixed_budget.csv",index=False)
T=D[["lineage","group","area","parent_id","pattern_id","local_bats"]].merge(P2.drop(columns=["lineage","group","area","cells"]),on="pattern_id",validate="many_to_one")
req((T.local_bats==T.bats).all(),"cell roster")
T.to_csv(OUT/"cell_fixed_budget.csv",index=False)
def weights(q):
    w=np.zeros(len(q))
    for _,a in q.groupby("group"):
        for _,v in a.groupby("area"):w[v.index]=1/len(v)/a.area.nunique()/q.group.nunique()
    req(abs(w.sum()-1)<1e-10,"weights");return w
cols=[c for c in P2 if c.startswith(("local_private_","full_private_","worst_","budget_","random_","hub_","delta_"))]
def summary(q,equal=False):
    q=q.reset_index(drop=True);w=np.full(len(q),1/len(q)) if equal else weights(q)
    r={k:float(w@q[k].to_numpy(float)) for k in cols}
    h=q.has_singleton.to_numpy(bool);r["singleton_cell_weight"]=float(w@h)
    r["critical_at_hub_given_singleton_cell"]=float(w@q.singleton_is_max_degree.to_numpy(bool)/(w@h)) if w@h else None
    for lab in ["one","25","50","75"]:
        a=q["delta_loss_"+lab].to_numpy(float);r["hub_higher_cell_fraction_"+lab]=float(w@(a>1e-12));r["hub_lower_cell_fraction_"+lab]=float(w@(a< -1e-12));r["hub_equal_cell_fraction_"+lab]=float(w@(abs(a)<=1e-12))
    return {"cells":len(q),"areas":q.area.nunique(),"groups":q.group.nunique(),"mean":r}
out={"stage":"B62B","effect_fitting":False,"prior_cell_probability_replay":len(T),"observed_enum_checks":enum_count,"lineages":{}}
ident=[]
primary=T[T.bats>=2]
for tag,q in primary.groupby("lineage"):
    q=q.reset_index(drop=True);w=weights(q);q["w"]=w
    bypat=q.groupby("pattern_id").w.sum();r=summary(q)
    r["cell_equal"]=summary(q,True)["mean"];r["leave_group"]=[{"group":g,**{k:v for k,v in summary(q[q.group!=g])["mean"].items() if k in ["delta_loss_50","delta_link_loss_50"]}} for g in sorted(q.group.unique())]
    # One globally specified plant deletion: average local complete documented portfolio loss,
    # plant not present => zero. Maintain different meaning from per-cell maximum.
    obj=defaultdict(lambda:{"weight_loss":0.,"plant_present_weight":0.,"areas":set(),"bats":set(),"cells":0})
    for key,wt in bypat.items():
        p=P2.set_index("pattern_id").loc[key];species,deg,sing=graphs[key]
        for v,n in deg.items():
            obj[v]["plant_present_weight"]+=wt
            if v in sing:
                o=obj[v];o["weight_loss"]+=wt*sing[v]/len(species);o["areas"].add(p.area);o["cells"]+=int(p.cells)
                for s in species:
                    if lists[tag,p.group,p.area,s][1]=={v}:o["bats"].add(s)
    vals=[]
    for v,x in obj.items():
        req((tag,v) in lookup,"exact WCVP id")
        vals.append({"lineage":tag,"plant_id":v,"accepted_name":lookup[tag,v],"weighted_complete_loss_if_removed":x["weight_loss"],"present_cell_weight":x["plant_present_weight"],"sole_resource_areas":len(x["areas"]),"sole_resource_bats":len(x["bats"]),"sole_resource_bat_names":"|".join(sorted(x["bats"])),"sole_resource_cells":x["cells"]})
    vals=sorted(vals,key=lambda x:(-x["weighted_complete_loss_if_removed"],x["plant_id"]))
    # Sum of losses over individually removed plants = mean fraction of singleton portfolios.
    singleton_mean=sum(bypat[k]*sum(graphs[k][2].values())/len(graphs[k][0]) for k in bypat.index)
    req(abs(sum(x["weighted_complete_loss_if_removed"] for x in vals)-singleton_mean)<1e-12,"singleton identity decomposition")
    ident.extend(vals);r["critical_plant_count"]=sum(v["weighted_complete_loss_if_removed"]>0 for v in vals);r["top_critical_plants"]=[v for v in vals if v["weighted_complete_loss_if_removed"]>0][:5]
    r["all_positive"]=summary(T[T.lineage==tag]);out["lineages"][tag]=r
pd.DataFrame(ident).to_csv(OUT/"plant_single_loss_identity.csv",index=False)
out["limits"]="Exact hypothetical fixed-budget deletions of documented potential native resources. No actual feeding, plant abundance, persistence, local plant extinction, dietary switching or ecological causal inference. Coverage inherited from B62A. No p values."
(OUT/"result.json").write_text(dump(out));print("B62B_RESULT",dump(out),flush=True)
