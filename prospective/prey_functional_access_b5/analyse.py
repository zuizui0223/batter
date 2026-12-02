"""B5 documented prey-set comparison and processed diet support; fixed gates."""
import sys, io, json, hashlib, zipfile, itertools, re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get, checksum

ROOT=Path(__file__).resolve().parents[1]/"macro_community_fd/european_response_partition"
OUT=Path("prey-b5-analysis")
PURL="https://zenodo.org/records/7821119/files/TuneuCorral%20etal%202023_BatPest_1.0.1.csv?download=1"
PSHA="c8d1ca8b796c1e77ed84b41c4eedd76c9026e10e6fd0ad554e15602f7df9bd31"
AURL="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-020-14961-2/MediaObjects/41467_2020_14961_MOESM4_ESM.zip"
APINS={"epp.taxonomy.TSS.tsv":"65c9ba2e392afef54c9416393c2aa649ee4e384f20ca186948c69b61ea96c8ee","zeale.taxonomy.TSS.tsv":"7f505b602d212114a4d1b0cc0a7ee3f60683a4619a1bd0b57ca6eb32cf3997b5","sample.info.csv":"81fc6cf251cb451c75ba550a36c9156e6705d0f1813dff41be18b8798fc0ae99"}
EURL="https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip"
EPINS={"micro":"30b1d67ce2821c63ac8c74bc5efcfcc9a543e1cfa2efcffef8313113ef7e01a2","macro":"a9a5f5ac7862ae9a9bc4ac1e8dbd8bc61440a701211b0545475468c70aa1cced"}
GUILDS={"Eptesicus serotinus":"EA","Myotis daubentonii":"ET","Myotis emarginatus":"NG","Myotis myotis":"NG","Myotis nattereri":"NG","Nyctalus leisleri":"OA","Nyctalus noctula":"OA","Pipistrellus kuhlii":"EA","Pipistrellus nathusii":"EA","Plecotus auritus":"NG","Rhinolophus ferrumequinum":"NF","Rhinolophus hipposideros":"NF"}
def read(url,pin=None):
    b,_,_=get(url)
    if pin is not None:assert hashlib.sha256(b).hexdigest()==pin, "source hash mismatch"
    return b
def moth_names():
    out=set()
    with zipfile.ZipFile(io.BytesIO(read(EURL))) as z:
        for k,h in EPINS.items():
            p="data/"+k+"moth_traits_landspaes_2023.csv";assert z.getinfo(p).file_size<1000000
            b=z.read(p);assert hashlib.sha256(b).hexdigest()==h
            out.update(pd.read_csv(io.BytesIO(b),encoding="cp1252",dtype=str).Scientific_name.str.strip())
    assert len(out)==1013
    return out
def roster():
    p=pd.read_csv(ROOT/"eu/results/point.csv")
    r=p[p.axis.eq("r50")].set_index("species").estimate
    assert len(r)==14 and r.index.is_unique
    tr=pd.read_csv(ROOT/"traits/traits.csv").merge(pd.read_csv(ROOT/"sensory_wing/free_flight.csv"),on="species",validate="one_to_one").set_index("species").loc[r.index]
    a=np.log(tr[["AR","WL","peak_khz","duration_ms"]].to_numpy(float))
    a=(a-a.mean(0))/a.std(0)
    return r,{k:v for k,v in zip(r.index,a)}
def is_name(s):return bool(re.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",s)) and not s.endswith((" sp"," spp"," cf"," aff"))
def regression(d,cols):
    if len(d)<len(cols)+2:return None
    w=1/d.groupby("reference").reference.transform("size").to_numpy(float)
    X=np.column_stack([np.ones(len(d)),d[cols].to_numpy(float)])
    if np.linalg.matrix_rank(X)<X.shape[1]:return None
    b=np.linalg.lstsq(X*np.sqrt(w[:,None]),d.r50_distance.to_numpy()*np.sqrt(w),rcond=None)[0]
    return dict(zip(["intercept"]+cols,map(float,b)))
def pest():
    b=read(PURL,PSHA)
    d=pd.read_csv(io.StringIO(b.decode("cp1252")),skiprows=1,sep=None,engine="python",dtype=str).fillna("")
    cols=["Pest Order","Pest genus","Pest species","Bat genus","Bat species","Country","Method","Habitat type","Reference"]
    assert list(d.columns)==cols and len(d)==2308
    d=d.apply(lambda c:c.str.strip())
    d["predator"]=d["Bat genus"]+" "+d["Bat species"];d["prey"]=d["Pest genus"]+" "+d["Pest species"]
    r,z=roster();moths=moth_names()
    q=d[d.predator.isin(r.index)&d.prey.map(is_name)&d.Reference.ne("")].copy()
    counts=[]
    for p in r.index:
        v=q[q.predator.eq(p)];l=v[v["Pest Order"].eq("Lepidoptera")]
        counts.append({"predator":p,"all_links":len(v),"references":int(v.Reference.nunique()),"all_named_prey":int(v.prey.nunique()),"moth_names":int(l.prey.nunique()),"moth_trait_matches":int(l.loc[l.prey.isin(moths),"prey"].nunique())})
    result={"source":checksum(b),"rows":len(d),"roster_counts":counts,"methods":d.Method.value_counts().to_dict(),"cohorts":{}}
    for label,v in [("lepidoptera",q[q["Pest Order"].eq("Lepidoptera")]),("all_named",q),("DNA_lepidoptera",q[q["Pest Order"].eq("Lepidoptera")&q.Method.eq("DNA extraction from faeces")])]:
        pairs=[];refs=[]
        for ref,h in v.groupby("Reference"):
            sets={p:set(g.prey) for p,g in h.groupby("predator")}
            refs.append({"reference":ref,"predator_prey_counts":{p:len(s) for p,s in sets.items()}})
            usable=sorted(p for p,s in sets.items() if len(s)>=5 and p in GUILDS)
            for a,c in itertools.combinations(usable,2):
                A,B=sets[a],sets[c];pair={"reference":ref,"a":a,"b":c,"n_a":len(A),"n_b":len(B),"shared":len(A&B),"union":len(A|B),"diet_distance":1-len(A&B)/len(A|B)}
                pairs.append(pair)
        species={p for row in pairs for p in (row["a"],row["b"])}
        genera={p.split()[0] for p in species};guilds={GUILDS[p] for p in species}
        nref=len({x["reference"] for x in pairs});unique=len({(x["a"],x["b"]) for x in pairs})
        gate=len(species)>=6 and len(genera)>=3 and len(guilds)>=2 and len(pairs)>=10 and nref>=3
        out={"species":sorted(species),"genera":sorted(genera),"guilds":sorted(guilds),"reference_pair_cells":len(pairs),"references":nref,"unique_pairs":unique,"gate":gate,"reference_support":refs}
        if gate:
            for x in pairs:
                a,c=x["a"],x["b"];x["r50_distance"]=abs(float(r[a]-r[c]));x["functional_distance"]=float(np.linalg.norm(z[a]-z[c]))
            df=pd.DataFrame(pairs)
            cols=["diet_distance","functional_distance"]
            out["fit"]={"joint":regression(df,cols),"diet":regression(df,cols[:1]),"function":regression(df,cols[1:]),
                "leave_reference":{ref:regression(df[df.reference.ne(ref)],cols) for ref in sorted(df.reference.unique())},
                "leave_genus":{g:regression(df[~df.a.str.startswith(g+" ")&~df.b.str.startswith(g+" ")],cols) for g in sorted(genera)}}
        out["pairs"]=pairs;result["cohorts"][label]=out
    return result
def alberdi():
    b=read(AURL)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<=24*1024*1024
        src={}
        for k,h in APINS.items():
            v=z.read(k);assert hashlib.sha256(v).hexdigest()==h;src[k]=v
    m=pd.read_csv(io.BytesIO(src["sample.info.csv"]),dtype=str)
    assert list(m.columns)==["Sample","Species","Site","Region"] and m.Sample.is_unique
    result={"source":checksum(b),"metadata_rows":len(m),"metadata_species":m.Species.value_counts().to_dict(),"matrix":{}}
    meta=m.set_index("Sample")
    for k in ["epp","zeale"]:
        name=k+".taxonomy.TSS.tsv"
        t=pd.read_csv(io.BytesIO(src[name]),sep="\t",dtype=str)
        matched=[c for c in t.columns if c in meta.index];extra=[c for c in t.columns if c not in meta.index]
        a=t[matched].apply(pd.to_numeric,errors="coerce")
        valid=a.notna().all(0)&(a>=0).all(0)
        pos=valid&a.sum(0).gt(0)
        ids=list(a.columns[pos])
        sub=meta.loc[ids]
        result["matrix"][k]={"shape":list(t.shape),"matched_sample_columns":len(matched),"unmatched_columns":extra,"first_non_sample_fields":{c:t[c].dropna().unique().tolist()[:4] for c in extra},"non_numeric_cells":int(a.isna().sum().sum()),"positive_valid_samples":len(ids),"species":sub.Species.value_counts().to_dict(),"sites_per_species":sub.groupby("Species").Site.nunique().to_dict(),"sample_sum_min":float(a[ids].sum(0).min()) if ids else None,"sample_sum_max":float(a[ids].sum(0).max()) if ids else None,"sample_ids":ids}
    s=result["matrix"];result["both_primer_positive_samples"]=len(set(s["epp"]["sample_ids"])&set(s["zeale"]["sample_ids"]));result["either_primer_positive_samples"]=len(set(s["epp"]["sample_ids"])|set(s["zeale"]["sample_ids"]))
    return result
def run(item):
    k,fn=item
    try:return k,{"status":"COMPLETE","result":fn()}
    except Exception as e:return k,{"status":"STOP","error":str(e)[:1500]}
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:r=dict(pool.map(run,[("pest",pest),("alberdi",alberdi)]))
    (OUT/"receipt.json").write_text(json.dumps(r,ensure_ascii=False,indent=2,allow_nan=False))
    for k,v in r.items():
        if k=="pest" and "result" in v:
            v={"status":v["status"],"result":{**v["result"],"cohorts":{c:{x:y for x,y in d.items() if x not in ("pairs","reference_support")} for c,d in v["result"]["cohorts"].items()}}}
        if k=="alberdi" and "result" in v:
            v={"status":v["status"],"result":{**v["result"],"matrix":{c:{x:y for x,y in d.items() if x!="sample_ids"} for c,d in v["result"]["matrix"].items()}}}
        print(k,json.dumps(v,ensure_ascii=False,allow_nan=False),flush=True)
