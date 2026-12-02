"""B6: fixed crossed site-by-predator comparison on two published DNA primers."""
import io, sys, json, hashlib, zipfile, re, itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from striprtf.striprtf import rtf_to_text
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"prey_functional_access"))
from intake import get
sys.path.insert(0,str(HERE.parent/"prey_functional_access_b5"))
from analyse import AURL, APINS, EURL, EPINS

OUT=Path("prey-b6")
CODEBOOK="https://data-package.ceh.ac.uk/sd/8f9bb7c8-42b6-46f3-9718-84755810be7a.zip"
CODEBOOK_PIN="f20ec4aca5afda904cd734825a72b1663312400031def80e613d8ecb06e09942"
TRAITS=["log_forewing_scaled","diurnal_flag","twilight_flag"]
def read(url):
    b,_,_=get(url); return b
def checked(z,name,pin):
    assert z.getinfo(name).file_size<12*1024*1024
    b=z.read(name)
    assert hashlib.sha256(b).hexdigest()==pin, "source bytes mismatch: "+name
    return b
def names(s):
    s=s.fillna("").str.strip().str.replace(r"\s+"," ",regex=True)
    return s.where(s.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+") & ~s.str.endswith((" sp"," spp"," cf"," aff")))
def flag(s,positive="1"):
    x=s.fillna("").astype(str).str.strip().str.lower()
    assert set(x.unique())<={"",positive}
    return x.eq(positive).astype(float)
def source():
    with zipfile.ZipFile(io.BytesIO(read(AURL))) as z:
        assert sum(x.file_size for x in z.infolist())<24*1024*1024
        b={k:checked(z,k,p) for k,p in APINS.items()}
    m=pd.read_csv(io.BytesIO(b["sample.info.csv"]),dtype=str).set_index("Sample")
    assert len(m)==376 and m.index.is_unique and m.Species.nunique()==7
    d={}
    for k in ["epp","zeale"]:
        t=pd.read_csv(io.BytesIO(b[k+".taxonomy.TSS.tsv"]),sep="\t",dtype=str)
        samples=[c for c in t if c in m.index]
        assert len(samples)==(271 if k=="epp" else 347)
        vals=t[samples].apply(pd.to_numeric,errors="raise")
        assert np.isfinite(vals).all().all() and (vals>=0).all().all() and np.allclose(vals.sum(),1,atol=1e-10)
        d[k]=(t,vals)
    a,b=(set(d[k][1].columns) for k in ["epp","zeale"])
    assert len(a|b)==355 and len(a&b)==263
    return m,d,a&b
def traits():
    # The previous source audit confirmed the adult activity annotation semantics.
    with zipfile.ZipFile(io.BytesIO(read(CODEBOOK))) as z:
        b=checked(z,"supporting-documents/moth_traits_landspaes_project_supporting_information_2023.rtf",CODEBOOK_PIN)
    txt=rtf_to_text(b.decode("cp1252"))
    defs={k:[line.strip() for line in txt.splitlines() if line.strip().startswith(k+"|")] for k in ["AP_diurnal","AP_dawn_dusk","Hab_1_woodland","Hab_3_grassland"]}
    # Habitat definitions are archived, but no extra dimensions are added to the primary vector.
    with zipfile.ZipFile(io.BytesIO(read(EURL))) as z:
        out=[]
        for k,pin in EPINS.items():
            b=checked(z,"data/"+k+"moth_traits_landspaes_2023.csv",pin)
            t=pd.read_csv(io.BytesIO(b),encoding="cp1252",dtype=str)
            f="FW_len_average" if k=="micro" else "FW_length_average"
            v=pd.to_numeric(t[f],errors="coerce")
            x=pd.DataFrame({"prey":names(t.Scientific_name),"forewing":v.where(v.gt(0)),
                            "diurnal_flag":flag(t.AP_diurnal),"twilight_flag":flag(t.AP_dawn_dusk)})
            out.append(x)
    t=pd.concat(out,ignore_index=True).set_index("prey")
    assert t.index.is_unique and len(t)==1013
    log=np.log(t.forewing)
    t["log_forewing_scaled"]=(log-log.mean())/log.std(ddof=0)
    t=t[TRAITS].dropna()
    return t,defs
def profiles(raw,vals,trait,threshold):
    tax=names(raw.Species)
    valid=(raw.Order.str.strip().eq("Lepidoptera")&tax.notna()&
        raw.Genus.fillna("").str.strip().eq(tax.str.split().str[0])&
        pd.to_numeric(raw.Identity,errors="coerce").ge(threshold))
    v=vals.loc[valid].gt(0)
    v.index=tax[valid]
    v=v.groupby(level=0).any()
    ids=v.index.intersection(trait.index)
    mat=v.loc[ids]
    n=v.sum();nmatch=mat.sum()
    coverage=(nmatch/n).fillna(0)
    ok=nmatch.ge(2)&coverage.ge(.5)
    result={}
    for s in vals.columns[ok]:
        a=mat.index[mat[s]]
        alltax=v.index[v[s]]
        result[s]={"traits":trait.loc[a].mean().to_numpy(float),
           "matched":dict.fromkeys(a,1/len(a)),"all":dict.fromkeys(alltax,1/len(alltax)),
           "resolved":int(n[s]),"matches":int(nmatch[s]),"coverage":float(coverage[s])}
    support=pd.DataFrame({"resolved":n,"matched":nmatch,"coverage":coverage,"usable":ok})
    return result,support
def mean_dict(items):
    x=defaultdict(float)
    for d in items:
        for k,v in d.items():x[k]+=v/len(items)
    return dict(x)
def dist(a,b,key):
    if key=="traits":
        return float(np.linalg.norm(a[key]-b[key])/np.sqrt(len(TRAITS)))
    x,y=a[key],b[key]
    return float(sum(abs(x.get(k,0)-y.get(k,0)) for k in x.keys()|y.keys())/2)
def make_cells(pr,ids,meta):
    groups=defaultdict(list)
    for s in sorted(ids):
        r=meta.loc[s]
        if pd.isna(r.Site) or pd.isna(r.Region) or pd.isna(r.Species):continue
        site=(str(r.Region),str(r.Site))
        groups[(str(r.Species),site)].append(pr[s])
    cells={}
    for key,rows in groups.items():
        if len(rows)<3:continue
        cells[key]={"n":len(rows),"traits":np.mean([r["traits"] for r in rows],axis=0),
            "matched":mean_dict([r["matched"] for r in rows]),"all":mean_dict([r["all"] for r in rows])}
    return cells
def rectangle_stats(cells):
    species=sorted({s for s,_ in cells})
    sites=sorted({v for _,v in cells})
    rects=[];within_pairs=[]
    for a,b in itertools.combinations(species,2):
        common=[s for s in sites if (a,s) in cells and (b,s) in cells]
        if common:within_pairs.append({"pair":[a,b],"n_sites":len(common)})
        for x,y in itertools.combinations(common,2):
            ax,bx,ay,by=[cells[k] for k in [(a,x),(b,x),(a,y),(b,y)]]
            r={"a":a,"b":b,"x":list(x),"y":list(y),"n":[c["n"] for c in [ax,bx,ay,by]]}
            for k in ["traits","matched","all"]:
                B=(dist(ax,bx,k)+dist(ay,by,k))/2
                S=(dist(ax,ay,k)+dist(bx,by,k))/2
                r[k]={"B":B,"S":S,"Q":B/(B+S) if B+S>1e-12 else None}
            rects.append(r)
    def summary(rows):
        by=defaultdict(list)
        for r in rows:
            q=[r[k]["Q"] for k in ["traits","matched","all"]]
            if q[0] is None or q[1] is None:continue
            by[(r["a"],r["b"])].append(q)
        if not by:return {"n_pairs":0,"n_rectangles":0,"Q_F":None,"Q_T":None,"Q_F_minus_Q_T":None,"Q_T_all":None}
        m=np.array([[np.mean([q[i] for q in l if q[i] is not None]) if any(q[i] is not None for q in l) else np.nan for i in range(3)] for l in by.values()])
        vf,vt,va=np.nanmean(m,axis=0)
        return {"n_pairs":len(by),"n_rectangles":sum(map(len,by.values())),"Q_F":float(vf),"Q_T":float(vt),"Q_F_minus_Q_T":float(vf-vt),"Q_T_all":float(va) if np.isfinite(va) else None}
    r0=summary(rects)
    defined=[r for r in rects if r["traits"]["Q"] is not None and r["matched"]["Q"] is not None]
    usedsites=sorted({tuple(r[k]) for r in defined for k in ["x","y"]})
    usedsp=sorted({r[k] for r in defined for k in ["a","b"]})
    genera=sorted({s.split()[0] for s in usedsp})
    gate=len(usedsites)>=4 and r0["n_pairs"]>=3 and len(genera)>=3 and r0["n_rectangles"]>=6
    delete_site={":".join(s):summary([r for r in defined if list(s) not in [r["x"],r["y"]]]) for s in usedsites}
    delete_genus={g:summary([r for r in defined if not (r["a"].split()[0]==g or r["b"].split()[0]==g)]) for g in genera}
    def passes(s):
        return s["n_pairs"]>=2 and s["Q_F"] is not None and s["Q_F"]>.5 and s["Q_F_minus_Q_T"]>0
    direction=gate and passes(r0) and all(passes(s) for s in [*delete_site.values(),*delete_genus.values()])
    return {"admitted_cells":len(cells),"admitted_cell_sites":len(sites),"admitted_cell_species":len(species),
        "within_site_pairs":within_pairs,"rectangle_sites":len(usedsites),"rectangle_species":usedsp,"rectangle_genera":genera,
        "all_rectangles":len(rects),"summary":r0,"support_gate":gate,"direction_gate":direction,
        "leave_site":delete_site,"leave_genus":delete_genus,"rectangles":rects}
def main():
    OUT.mkdir(exist_ok=True)
    meta,raw,both=source();trait,defs=traits()
    result={"n_metadata":len(meta),"both_primer_samples":len(both),"n_complete_trait_species":len(trait),
        "trait_definitions":defs,"trait_vector":TRAITS,"cohorts":{}}
    for th in [98,95]:
        pr={};su={}
        for k,(t,v) in raw.items():pr[k],su[k]=profiles(t,v,trait,th)
        common=set(pr["epp"])&set(pr["zeale"])&both
        for cohort in ["both","each"]:
            key=f"{th}_{cohort}";result["cohorts"][key]={}
            for k in ["epp","zeale"]:
                ids=common if cohort=="both" else set(pr[k])
                n_all=len(both) if cohort=="both" else len(su[k])
                species_n=meta.loc[sorted(ids)].Species.value_counts().to_dict()
                raw_ids=sorted(both if cohort=="both" else set(su[k].index))
                species_all=meta.loc[raw_ids].Species.value_counts().to_dict()
                cells=make_cells(pr[k],ids,meta)
                fit=rectangle_stats(cells)
                result["cohorts"][key][k]={"eligible_base_samples":n_all,"trait_usable_samples":len(ids),
                    "usable_species_counts":species_n,"base_species_counts":species_all,
                    "sample_coverage_median":float(su[k].loc[raw_ids,"coverage"].median()),**fit}
    result["primary_direction_both_primers"]=all(result["cohorts"]["98_both"][k]["direction_gate"] for k in ["epp","zeale"])
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    summary={**result,"cohorts":{c:{k:{a:b for a,b in v.items() if a not in ("rectangles","leave_site","leave_genus")} for k,v in d.items()} for c,d in result["cohorts"].items()}}
    print("B6_RESULT "+json.dumps(summary,allow_nan=False),flush=True)
if __name__=="__main__":
    main()
