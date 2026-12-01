"""Diet-conditioned prediction on the existing European discovery sample.
Run from repository root. No model changes after new prediction scores.
"""
from pathlib import Path
import argparse, hashlib, json, sys
import numpy as np
import pandas as pd
import requests

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/"sensory_wing"))
import model
SHA="0d7ee6568b6a89611cbda664753a0c0d8b8fecf7201b2e9e1f4beb69ddcc34ab"
URL="https://ndownloader.figshare.com/files/38642876"
W=["AR","WL"]; A=["peak_khz","duration_ms"]; D=["diet_moth"]
MODELS={"B":[],"W":W,"A":A,"WA":W+A,"D":D,"DW":D+W,"DA":D+A,"DWA":D+W+A}
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def source(p):
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        with requests.get(URL,timeout=(15,45),stream=True) as r:
            r.raise_for_status()
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>116527: raise ValueError("byte cap exceeded")
        if len(b)!=116527 or hashlib.sha256(b).hexdigest()!=SHA:
            raise ValueError("original source mismatch")
        p.write_bytes(b)
    if p.stat().st_size!=116527 or sha(p)!=SHA: raise ValueError("diet source mismatch")
    return pd.read_csv(p,encoding="utf-8-sig")
def classify(raw, roster, include_unpublished=False):
    tab=raw.loc[raw.verbatimTraitName.eq("FirstMainPreyItem")].copy()
    tab["species"]=tab.verbatimScientificName.str.replace("_"," ",regex=False)
    tab=tab[tab.species.isin(roster)].copy()
    tab=tab[tab.ShortReference.notna() & tab.verbatimTraitValue.notna()]
    tab["ref"]=tab.ShortReference.str.strip()
    tab["prey"]=tab.verbatimTraitValue.str.strip()
    tab=tab[tab.ref.ne("") & tab.prey.ne("")]
    if not include_unpublished:
        tab=tab[~tab.ref.str.casefold().str.contains("unpublished",regex=False)]
    records=[]
    for sp in roster:
        sub=tab[tab.species.eq(sp)]
        votes={}; refs={}
        for ref,group in sub.groupby("ref"):
            cats=sorted(group.prey.unique())
            refs[ref]=cats
            for cat in cats: votes[cat]=votes.get(cat,0)+1/len(cats)
        maximum=max(votes.values(),default=0)
        best=[k for k,v in votes.items() if abs(v-maximum)<1e-12]
        records.append({"species":sp,"genus":sp.split()[0],"n_rows":len(sub),
             "n_refs":len(refs),"votes":votes,"ref_categories":refs,
             "diet":best[0] if len(best)==1 else None,
             "within_reference_discordance":sum(len(v)>1 for v in refs.values())})
    return records
def score(point, traits, trees, covariances, select, models, label):
    # Full vectors are retained; train/test indices refer only to admitted species.
    genus=point.species.str.split().str[0].to_numpy()
    y=point.estimate.to_numpy()
    rec=[]
    for kind,S in covariances.items():
        for g in sorted(set(genus[select])):
            tr=select[genus[select]!=g]; te=select[genus[select]==g]
            for key,columns in models.items():
                # Non-admitted rows are not used by the contrast, but must be finite.
                values=traits[columns].fillna(0).to_numpy()
                pred,obs=model.predict_fold(y,S,values,trees,tr,te)
                for sp,o,p in zip(point.species.iloc[te],obs,pred):
                    rec.append(dict(cohort=label,covariance=kind,model=key,genus=g,species=sp,
                                    observed=float(o),predicted=float(p),squared_error=float((o-p)**2)))
    return pd.DataFrame(rec)
def summarize(df):
    g=df.groupby(["covariance","model","genus"],as_index=False).squared_error.mean()
    by=g.groupby(["covariance","model"]).squared_error.mean().unstack()
    result={}
    for kind,row in by.iterrows():
        mat=g[g.covariance.eq(kind)].pivot(index="genus",columns="model",values="squared_error")
        contrasts={}
        for a,b in [("DWA","DW"),("D","B"),("DW","W"),("DWA","WA"),("DA","DW"),("WA","W")]:
            if a not in row or b not in row: continue
            diff=mat[b]-mat[a]; den=mat[b].sum()
            rest=mat.loc[~mat.index.isin(["Plecotus","Rhinolophus"])]
            contrasts[a+"_vs_"+b]={"improvement_pct":float(100*(1-row[a]/row[b])),
               "better_genera":int((diff>0).sum()),"total_genera":len(diff),
               "per_genus_MSE_reduction":{str(k):float(v) for k,v in diff.items()},
               "focal_genera_share_of_net_reduction":float(diff.loc[diff.index.isin(["Plecotus","Rhinolophus"])].sum()/diff.sum()) if abs(diff.sum())>1e-15 else None,
               "score_only_without_focal_pct":float(100*(1-rest[a].mean()/rest[b].mean())) if len(rest) and rest[b].mean()>0 else None}
        result[kind]={"MSE":{k:float(v) for k,v in row.items()},"contrasts":contrasts}
    return result
def check_support(records):
    sel=[r for r in records if r["diet"] in ["Lepidoptera","Diptera"]]
    genera=sorted(set(r["genus"] for r in sel))
    counts={k:{"species":sum(r["diet"]==k for r in sel),
        "genera":sorted(set(r["genus"] for r in sel if r["diet"]==k))}
        for k in ["Lepidoptera","Diptera"]}
    support=len(sel)>=9 and len(genera)>=5 and all(len(v["genera"])>=3 for v in counts.values())
    support=support and all(len(set(r["diet"] for r in sel if r["genus"]!=g))==2 for g in genera)
    return sel,dict(pass_gate=support,n=len(sel),genera=genera,categories=counts)
def main():
    p=argparse.ArgumentParser();p.add_argument("--diet",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    raw=source(args.diet)
    point,traits,trees,paths=model.load_inputs(ROOT,ROOT/"sensory_wing/free_flight.csv")
    keys=["r50:"+key for key in point.species_key]
    cov={}
    for kind in ["spatial","provider"]:
        path=ROOT/"eu/results"/(kind+"_covariance.csv")
        paths[kind]=path;f=pd.read_csv(path,index_col=0);cov[kind]=f.loc[keys,keys].to_numpy()
    old=pd.read_csv(ROOT/"sensory_wing/species_results/cv_summary.csv")
    control=score(point,traits,trees,cov,np.arange(len(point)),{"phylogeny":[],"phylogeny_wings_calls":W+A},"full_control")
    got=control.groupby(["covariance","model","genus"]).squared_error.mean().groupby(level=[0,1]).mean()
    want=old.set_index(["covariance","model"]).genus_equal_MSE
    err=max(abs(got.loc[k]-want.loc[k]) for k in got.index)
    if err>=1e-6: raise ValueError(f"control replay mismatch {err}")
    out={"status":"COMPLETE_SECONDARY_DIAGNOSTIC","source_sha256":sha(args.diet),
         "inputs":{k:sha(v) for k,v in paths.items()},"control_max_abs_error":float(err),
         "model_prior_sd":model.PRIOR_SD,"quadrature":list(model.COUNTS),
         "cohorts":{}}
    all_scores=[control]
    for label,unpub in [("published_primary",False),("all_references_sensitivity",True)]:
        records=classify(raw,point.species.tolist(),unpub)
        selected,support=check_support(records)
        out["cohorts"][label]={"support":support,"roster_audit":records}
        if not support["pass_gate"]: continue
        mapping={r["species"]:int(r["diet"]=="Lepidoptera") for r in selected}
        tt=traits.copy();tt["diet_moth"]=point.species.map(mapping)
        select=np.flatnonzero(point.species.isin(mapping))
        df=score(point,tt,trees,cov,select,MODELS,label)
        out["cohorts"][label]["scores"]=summarize(df);all_scores.append(df)
    pd.concat(all_scores,ignore_index=True).to_csv(args.out/"predictions.csv",index=False)
    (args.out/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(json.dumps({"control_max_abs_error":err,
      "cohorts":{k:{ "support":v["support"],"scores":{c:s["contrasts"]["DWA_vs_DW"] for c,s in v.get("scores",{}).items()}} for k,v in out["cohorts"].items()}},indent=2),flush=True)
if __name__=="__main__": main()
