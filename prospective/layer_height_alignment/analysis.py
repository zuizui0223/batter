"""Height envelope / PAVD alignment; see PROTOCOL.md."""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from scipy.special import xlogy,xlog1py
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("mechanism",HERE.parent/"phylogenetic_layer_mechanism/analysis.py")
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
OUT=HERE/"results"
ENV=("canopy","profile","aligned","heightgap")
TRAITS=("plant","AR","PF")
def context(profile,geometry=False):
    return ("canopy",profile)+(("heightgap",) if geometry else ())+TRAITS+tuple(x+":"+profile for x in TRAITS)
MODELS={"phylogeny":(),"fixed":context("profile"),"aligned":context("aligned"),
        "geometry":("canopy","heightgap")+TRAITS,"fixed_geometry":context("profile",True),"aligned_geometry":context("aligned",True)}

def measure(v,lo,hi):
    assert np.isfinite([lo,hi]).all() and 0<=lo<hi<=80
    w=np.maximum(0,np.minimum(v.upper_m,hi)-np.maximum(v.lower_m,lo))
    assert np.isclose(w.sum(),hi-lo)
    return np.average(v.pavd,weights=w)

def metadata():
    h=pd.read_csv(HERE/"height_envelopes.csv")
    assert h.forest.is_unique and len(h)==11
    source=pd.read_csv(m.INPUT/"pair_rank/vegetation/source_cells.csv.gz")
    sites=pd.read_csv(m.INPUT/"pair_rank/vegetation/sites.csv").set_index("forest")
    out=[]
    for row in h[h.quality!="incomplete"].itertuples():
        x=source[source.forest==row.forest]
        core=x[(x.dr==0)&(x.dc==0)].sort_values("lower_m")
        assert len(core)==16 and core["count"].min()>=10
        assert np.array_equal(core.lower_m,np.arange(0,80,5))
        fixed=(measure(core,15,25)-measure(core,0,10))/(measure(core,15,25)+measure(core,0,10))
        assert np.isclose(fixed,sites.loc[row.forest,"profile"],atol=1e-10)
        near=x.groupby(["lower_m","upper_m"],as_index=False).agg(pavd=("pavd","mean"),cells=("pavd","size"))
        assert len(near)==16 and near.cells.min()>=3
        for scenario,v,upper in [("primary",core,(row.upper_min,row.upper_max)),("alternative",core,(row.alternative_min,row.alternative_max)),("neighborhood",near,(row.upper_min,row.upper_max))]:
            lo=measure(v,row.lower_min,row.lower_max);hi=measure(v,*upper)
            assert hi+lo>0
            fixed2=(measure(v,15,25)-measure(v,0,10))/(measure(v,15,25)+measure(v,0,10))
            out.append(dict(forest=row.forest,quality=row.quality,scenario=scenario,low=row.lower_min,lowmax=row.lower_max,high=upper[0],highmax=upper[1],lower_pavd=lo,upper_pavd=hi,aligned=(hi-lo)/(hi+lo),fixed=fixed2,heightgap=(sum(upper)-row.lower_min-row.lower_max)/2))
    return pd.DataFrame(out)
def run(d,K,meta):
    rows=[];coef=[];coverage=[]
    for cohort,quality in [("bounded",["bounded"]),("expanded",["bounded","top_proxy"])]:
        for sc,g in meta[meta.quality.isin(quality)].groupby("scenario"):
            panel=d.drop(columns="profile").merge(g[["forest","fixed","aligned","heightgap"]].rename(columns={"fixed":"profile"}),on="forest",validate="many_to_one")
            assert len(panel)>0
            forests=sorted(panel.forest.unique())
            assert len(forests)==(5 if cohort=="bounded" else 8)
            folds=[("full",set()),*[("one_forest",{x}) for x in forests],("five_together",m.EXT)]
            for hold,held in folds:
                train=panel[~panel.forest.isin(held)].copy()
                test=panel[panel.forest.isin(held)].copy() if held else train.copy()
                nf=train.forest.nunique();nt=test.forest.nunique()
                fold="|".join(sorted(set(test.forest))) if held else "all"
                eligible=nf>=4 and nt>0
                coverage.append(dict(cohort=cohort,scenario=sc,holdout=hold,fold=fold,train_forests=nf,test_forests=nt,train_rows=len(train),test_rows=len(test),eligible=eligible))
                if not eligible:continue
                for model,cols in MODELS.items():
                    p,support,t,c,s,starts=m.fit(train,test,K,cols)
                    if hold=="full":
                        for term,est,sd in zip(cols,c,s):coef.append(dict(cohort=cohort,scenario=sc,model=model,term=term,estimate=est,sd=sd))
                        continue
                    q=test[["forest","condition","species","records","high","low"]].copy()
                    q["cohort"]=cohort;q["scenario"]=sc;q["holdout"]=hold;q["model"]=model
                    q["known_species"]=test.species.isin(train.species);q["within_range"]=support
                    obs=test.high.to_numpy()/test.records.to_numpy()
                    q["p"]=p;q["loss"]=-xlogy(obs,p)-xlog1py(1-obs,-p)
                    q["starts"]=starts
                    rows.append(q)
    return pd.concat(rows,ignore_index=True),pd.DataFrame(coef),pd.DataFrame(coverage)
def main():
    OUT.mkdir(exist_ok=True)
    rosters,K=m.inputs();d=rosters["joint11"]
    m.BASE=ENV
    meta=metadata()
    meta.to_csv(OUT/"aligned_pavd.csv",index=False)
    rows,coef,cov=run(d,K,meta)
    rows.to_csv(OUT/"held_rows.csv",index=False);coef.to_csv(OUT/"coefficients.csv",index=False);cov.to_csv(OUT/"coverage.csv",index=False)
    site=rows.groupby(["cohort","scenario","holdout","forest","model","species"]).loss.mean().groupby(["cohort","scenario","holdout","forest","model"]).mean().unstack("model")
    assert site.notna().all().all()
    site.to_csv(OUT/"forest_scores.csv")
    ss=site.groupby(level=[0,1,2]).mean()
    for new,old in [("aligned","fixed"),("aligned_geometry","fixed_geometry"),("aligned","phylogeny"),("aligned_geometry","phylogeny")]:
        col=new+"_vs_"+old
        ss[col+"_gain"]=(site[old]-site[new]).groupby(level=[0,1,2]).mean()
        ss[col+"_wins"]=(site[new]<site[old]).groupby(level=[0,1,2]).sum()
    ss["forests"]=site.groupby(level=[0,1,2]).size()
    ss.to_csv(OUT/"summary.csv")
    print("HEIGHT ALIGNMENT");print(meta.to_string(index=False))
    print("SCORE SUMMARY");print(ss.to_string())
    print("PRIMARY SITE SCORES");print(site.xs("primary",level="scenario").to_string())
    print("ROSTER");print(rows.query("scenario=='primary' and model=='phylogeny' and holdout=='one_forest'").groupby("cohort").agg(forests=("forest","nunique"),species=("species","nunique"),rows=("species","size")).to_string())
    print("BLOCK COVERAGE");print(cov.query("scenario=='primary' and holdout=='five_together'").to_string(index=False))
    print("ALIGNED COEFFICIENTS");print(coef.query("scenario=='primary' and model=='aligned'").to_string(index=False))
    print("SINGLE START PREDICTIONS",int((rows.starts==1).sum()),"of",len(rows))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
