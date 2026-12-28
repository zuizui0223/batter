"""Contrast the two-region R50 and North American PAVD aggregate responses."""
from pathlib import Path
import io
import subprocess
import numpy as np
import pandas as pd
from guild_transfer_scores import predict

out=Path(__file__).resolve().parent
work=out.parents[1]/"work"
source=work/"v55b_global"
table=pd.read_csv(source/"macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
lab=pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
ref=pd.read_csv(out/"forest_guild_predictions_family.csv").query("penalty==1")
tree=np.load(source/"macro_fd_v55b_phylo.npz")
idx=pd.Index(tree["names"])
embedding=np.linalg.cholesky(tree["cov"])
eu="954712d:prospective/macro_community_fd/european_response_partition/context10/inputs/"
na="92c2da43:prospective/macro_community_fd/batamp_response_partition/results/"
def read(path):
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","-C",str(work/"batter-macro-sync"),"show",path])))
def contrast(score, genus):
    w=1/genus.groupby(genus).transform("size").to_numpy()
    w/=w.sum()
    centered=score-np.dot(w,score)
    return w*centered/np.sqrt(np.dot(w,centered**2))
rows=[]
detail=[]
for continent in ["Europe","North_America"]:
    europe=continent=="Europe"
    data=read(eu+"points.csv" if europe else na+"point.csv")
    data["id"]=data.species.str.lower().str.replace(" ","_")
    data=data.set_index("id")
    target=table[table.region.eq(continent)&table.species.isin(data.index)].set_index("species").sort_index()
    scores=predict(table,target,lab,ref,idx,embedding,continent)
    d=data.loc[scores.index]
    outcomes=["europe","north"] if europe else ["slope"]
    for tag in ["original","common_external"]:
        score=scores[tag+"_delta"]
        w=contrast(score.to_numpy(),scores.genus)
        for outcome in outcomes:
            for s in scores.index:
                detail.append([continent,outcome,tag,s,score.loc[s],d.loc[s,outcome]])
        for kind in ["block","provider"] if europe else ["spatial","source"]:
            bundle={}
            for outcome in outcomes:
                path=eu+outcome+"_"+kind+"_cov.csv" if europe else na+kind+"_cov.csv"
                cov=read(path).set_index("species" if europe else "Unnamed: 0").loc[d.species,d.species].to_numpy()
                assert np.allclose(cov,cov.T)
                bundle[outcome]=(d[outcome].to_numpy(),cov)
            if europe:
                bundle["north_minus_europe"]=(d.north.to_numpy()-d.europe.to_numpy(),bundle["europe"][1]+bundle["north"][1])
            for k,(y,v) in bundle.items():
                mean=w@y
                se=np.sqrt(w@v@w)
                deletes=[]
                for g in scores.genus.unique():
                    keep=scores.genus.ne(g)
                    deletes.append(contrast(score[keep].to_numpy(),scores.genus[keep])@y[keep])
                rows.append([continent,k,tag,kind,len(y),scores.genus.nunique(),mean,mean-1.96*se,mean+1.96*se,min(deletes),max(deletes)])
pd.DataFrame(detail,columns=["region","outcome","labels","species","score","response"]).to_csv(out/"observed_vertical_species.csv",index=False)
result=pd.DataFrame(rows,columns=["region","outcome","labels","scheme","n","genera","slope","lo","hi","omit_min","omit_max"])
result.to_csv(out/"observed_vertical_results.csv",index=False)
print(result.round(4).to_string(index=False))
