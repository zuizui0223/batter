"""Join the project's regional recorded-label responses to the macro guild roster."""
from pathlib import Path
import io
import subprocess
import pandas as pd
import numpy as np

out=Path(__file__).resolve().parent
repo=out.parents[1]/"work/batter-macro-sync"
prefix="954712d:prospective/macro_community_fd/european_response_partition/context10/inputs/"
def read(file):
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","-C",str(repo),"show",prefix+file])))
d=read("points.csv")
d["id"]=d.species.str.lower().str.replace(" ","_")
d["genus"]=d.id.str.split("_").str[0]
labels=pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
rows=[]
for tag in ["original","common_external"]:
    d[tag]=d.id.map(labels[tag])
    selected=d[d[tag].isin(["open","narrow"])].copy()
    counts=selected.groupby(tag).genus.nunique().reindex(["open","narrow"],fill_value=0)
    if counts.min()<2:
        print(tag,"insufficient genera:",counts.to_dict())
        continue
    n=selected.groupby([tag,"genus"]).genus.transform("size")
    weight=selected[tag].map({"open":1,"narrow":-1})/(n*selected[tag].map(counts))
    for region in ["europe","north"]:
        contrast=weight@selected[region]
        for scheme in ["provider","block"]:
            cov=read(region+"_"+scheme+"_cov.csv").set_index("species").loc[selected.species,selected.species]
            se=np.sqrt(weight.to_numpy()@cov.to_numpy()@weight.to_numpy())
            rows.append([tag,region,scheme,contrast,se])
d.to_csv(out/"regional_r50_guild_coverage.csv",index=False)
results=pd.DataFrame(rows,columns=["roster","region","scheme","difference","se"])
results["low95"]=results.difference-1.96*results.se
results["high95"]=results.difference+1.96*results.se
results.to_csv(out/"regional_r50_guild_contrasts.csv",index=False)
print(results.round(4).to_string(index=False))

na_prefix="92c2da43:prospective/macro_community_fd/batamp_response_partition/results/"
def read_na(file):
    return pd.read_csv(io.BytesIO(subprocess.check_output(["git","-C",str(repo),"show",na_prefix+file])))
na=read_na("point.csv")
na["id"]=na.species.str.lower().str.replace(" ","_")
na["genus"]=na.id.str.split("_").str[0]
na_rows=[]
for tag in ["original","common_external"]:
    na[tag]=na.id.map(labels[tag])
    h=na[na[tag].isin(["open","narrow"])]
    counts=h.groupby(tag).genus.nunique().reindex(["open","narrow"],fill_value=0)
    if counts.min()<2:
        print("North America",tag,"insufficient genera",counts.to_dict())
        continue
    w=h[tag].map({"open":1,"narrow":-1})/(h.groupby([tag,"genus"]).genus.transform("size")*h[tag].map(counts))
    contrast=w@h.slope
    for scheme in ["spatial","source"]:
        c=read_na(scheme+"_cov.csv").set_index("Unnamed: 0").loc[h.species,h.species].to_numpy()
        se=np.sqrt(w.to_numpy()@c@w.to_numpy())
        na_rows.append([tag,len(h),counts.open,counts.narrow,scheme,contrast,se,contrast-1.96*se,contrast+1.96*se])
na.to_csv(out/"regional_na_guild_coverage.csv",index=False)
res=pd.DataFrame(na_rows,columns=["roster","species","open_genera","narrow_genera","scheme","difference","se","low95","high95"])
res.to_csv(out/"regional_na_guild_contrasts.csv",index=False)
print(res.round(4).to_string(index=False))
