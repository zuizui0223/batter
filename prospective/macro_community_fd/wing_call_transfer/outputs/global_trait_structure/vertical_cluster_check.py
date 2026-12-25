from pathlib import Path
import io
import subprocess
import zipfile
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
repo=out.parents[1]/"work/batter-macro-sync"
prefix="954712d:prospective/macro_community_fd/european_response_partition/context10/inputs/"
detail=pd.read_csv(out/"observed_vertical_species.csv").query("region=='Europe' and outcome=='europe'")
rows=[]
for scope in ["all","core"]:
    folder=prefix+("core/" if scope=="core" else "")
    archive=zipfile.ZipFile(io.BytesIO(subprocess.check_output(["git","-C",str(repo),"show",folder+"cluster_draws.zip"])))
    points=pd.read_csv(io.BytesIO(subprocess.check_output(["git","-C",str(repo),"show",folder+"points.csv"]))).set_index("species")
    for tag,g in detail.groupby("labels"):
        s=g.set_index("species").score.copy()
        s.index=s.index.str.replace("_"," ").str.capitalize()
        s=s.loc[s.index.intersection(points.index)]
        if scope=="core":
            s=s.drop("Nyctalus leisleri",errors="ignore")
        assert len(s)==(8 if scope=="core" else 9)
        genus=s.index.str.split(" ").str[0]
        w=1/genus.value_counts()[genus].to_numpy(dtype=float)
        w/=w.sum()
        centered=s.to_numpy()-w@s
        weights=w*centered/np.sqrt(w@(centered**2))
        for scheme in ["block","provider"]:
            reps={}
            for region in ["europe","north"]:
                d=pd.read_csv(archive.open(region+"_"+scheme+"_draws.csv")).loc[:,s.index].dropna()
                reps[region]=d.to_numpy()@weights
            reps["north_minus_europe"]=(reps["north"][:,None]-reps["europe"][None,:]).ravel()
            for key,values in reps.items():
                y=points.north-points.europe if key=="north_minus_europe" else points[key]
                lo,hi=np.quantile(values,[.025,.975])
                rows.append([scope,tag,scheme,key,len(s),len(reps["europe"]),len(reps["north"]),weights@y[s.index],lo,hi])
d=pd.DataFrame(rows,columns=["scope","labels","scheme","outcome","species","complete_eu","complete_north","slope","low","high"])
d.to_csv(out/"vertical_cluster_intervals.csv",index=False)
print(d.query("labels=='original'").round(4).to_string(index=False))
