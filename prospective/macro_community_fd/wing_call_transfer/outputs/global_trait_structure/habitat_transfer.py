"""Test if frozen guild models rank species by published habitat-affinity contrasts."""
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space, solve_triangular
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import rankdata

out = Path(__file__).resolve().parent
work = out.parents[1] / "work"
source = work / "v55b_global"
table = pd.read_csv(source / "macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
lab = pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
ref = pd.read_csv(out/"forest_guild_predictions_family.csv").query("penalty==1 and region=='Europe'")
tree = np.load(source/"macro_fd_v55b_phylo.npz")
index = pd.Index(tree["names"])
embedding = np.linalg.cholesky(tree["cov"])
habfile = work/"eurobatrait_macro/06_foraging_habitat.csv"
assert sha256(habfile.read_bytes()).hexdigest()=="ab7b4c67d7e4328e5ae4bf9ce2421b153fdd2894d5508dff9041aff4b32c3a61"
h = pd.read_csv(habfile).query("ShortReference=='Vigie-Chiro' and verbatimTraitMethod=='Modelling'").copy()
h["species"] = h.verbatimScientificName.str.lower()
h = h.pivot(index="species", columns="verbatimTraitName", values="verbatimTraitValue").apply(pd.to_numeric)
test = table[table.region.eq("Europe") & table.species.isin(h.index)].set_index("species").sort_index()
h = h.loc[test.index]
from guild_transfer_scores import predict
pred = predict(table,test,lab,ref,index,embedding,"Europe")

for scale in ["Small","Medium","Large"]:
    pred[scale] = h["GrasslandAffinity"+scale+"Scale"]-h["DeciduousForestAffinity"+scale+"Scale"]
assert pred.notna().all().all()
pred.to_csv(out/"habitat_transfer_species.csv")

def unit(v,weights):
    r=rankdata(v,axis=0)
    r-=np.average(r,weights=weights,axis=0)
    r*=np.sqrt(weights)[:,None]
    return r/np.linalg.norm(r,axis=0)

scales=["Small","Medium","Large"]
y=pred[scales].to_numpy()
score_names=[f"{tag}_{name}" for tag in ["original","common_external"] for name in ["B","wing","delta"]]
scores=pred[score_names].to_numpy()
def stats(keep):
    w=1/pred[keep].groupby("genus").genus.transform("size").to_numpy()
    return unit(scores[keep],w).T@unit(y[keep],w)
weights=1/pred.groupby("genus").genus.transform("size").to_numpy()
wscore=unit(scores,weights)
observed=stats(np.ones(len(y),bool))
deletions=np.stack([stats(pred.genus.ne(g)) for g in pred.genus.unique()])
ix=index.get_indexer(pred.index)
assert min(ix)>=0
lower=np.linalg.cholesky(tree["cov"][np.ix_(ix,ix)])
x=np.column_stack([np.ones(len(y)),test.log_BM])
wx=solve_triangular(lower,x,lower=True)
wy=solve_triangular(lower,y,lower=True)
basis=null_space(wx.T)
fitted=x@np.linalg.lstsq(wx,wy,rcond=None)[0]
transform=lower@basis
noise=basis.T@wy
assert np.allclose(fitted+transform@noise,y)
rng=np.random.default_rng(20261201)
counts=np.zeros_like(observed)
for _ in range(9999):
    random_noise=rng.choice([-1,1],size=(len(noise),1))*noise[rng.permutation(len(noise))]
    counts+=wscore.T@unit(fitted+transform@random_noise,weights)>=observed
rows=[]
for i,score in enumerate(score_names):
    for j,scale in enumerate(scales):
        rows.append((score,scale,len(y),pred.genus.nunique(),observed[i,j],deletions[:,i,j].min(),deletions[:,i,j].max(),(1+counts[i,j])/10000))
results=pd.DataFrame(rows,columns=["score","scale","species","genera","r","omit_min","omit_max","p_positive"])
results.to_csv(out/"habitat_transfer_results.csv",index=False)
print("source SHA256",sha256(habfile.read_bytes()).hexdigest())
print(results.round(3).to_string(index=False))
