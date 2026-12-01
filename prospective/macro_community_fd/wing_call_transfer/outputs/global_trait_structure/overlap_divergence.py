"""Potential sympatry and trait distance within a genus and foraging class."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import null_space, orth, solve_triangular
from scipy.stats import rankdata

out=Path(__file__).resolve().parent
source=out.parents[1]/"work/v55b_global"
rosters=pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
pairs=pd.read_csv(out/"pairs.csv")
forest=pd.read_csv(source/"macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
cover=forest.set_index(["region","species"]).delta_cover
traits=forest.drop_duplicates("species").set_index("species")
tree=np.load(source/"macro_fd_v55b_phylo.npz")
cov=pd.DataFrame(tree["cov"],index=tree["names"],columns=tree["names"])
rows=[]
for tag in ["original","common_external"]:
    lab=rosters[tag].dropna()
    h=pairs[pairs.a.map(lab).eq(pairs.b.map(lab)) & pairs.a.isin(lab.index)].copy()
    h["cover"]=[abs(cover[r,a]-cover[r,b]) for r,a,b in h[["region","a","b"]].itertuples(index=False,name=None)]
    w=1/(h.groupby(["region","genus"]).a.transform("size")*h.groupby("region").genus.transform("nunique"))
    w=np.sqrt(w.to_numpy()/w.sum())
    controls=np.column_stack([pd.get_dummies(h.region,dtype=float),rankdata(h[["cover","height","profile"]],axis=0)])
    q=orth(controls*w[:,None])
    assert len(h)>q.shape[1]+2
    def residual(v):
        u=rankdata(v,axis=0)*w[:,None]
        u-=q@(q.T@u)
        return u/np.linalg.norm(u,axis=0)
    overlap=residual(h[["jaccard"]])[:,0]
    a,b=[lab.index.get_indexer(h[k]) for k in ["a","b"]]
    x=traits.loc[lab.index,["log_AR","log_WL","log_PF","log_duration","log_band"]].to_numpy()
    x=(x-x.mean(axis=0))/x.std(axis=0)
    def score(v):
        square=(v[a]-v[b])**2
        return overlap@residual(np.column_stack([square[:,:2].mean(axis=1),square[:,2:].mean(axis=1)]))
    obs=score(x)
    for lam in [1,.5]:
        lower=np.linalg.cholesky(lam*cov.loc[lab.index,lab.index]+(1-lam)*np.eye(len(lab)))
        design=np.column_stack([np.ones(len(lab)),traits.loc[lab.index,"log_BM"]])
        wx=solve_triangular(lower,design,lower=True)
        wy=solve_triangular(lower,x,lower=True)
        basis=null_space(wx.T)
        transform=lower@basis
        noise=basis.T@wy
        fitted=design@np.linalg.lstsq(wx,wy,rcond=None)[0]
        assert np.allclose(fitted+transform@noise,x)
        rng=np.random.default_rng(20261201)
        draws=9999
        null=np.array([score(fitted+transform@(rng.choice([-1,1],size=(len(noise),1))*noise[rng.permutation(len(noise))])) for _ in range(draws)])
        p=(1+(null>=obs).sum(axis=0))/(draws+1)
        ordered=np.argsort(p)
        adj=np.zeros(2)
        adj[ordered]=np.minimum(1,np.maximum.accumulate(p[ordered]*[2,1]))
        for j,domain in enumerate(["wing","call"]):
            rows.append([tag,lam,domain,len(h),len(set(h.a)|set(h.b)),h.genus.nunique(),h.region.nunique(),(h.shared==0).sum(),obs[j],np.median(null[:,j]),p[j],adj[j]])
result=pd.DataFrame(rows,columns=["labels","lambda","domain","pairs","species","genera","regions","zero_overlap","r","null_median","p","p_holm"])
result.to_csv(out/"overlap_divergence.csv",index=False)
print(result.round(3).to_string(index=False))
