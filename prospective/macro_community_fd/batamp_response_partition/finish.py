"""Continue stage C using hash-verified, completed BatAMP stage B outputs."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.linalg import helmert

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"european_response_partition"/"partition"))
# In the repository this is the shared European fit with direct tau integration enabled.
from fit import fit

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def run(root):
    pts=pd.read_csv(root/"point.csv");y=pts.slope.to_numpy()
    names=pts.species.tolist()
    x=np.log(pts.AR.to_numpy());genera=np.array([s.split()[0] for s in names]); ids=np.arange(len(y))
    d=np.load(root/"trees.npz",allow_pickle=False)
    assert list(d["species"])==names and list(d["indices"])==list(range(25,1000,50))
    trees=d["matrices"]
    assert trees.shape==(20,len(y),len(y)) and np.allclose(y.sum(),0,atol=1e-8)
    for typ in ["spatial","source"]:
        S=pd.read_csv(root/(typ+"_cov.csv"),index_col=0).loc[names,names].to_numpy()
        ds=np.load(root/(typ+"_draws.npz"),allow_pickle=False)
        assert list(ds["species"])==names and np.allclose(np.cov(ds["draws"],rowvar=False),S)
        assert np.linalg.eigvalsh(helmert(len(y))@S@helmert(len(y)).T).min()>0
        fits=[];scores=[];checks=[]
        for scale in [.05,.10,.20]:
            for trait,pool in [(False,False),(False,True),(True,False),(True,True)]:
                model=("AR" if trait else "null")+(" + phylogeny" if pool else " + IID")
                coarse=fit(y,S,x,trees,ids,[],trait,pool,scale,counts=(42,22),tau_bound=14)
                fine=fit(y,S,x,trees,ids,[],trait,pool,scale,counts=(63,33),tau_bound=14)
                delta={k:abs(fine[k]-coarse[k]) for k in ["beta_mean","tau_mean","lambda_mean"] if fine[k] is not None}
                assert max(delta.values()) < .002, (typ,model,scale,delta)
                checks.append(dict(model=model,scale=scale,delta=delta))
                fits.append(dict(model=model,scale=scale,**fine))
                if scale!=.1:continue
                for genus in sorted(set(genera)):
                    train=ids[genera!=genus];test=ids[genera==genus]
                    pred,obs=fit(y,S,x,trees,train,test,trait,pool,scale,counts=(42,22),tau_bound=14)
                    for i,t in enumerate(test):
                        scores.append(dict(model=model,genus=genus,species=names[t],observed=obs[i],predicted=pred[i],squared_error=(obs[i]-pred[i])**2))
        scores=pd.DataFrame(scores);scores.to_csv(root/(typ+"_logo.csv"),index=False)
        mse=scores.groupby(["model","genus"]).squared_error.mean().groupby(level=0).mean().to_dict()
        (root/(typ+"_model.json")).write_text(json.dumps(dict(fits=fits,genus_equal_MSE=mse,n_genus=len(set(genera)),quadrature_checks=checks),indent=2))
    (root/"decision.json").write_text(json.dumps({"status":"COMPLETE","response":"recorded positive-label lower-half PAVD contrasts","retained_species":len(y),"genera":len(set(genera)),"trees":len(trees),"integration":"direct half-normal quadrature from zero to 14 prior SD; checked 42x22 against 63x33 for all priors and models","inputs":{p.name:digest(p) for p in sorted(root.iterdir()) if p.suffix in {".npz",".csv"} and "logo" not in p.name}},indent=2))
if __name__=="__main__":
    parser=argparse.ArgumentParser();parser.add_argument("root",type=Path)
    run(parser.parse_args().root)
