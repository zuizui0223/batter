"""Train on other regions and families and verify predictions on the frozen overlap."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit


def predict(table, test, lab, ref, index, embedding, region):
    base = ["log_BM","delta_abs_lat","log_global_range_area_km2","in_range_fraction"]+[k for k in table if k.startswith("delta_bio")]
    pred = test[["family","genus"]].copy()
    for tag in ["original","common_external"]:
        labeled = table.assign(label=table.species.map(lab[tag])).query("label in ['open','narrow']")
        for family,v in test.groupby("family"):
            train = labeled[labeled.region.ne(region) & labeled.family.ne(family)]
            y = train.label.eq("open").to_numpy(float)
            assert np.unique(y).size==2 and set(train.species).isdisjoint(v.index)
            w = 1/train.groupby("species").species.transform("size").to_numpy()
            for name,columns in [("B",base),("wing",base+["log_WL","log_AR"])]:
                a = train[columns].to_numpy()
                mu = np.average(a,axis=0,weights=w)
                sd = np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
                sd[sd<1e-10] = 1
                x = np.column_stack([np.ones(len(a)),(a-mu)/sd,embedding[index.get_indexer(train.species)]])
                z = np.column_stack([np.ones(len(v)),(v[columns].to_numpy()-mu)/sd,embedding[index.get_indexer(v.index)]])
                def loss(b):
                    eta = x@b
                    gradient = x.T@(w*(expit(eta)-y))
                    gradient[1:] += b[1:]
                    return w@(np.logaddexp(0,eta)-eta*y)+.5*(b[1:]@b[1:]),gradient
                fit = minimize(loss,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-12,"maxiter":500})
                assert fit.success
                pred.loc[v.index,tag+"_"+name] = z@fit.x
            pred[tag+"_delta"] = pred[tag+"_wing"]-pred[tag+"_B"]
        for model in ["B","wing"]:
            prev=ref[ref.region.eq(region)&ref.roster.eq(tag)&ref.model.eq(model)].set_index("species").p_open
            ids=prev.index.intersection(pred.index)
            assert len(ids)>0 and np.max(abs(prev[ids]-expit(pred.loc[ids,tag+"_"+model])))<1e-5

    return pred
