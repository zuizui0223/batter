"""Independent dense fit, including the common-R50 candidate, for one complete provider fold."""
import json
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import validation as cv
from validate import dense


def main():
    a,b,ro,_=cv.load_data()
    cv.DATA=(a,b)
    cv.AR=ro.AR.to_numpy()
    allrows=cv.source_frame(a,b)
    allrows["cell"]=allrows.groupby(["provider","year","a","b"],sort=True).ngroup()
    allrows=cv.match(allrows)
    held=sorted(allrows.provider.unique())[0]
    train=cv.match(allrows[allrows.provider!=held])
    test=allrows[allrows.provider==held]
    ids=cv.largest_component(train)
    assert len(ids)==10
    sparse,_=cv.model_score(train,test,ids)
    endpoint_values=[]
    parts=[]
    az=(cv.AR-cv.AR.mean())/cv.AR.std()
    for d,r in zip((a,b),(0,1)):
        tr=train.loc[train.region==r,"row"].to_numpy()
        te=test.loc[test.region==r,"row"].to_numpy()
        ends=np.unique(np.r_[d["ca"][tr],d["cb"][tr]])
        endpoint_values.append(d["raw"][ends])
        parts.append((d,tr,te))
    sd=np.concatenate(endpoint_values).std(axis=0)
    n=len(ids)
    local_tr=[dense(d,ids,tr,az,sd) for d,tr,te in parts]
    local_te=[dense(d,ids,te,az,sd) for d,tr,te in parts]
    def matrix(parts,mode):
        result=[]
        for r,x in enumerate(parts):
            base=x[:,:-n]
            region_base=[np.zeros_like(base),np.zeros_like(base)]
            region_base[r]=base
            terms=list(region_base)
            if mode:
                terms+=[x[:,-n:]]
            if mode==2:
                terms+=[(2*r-1)*x[:,-n:]]
            result.append(np.column_stack(terms))
        return np.vstack(result)
    # Direct five-level aggregation as row weights, unrelated to transforms in weight().
    w=np.zeros(len(train))
    pos={k:i for i,k in enumerate(train.index)}
    for _,provider in train.groupby("provider"):
        cells=provider.groupby("cell")
        for _,cell in cells:
            for _,region in cell.groupby("region"):
                blocks=region.groupby("block")
                for _,block in blocks:
                    groups=block.groupby("group")
                    for _,group in groups:
                        wt=1/(train.provider.nunique()*len(cells)*2*len(blocks)*len(groups)*len(group))
                        w[[pos[i] for i in group.index]]=wt
    we=np.max(abs(w-cv.weight(train)))
    assert we<1e-14
    errors=[]
    for mode in (0,1,2):
        X=matrix(local_tr,mode)
        t=matrix(local_te,mode)
        size=X.shape[1]
        penalty=np.full(size,.05)
        if mode:
            penalty[-mode*n:]=.1
        def obj(q):
            h=X@q
            return w@np.logaddexp(0,-h)+penalty@(q*q), X.T@(-w*expit(-h))+2*penalty*q
        opt=minimize(obj,np.zeros(size),method="L-BFGS-B",jac=True,
                     options={"maxiter":400,"ftol":1e-13,"gtol":1e-8})
        assert opt.success
        val=-np.logaddexp(0,-t@opt.x)
        errors.append(float(np.max(np.abs(val-sparse[:,mode]))))
        del X,t
    assert max(errors)<1e-7
    (cv.HERE/"validation_check.json").write_text(json.dumps({"matched_provider_year_pair":True,"test_provider_index":0,
        "test_n":len(test),"training_n":len(train),"max_abs_weight_error":float(we),
        "max_abs_heldout_log_score_difference":dict(zip(cv.COLUMNS,errors))},indent=2)+"\n")
    print(errors)

if __name__=="__main__":
    main()
