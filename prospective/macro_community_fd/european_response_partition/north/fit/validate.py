"""Validate the sparse B2 against the independently written upstream dense design."""
import json
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from network import HERE, Model, input_data


def dense(d, ids, use, az, sd):
    mapping = {k:j for j,k in enumerate(ids)}
    sa = np.array([mapping[x] for x in d["sa"][use]])
    sb = np.array([mapping[x] for x in d["sb"][use]])
    n = len(ids)
    a = np.eye(n)[sa] - np.eye(n)[sb]
    proj = np.eye(n) - np.ones((n,n))/n - np.outer(az,az)/n
    dif = (d["raw"][d["ca"][use]] - d["raw"][d["cb"][use]]) / np.where(sd>1e-12,sd,1.)
    dif[:,sd<=1e-12] = 0.
    base = dif[:, :-1]
    return np.column_stack([((a@proj)[:,:,None]*base[:,None,:]).reshape(len(a),-1),
                            (a@az)[:,None]*base,a*dif[:,-1,None]])


def weights(d, use):
    gid = d["gi"][use]
    blocks = d["block"][use]
    size = np.bincount(gid,minlength=d["ng"])
    groups = np.bincount(d["gb"][size>0],minlength=d["nb"])
    return 1/(size[gid]*groups[blocks]*len(np.unique(blocks)))


def check():
    ns, trait = input_data()
    orig=[ns["ix"][i] for i in ns["roster"]]
    a,b=ns["A"],ns["B"]
    known=np.isin(b["sa"],orig)&np.isin(b["sb"],orig)
    common=np.unique(np.r_[b["sa"][known],b["sb"][known]]).tolist()
    ia=np.isin(a["sa"],common)&np.isin(a["sb"],common)
    out={}
    for name, d, ids, use in [("upstream_europe",a,orig,np.ones(len(a["sa"]),bool)),
                               ("common_europe",a,common,ia),("common_north",b,common,known)]:
        reference=np.ones(len(a["sa"]),bool) if name=="upstream_europe" else ia
        sd=a["raw"][np.unique(np.r_[a["ca"][reference],a["cb"][reference]])].std(0)
        keys=[ns["taxa"][i] for i in ids]
        ar=trait.loc[keys,"AR"].to_numpy()
        az=(ar-ar.mean())/ar.std()
        m=Model(d,ids,use,az,sd)
        direct=dense(d,ids,use,az,sd)
        w=weights(d,use)
        ws=m.weights("block",np.ones(len(m.block_ids)))
        err_weight=float(np.max(abs(w-ws)))
        assert err_weight<1e-14
        def obj(p):
            h=direct@p
            return w@np.logaddexp(0,-h)+.1*(p@p),direct.T@(-w*expit(-h))+.2*p
        opt=minimize(obj,np.zeros(direct.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        assert opt.success
        slope,p,_=m.fit(ws)
        h=m.X@m.features(p).ravel()
        err_h=float(np.max(abs(direct@opt.x-h)))
        err_slope=float(np.max(abs(opt.x[-len(ids):]*.1/sd[-1]-slope)))
        assert err_h<5e-7 and err_slope<1e-7
        item={"max_weight_error":err_weight,"max_logit_error":err_h,"max_slope_error":err_slope}
        if name=="upstream_europe":
            north=dense(b,ids,known,az,sd)
            score=float(weights(b,known)@(-np.logaddexp(0,-(north@p))))
            original=json.loads((HERE.parent/"input/northern_transfer/report.json").read_text())["known_species_transfer"]["scores"]["flex_profile"]
            item["upstream_archived_profile_score"]=original
            item["replayed_profile_score"]=score
            assert abs(original-score)<1e-7
        out[name]=item
    print(json.dumps(out,indent=2))
    (HERE/"result/validation.json").write_text(json.dumps(out,indent=2))


if __name__=="__main__":
    check()
