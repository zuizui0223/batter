"""Block and provider cluster refits of the frozen European paired-label ridge model.

Run with BLAS threads set to one. Inputs and original model source are relative
to this script. Only aggregated outputs are written to results/. Sampling units
are fixed before fitting and all species must occur for a complete-vector draw.
"""
import argparse
import json
import os
import pathlib
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
import pandas as pd
from scipy.linalg import helmert
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.special import expit


HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "results"
RIDGE = 0.1
SEED = 20261129
AXES = ("r50", "pavd")


class EuropeanModel:
    def __init__(self):
        # Reuse the actual, checksummed inputs and the exact frozen pair sampler,
        # support checks, taxon/projector and fold construction. Stop before fits.
        source = HERE / "src/gedi_strict_source_block_v1.py"
        marker = 'names=["neutral","TLG","TLG+R50","TLG+PAVD","TLG+R50+PAVD"]'
        contents = source.read_text()
        assert contents.count(marker) == 1
        ns = {"__file__": str(source)}
        old = os.getcwd()
        os.chdir(HERE / "data")
        try:
            exec(compile(contents.split(marker)[0], str(source), "exec"), ns)
        finally:
            os.chdir(old)
        eligible = ns["mask"]
        self.species = ns["roster"]
        self.raw = ns["raw"]
        self.ca, self.cb = ns["ca"][eligible], ns["cb"][eligible]
        self.sa, self.sb = ns["sa"][eligible], ns["sb"][eligible]
        self.group = ns["gi"][eligible]
        self.block = ns["block"][eligible]
        self.provider = ns["src"][eligible]
        self.spacefold, self.sourcefold = ns["fold"][eligible], ns["sf"][eligible]
        self.P, self.az = ns["P"], ns["az"]
        self.n = len(self.species)
        self.k = self.raw.shape[1]
        self.labels = [f"{axis}:{key}" for axis in AXES for key in self.species]
        self.ref = json.loads((HERE / "data/reference/gedi_strict_source_block/report.json").read_text())
        assert self.species == self.ref["species_keys"]
        self.names = {row["species_key"]:row["species"] for row in self.ref["species_slopes"]}
        self.G = np.max(self.group) + 1
        self.group_block = np.zeros(self.G, dtype=int)
        self.group_block[self.group] = self.block
        self.count_group = np.bincount(self.group, minlength=self.G)
        self.live_blocks, self.live_providers = np.unique(self.block), np.unique(self.provider)
        assert len(self.group) == 28284 and len(self.live_blocks) == 48 and len(self.live_providers) == 36
        # The frozen ridge coefficients live on species x covariate rows. The
        # shared-AR nuisance channel and projected baseline terms are transformed
        # before multiplying by the sparse plus/minus observed-species design.
        d = self.raw[self.ca] - self.raw[self.cb]
        col = np.column_stack([self.sa[:,None]*self.k+np.arange(self.k),
                               self.sb[:,None]*self.k+np.arange(self.k)]).astype("int32")
        data = np.column_stack([d, -d])
        ptr = np.arange(0, data.size+1, self.k*2, dtype="int32")
        self.X = csr_matrix((data.ravel(), col.ravel(), ptr), shape=(len(d),self.n*self.k))
        self.X.eliminate_zeros()
        self.tX = self.X.T.tocsr()
        self.dimension = (self.k-2)*(self.n+1)+2*self.n

    def weights(self, copies):
        # copies count the multiplicity of each selected cluster. Within a spatial
        # replicate each block-copy carries equal weight; under provider sampling
        # each block remains equally weighted and repeated provider-groups count
        # independently within it.
        mode, ids, mult = copies
        if mode == "spatial":
            group_n = np.bincount(self.group_block[self.count_group > 0],
                                  minlength=self.block.max()+1)
            w = mult[self.block] / (mult[ids].sum()*group_n[self.block]*self.count_group[self.group])
        elif mode == "provider":
            n_by_group = np.zeros(self.G)
            n_by_group[self.group] = mult[self.provider]
            block_count = np.bincount(self.group_block, weights=n_by_group, minlength=self.block.max()+1)
            den = block_count[self.block] * self.count_group[self.group] * np.count_nonzero(block_count)
            w = np.divide(mult[self.provider], den, out=np.zeros(len(self.group)), where=den>0)
        else:
            mask = mult
            gn = np.bincount(self.group[mask], minlength=self.G)
            count = np.bincount(self.group_block[gn>0], minlength=self.block.max()+1)
            w = np.zeros(len(mask))
            w[mask] = 1/(count[self.block[mask]]*gn[self.group[mask]]*np.count_nonzero(count))
        assert np.isclose(w.sum(),1)
        return w

    def fit(self,w, start=None, evaluate=False):
        m=w>0
        endpoints=np.unique(np.concatenate([self.ca[m],self.cb[m]]))
        # Endpoint cells are identified by actual geographic cell ID, as in the
        # frozen estimator. Repeated clusters affect weights, not geographic ID.
        sd=self.raw[endpoints].std(axis=0)
        inv=np.divide(1,sd,out=np.zeros(self.k),where=sd>1e-12)
        n,k=self.n,self.k
        def effective(params):
            base=params[:n*(k-2)].reshape(n,k-2)
            trait=params[n*(k-2):-(2*n)]
            slopes=params[-2*n:].reshape(2,n).T
            return np.column_stack([self.P@base+self.az[:,None]*trait,slopes])*inv
        def objective(params):
            score=self.X@effective(params).ravel()
            # logaddexp can be restricted to represented observations
            loss=w[m]@np.logaddexp(0.,-score[m])+RIDGE*(params@params)
            grad=(self.tX@(-w*expit(-score))).reshape(n,k)*inv
            aggregate=np.concatenate([(self.P.T@grad[:,:-2]).ravel(),self.az@grad[:,:-2],grad[:,-2:].T.ravel()])
            return loss,aggregate+2*RIDGE*params
        params=np.zeros(self.dimension) if start is None else start
        opt=minimize(objective,params,jac=True,method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        if not opt.success or not np.isfinite(opt.x).all():
            raise RuntimeError(opt.message)
        slopes=effective(opt.x)[:,-2:].T*.1
        assert np.max(np.abs(slopes.sum(axis=1)))<1e-8
        info={"nit":int(opt.nit),"max_abs_gradient":float(np.max(np.abs(opt.jac))),"n_species":int(len(np.unique(np.r_[self.sa[m],self.sb[m]]))),
              "n_cells":int(len(endpoints)),"n_blocks":len(np.unique(self.block[m])),"n_providers":len(np.unique(self.provider[m]))}
        linear=self.X@effective(opt.x).ravel() if evaluate else None
        return slopes.ravel(),opt.x,info,linear

    def replay(self):
        max_score=0.;max_slope=0.;checks=[]
        for family in ("spatial","strict"):
            for ref in self.ref[family]["splits"]:
                if family=="spatial":
                    split=int(ref["fold"])-1; test=self.spacefold==split; train=~test
                else:
                    b,p=ref["fold"].split("_")
                    ib=int(b.removeprefix("block"))-1;ip=int(p.removeprefix("source"))-1
                    train=(self.spacefold!=ib)&(self.sourcefold!=ip);test=(self.spacefold==ib)&(self.sourcefold==ip)
                ws=self.weights(("mask",None,train));wt=self.weights(("mask",None,test))
                sl,_,info,h=self.fit(ws,evaluate=True)
                score=wt@(-np.logaddexp(0,-h))
                refsl=np.r_[ref["coefficients"]["r50_per_0.1"],ref["coefficients"]["pavd_fraction_per_0.1"]]
                se=abs(score-ref["scores"]["TLG+R50+PAVD"]);ce=max(abs(sl-refsl))
                max_score=max(max_score,se);max_slope=max(max_slope,ce)
                checks.append({"family":family,"fold":ref["fold"],"score_abs_error":float(se),"slope_max_abs_error":float(ce)})
        assert max_score<1e-7 and max_slope<2e-6,(max_score,max_slope)
        return {"folds":checks,"max_score_error":float(max_score),"max_slope_error":float(max_slope)}


def one(task):
    mode,seq=task
    key=0 if mode=="spatial" else 1
    pool=MODEL.live_blocks if key==0 else MODEL.live_providers
    rng=np.random.default_rng(np.random.SeedSequence([SEED,key,seq]))
    chosen=rng.choice(pool,len(pool),replace=True)
    mult=np.bincount(chosen,minlength=int(pool.max()+1))
    w=MODEL.weights((mode,pool,mult))
    slopes,_,info,_=MODEL.fit(w,start=FULL)
    return mode,seq,slopes,info


def save_mode(mode,rows):
    rows=sorted(rows,key=lambda r:r[1])
    diag=pd.DataFrame([{"draw":n,**d} for _,n,_,d in rows])
    diag.to_csv(OUT/(mode+"_diagnostics.csv"),index=False)
    draws=np.stack([sl for _,_,sl,d in rows if d["n_species"]==MODEL.n])
    # Never assign a data-informed zero for a species missing from a replicate.
    labels=MODEL.labels
    df=pd.DataFrame(draws,columns=labels)
    df.to_csv(OUT/(mode+"_draws.csv"),index=False)
    df.cov().to_csv(OUT/(mode+"_covariance.csv"))
    H=helmert(MODEL.n,full=False)
    cn=[f"{axis}:H{i+1}" for axis in AXES for i in range(MODEL.n-1)]
    cdraws=np.column_stack([draws[:,j*MODEL.n:(j+1)*MODEL.n]@H.T for j in range(2)])
    pd.DataFrame(cdraws,columns=cn).cov().to_csv(OUT/(mode+"_contrast_covariance.csv"))
    qs=np.quantile(draws,[.025,.5,.975],axis=0).T
    summary=pd.DataFrame({"axis_species":labels,"se":draws.std(0,ddof=1),"q025":qs[:,0],"median":qs[:,1],"q975":qs[:,2]})
    summary.to_csv(OUT/(mode+"_intervals.csv"),index=False)
    return {"attempted":len(rows),"converged":len(rows),"complete_vectors":len(df),"min_taxa_in_all_draws":int(diag.n_species.min()),
            "maximum_gradient":float(diag.max_abs_gradient.max()),"maximum_iterations":int(diag.nit.max()),
            "min_eigenvalue_26d":float(np.linalg.eigvalsh(np.cov(cdraws,rowvar=False))[0])}


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--draws",type=int,default=999);parser.add_argument("--workers",type=int,default=6)
    args=parser.parse_args();OUT.mkdir(exist_ok=True)
    MODEL=EuropeanModel()
    replay=MODEL.replay()
    (OUT/"replay.json").write_text(json.dumps(replay,indent=2))
    point,FULL,info,_=MODEL.fit(MODEL.weights(("mask",None,np.ones(len(MODEL.sa),dtype=bool))))
    frame=pd.DataFrame([{"species_key":k,"species":MODEL.names[k],"axis":a,"estimate":point[j*MODEL.n+i]} for j,a in enumerate(AXES) for i,k in enumerate(MODEL.species)])
    frame.to_csv(OUT/"point.csv",index=False)
    pd.DataFrame(helmert(MODEL.n,full=False),columns=MODEL.species,index=[f"H{i}" for i in range(1,MODEL.n)]).to_csv(OUT/"helmert.csv")
    print("replay",replay["max_score_error"],replay["max_slope_error"],"point",info,flush=True)
    rows={"spatial":[],"provider":[]}
    with ProcessPoolExecutor(max_workers=args.workers,mp_context=get_context("fork")) as pool:
        for mode in rows:
            for result in pool.map(one,[(mode,i) for i in range(args.draws)],chunksize=4):
                rows[mode].append(result)
                if len(rows[mode]) in {250,500,args.draws}:
                    receipt=save_mode(mode,rows[mode])
                    print(mode,receipt,flush=True)
    (OUT/"run.json").write_text(json.dumps({"seed":SEED,"full":info,"results":{mode:save_mode(mode,r) for mode,r in rows.items()},
      "weighting":"equal selected block copies, equal species-pair/source/year groups within block, equal constructed pair within group; provider resampling multiplies group copies within each block",
      "scaling":"unweighted unique original endpoint cells present in each draw; duplicate sampled clusters do not create new geographic cell identifiers",
      "ridge":RIDGE,"units":"relative log recorded-label odds per +0.1 raw vegetation fraction, 14-taxon sum-zero, independent common absolute slope unidentifiable",
      "partial_vectors":"full penalized estimator requires observation of all 14 taxa for inference; counted but excluded when a taxon had no observations in a draw",
      "limits":["conditional on spatial block or provider resampling scheme, fixed opportunistic archive and ridge penalty","no cross-region statistical independence or independent detection calibration","percentile intervals pointwise and not adjusted for multiple species","correlations between axes and species retained; draws across schemes are sensitivity analyses"],
      "feature_order":['bio1','bio4','bio5','bio6','bio12','bio15','landcover 10,20,30,40,50','RH98','elevation mean and SD','four LC100 forest classes','GEDI RH98,PAI,cover','R50','PAVD lower fraction']},indent=2))
