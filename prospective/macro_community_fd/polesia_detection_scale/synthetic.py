"""Synthetic oracle diagnostic. No bat observations used."""
import hashlib,io,json,subprocess,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit,gammaln,xlogy
from scipy.optimize import minimize
from scipy.stats import spearmanr
from run_gate import scale,LEGACY,member,sha

OUT=Path("polesia_synthetic_result.json")
GRAINS=(1,2,5,10)
NREP=4000
SEED=20261202
def save(out):
    OUT.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("SYNTHETIC_STAGE="+out["status"],flush=True)
def contexts(o):
    p=LEGACY/"POLESIA_GEDI_GRID_REQUEST_V1.json"
    assert sha(p.read_bytes())=="14e3dc1d12a17ea1ed155790e6ac558f58f7a6a40746b2702ec228ed4f365b22"
    coords=np.asarray(json.loads(p.read_text()),dtype=np.int64)
    assert coords.shape==(160,2)
    archive=subprocess.run(["gh","api","repos/zuizui0223/batter/actions/artifacts/15072056242/zip"],
                          capture_output=True,check=True,timeout=120).stdout
    assert sha(archive)=="a2ab0adeb9fbadba34e3f6345c48916ee457bd4a34561d465116a0b8e7cc3bdb"
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        assert z.testzip() is None
        gb=member(z,"cell_gedi_profiles.csv.gz")
    assert sha(gb)=="f39a3b5cfe9effd759fb6270527786530cd91464f0b11172b33eb8a546a71c87"
    g=pd.DataFrame(coords,columns=["cell_x","cell_y"]).merge(pd.read_csv(io.BytesIO(gb),compression="gzip"),on=["cell_x","cell_y"],validate="one_to_one")
    assert len(g)==160
    eligible=g.gedi_support.astype(str).str.lower().eq("true").to_numpy()
    assert eligible.sum()==142
    # The function includes exact native source area integration.
    native=scale.fetch_gvsm(coords,o)
    arr=scale.integrate(coords,native,o)
    mask=eligible.copy()
    for k in GRAINS:mask&=np.isfinite(arr[k][0])&np.isfinite(arr[k][1])
    coords=coords[mask]
    raw=np.column_stack([arr[k][0][mask] for k in GRAINS])
    assert len(raw)==125 and len(np.unique(coords//25,axis=0))==29
    return raw,coords

def pmf(psi,p,K):
    """One latent use state per site; constant p conditional on use."""
    n=len(psi);k=np.arange(K+1)[None,:]
    P=np.clip(p[:,None],1e-12,1-1e-12)
    U=np.clip(psi[:,None],1e-12,1-1e-12)
    coeff=gammaln(K+1)-gammaln(k+1)-gammaln(K-k+1)
    dist=U*np.exp(coeff+xlogy(k,P)+xlogy(K-k,1-P))
    dist[:,0]+=1-U[:,0]
    assert dist.shape==(n,K+1) and np.max(abs(dist.sum(axis=1)-1))<1e-10
    assert (dist>0).all()
    return dist

def predict(x,K,tag,theta):
    n=len(x);a,b=theta[:2]
    u=np.full(n,a);p=np.full(n,b)
    if tag!="N":
        col=GRAINS.index(int(tag[1:]))
        if tag[0]=="O":u+=theta[2]*x[:,col]
        else:p+=theta[2]*x[:,col]
    return pmf(expit(u),expit(p),K)

def oracle(x,K,tag,target):
    d=2 if tag=="N" else 3
    def loss(z):
        pred=predict(x,K,tag,z)
        return -float((target*np.log(pred)).sum(axis=1).mean())
    starts=[np.zeros(d),np.array([0.,-1.1]+([.7] if d==3 else [])),
            np.array([1.,-1.]+([-.7] if d==3 else [])),
            np.array([-1.,1.]+([.7] if d==3 else []))]
    candidates=[minimize(loss,z,method="L-BFGS-B",bounds=[(-12,12)]*d,
                        options={"ftol":1e-13,"gtol":1e-8,"maxiter":500}) for z in starts]
    good=[r for r in candidates if np.isfinite(r.fun)]
    assert good
    best=min(good,key=lambda r:r.fun)
    return predict(x,K,tag,best.x),best

def trial(x,K,p0,truth,seed):
    tags=["N"]+[a+str(g) for a in ("O","D") for g in GRAINS]
    theta=np.array([0.,np.log(p0/(1-p0)),np.log(2)])
    target=predict(x,K,truth,theta)
    entropy=-float((target*np.log(target)).sum(axis=1).mean())
    predictions=[];kls={};fit_status={}
    for tag in tags:
        pr,res=oracle(x,K,tag,target)
        kl=float((target*(np.log(target)-np.log(pr))).sum(axis=1).mean())
        assert kl>=-1e-10
        if tag==truth:
            assert kl<1e-7,("true candidate exact recovery",K,p0,truth,kl)
            # Use the true distribution rather than numerical optimizer noise
            # for oracle comparisons. It is the known data-generating model.
            pr=target.copy();kl=0.
        predictions.append(pr);kls[tag]=max(0.,kl)
        fit_status[tag]={"optimizer_success":bool(res.success),"objective":float(res.fun)}
    rng=np.random.default_rng(seed)
    uniforms=rng.random((NREP,len(x)))
    counts=(uniforms[:,:,None]>np.cumsum(target,axis=1)[None,:,:]).sum(axis=2)
    assert counts.max()<=K
    logscore=np.column_stack([np.log(pr)[np.arange(len(x))[None,:],counts].sum(1) for pr in predictions])
    it=tags.index(truth)
    wrongchan=[i for i,t in enumerate(tags) if t!="N" and t[0]!=truth[0]]
    wrongscale=[i for i,t in enumerate(tags) if t!="N" and t[0]==truth[0] and t!=truth]
    allwrong=[i for i in range(len(tags)) if i!=it]
    def beats(others):
        margin=logscore[:,it]-np.max(logscore[:,others],axis=1)
        return float(np.mean(margin>1e-9))
    def closest(indices):
        return min((tags[i] for i in indices),key=lambda z:kls[z])
    chan=closest(wrongchan);scl=closest(wrongscale)
    def pairwise(other):
        margin=logscore[:,it]-logscore[:,tags.index(other)]
        return float(np.mean(margin>1e-9)+.5*np.mean(abs(margin)<=1e-9))
    return {"nights":K,"baseline_detection":p0,"truth":truth,"beta":float(theta[2]),
            "expected_entropy_nats_per_site":entropy,"KL_by_candidate":kls,
            "closest_wrong_channel":chan,"wrong_channel_KL_per_site":kls[chan],
            "closest_wrong_scale":scl,"wrong_scale_KL_per_site":kls[scl],
            "oracle_true_beats_all_wrong_channels":beats(wrongchan),
            "oracle_true_beats_all_other_scales_same_channel":beats(wrongscale),
            "oracle_true_beats_all_alternatives":beats(allwrong),
            "oracle_pairwise_true_vs_closest_channel":pairwise(chan),
            "oracle_pairwise_true_vs_closest_scale":pairwise(scl),
            "population_fit_status":fit_status}

def main():
    o={"status":"START","scope":"synthetic known-parameter oracle diagnostic; NO bat observations, NO ecological inference, NO finite-sample power claim",
       "seed":SEED,"replicates_per_scenario":NREP,"grains_km":list(GRAINS)}
    save(o)
    try:
        raw,coords=contexts(o)
        sd=raw.std(0)
        assert np.all(sd>0)
        x=(raw-raw.mean(0))/sd
        o["environment_design"]={"synthetic_sites":len(x),"candidate_25km_blocks":len(np.unique(coords//25,axis=0)),
          "R50_sd":sd.tolist(),"R50_pearson":np.corrcoef(raw.T).tolist(),"R50_spearman":spearmanr(raw,axis=0).statistic.tolist(),
          "unique_context_cells":{str(g):len(np.unique(coords//g,axis=0)) for g in GRAINS},
          "note":"125 environment candidate cells, not verified 125 observed survey histories"}
        o["status"]="SCENARIOS";o["scenarios"]=[];save(o)
        for K in (1,3,6,10):
            for p0 in (.25,.60):
                for truth in ("O1","O10","D1","D10"):
                    seed=np.random.SeedSequence([SEED,K,int(p0*100),int(truth[0]=="D"),int(truth[1:])])
                    v=trial(x,K,p0,truth,seed);o["scenarios"].append(v)
                    print("SYNTHETIC_SCENARIO="+json.dumps({k:v[k] for k in ("nights","baseline_detection","truth","closest_wrong_channel","wrong_channel_KL_per_site","closest_wrong_scale","wrong_scale_KL_per_site","oracle_true_beats_all_wrong_channels","oracle_true_beats_all_other_scales_same_channel","oracle_true_beats_all_alternatives")},allow_nan=False),flush=True)
            save(o)
        o["status"]="COMPLETE_SYNTHETIC";save(o)
        print("SYNTHETIC_FINAL="+json.dumps({"environment_design":o["environment_design"],"scenarios":o["scenarios"]},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;o["error"]=str(e)[:180];save(o);raise
if __name__=="__main__":main()
