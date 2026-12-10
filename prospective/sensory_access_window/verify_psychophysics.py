import collections, hashlib, io, json, math, pathlib, zipfile
import numpy as np
from scipy.io import loadmat
from scipy.special import expit
from scipy.optimize import minimize
r=json.loads(pathlib.Path("scores/RESULT.json").read_text())
checks=0;maxerr=0.
def ck(a,b,tol=1e-8):
    global checks,maxerr
    d=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert np.isfinite(d) and d<=tol,(a,b,d)
    checks+=int(np.asarray(a).size);maxerr=max(maxerr,d)
assert hashlib.sha256(pathlib.Path("scores/RESULT.json").read_bytes()).hexdigest()=="005165e8ffbb60a0f1276bd978a49110ae11d6959a890743d746a55734a6bd47"
names=["Ese","Primus","Secundus"]; raw={}
with zipfile.ZipFile("source/baier.zip") as z:
    with zipfile.ZipFile(io.BytesIO(z.read("DataS1.zip"))) as q:
        for n in names:
            x=loadmat(io.BytesIO(q.read("data_deposit/psychophysical_data/Wagenhaeuser_etal_2020_dr_psychophy_"+n+".mat")))["result"][:,1:].T
            d=collections.Counter()
            for v in x:
                if not all(math.isfinite(v[i]) for i in [1,2,3,4,5,7]) or v[4] not in [1,2] or v[5] not in [1,2] or v[2]<0 or v[7]<=0:continue
                if round(v[1],6)==r["reference_delay"] and round(v[7],6)==.25:
                    d[(round(v[2],6),round(v[3],6),int(v[4]==v[5]))]+=1
            raw[n]=d
            for c in r["cell_counts_all"][n]:
                k=(c["imd"],c["attenuation"])
                ck(c["trials"],d[k+(0,)]+d[k+(1,)])
                ck(c["correct"],d[k+(1,)])
            ck(sum(d.values()),r["audit"][n]["selected_trials"])
refits=0;maxrefit=0.;maxgrad=0.
for scope, penalties in r["scores"].items():
    for l,z in penalties.items():
        lam=float(l)
        for f in z["folds"]:
            n=f["bat"];model=f["model"];cs=f["cells"];ks=[(v["imd"],v["attenuation"]) for v in cs]
            d=np.array([k[1] for k in ks]);g=np.log1p([k[0] for k in ks])
            a=(d-d.mean())/(d.std() or 1);b=(g-g.mean())/(g.std() or 1)
            xx=[np.ones(len(cs))]
            if model in ["A","AG","AGI"]:xx.append(a)
            if model in ["G","AG","AGI"]:xx.append(b)
            if model=="AGI":xx.append(a*b)
            X=np.array(xx).T
            observed=np.array([raw[n][k+(1,)]/(raw[n][k+(1,)]+raw[n][k+(0,)]) for k in ks])
            ck(observed,[v["observed"] for v in cs])
            coef=np.array(f["coef"]);p=expit(X@coef)
            ck(p,[v["p"] for v in cs])
            ce=-observed*np.log(p)-(1-observed)*np.log1p(-p)
            br=observed*(1-p)**2+(1-observed)*p**2
            ck(ce,[v["ce"] for v in cs]);ck(br,[v["brier"] for v in cs])
            ck(ce.mean(),f["ce"]);ck(br.mean(),f["brier"])
            tr=[m for m in names if m!=n];Xt=np.vstack([X,X])
            yt=np.array([raw[m][k+(1,)]/(raw[m][k+(1,)]+raw[m][k+(0,)]) for m in tr for k in ks])
            pen=np.r_[0.,np.repeat(lam,len(coef)-1)]
            def fg(c):
                eta=Xt@c;p=expit(eta)
                return np.mean(np.logaddexp(0,eta)-yt*eta)+.5*np.sum(pen*c*c),Xt.T@(p-yt)/len(yt)+pen*c
            res=minimize(fg,np.zeros_like(coef),jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":500})
            gr=float(np.max(np.abs(fg(res.x)[1])));assert gr<1e-7,(res.message,gr)
            delta=float(np.max(np.abs(expit(X@res.x)-p)));assert delta<1e-6,delta
            maxrefit=max(maxrefit,delta);maxgrad=max(maxgrad,gr);refits+=1
        for model,s in z["summary"].items():
            fs=[f for f in z["folds"] if f["model"]==model]
            ck(np.mean([f["ce"] for f in fs]),s["ce"])
            ck(np.mean([f["brier"] for f in fs]),s["brier"])
for scope,z in r["contrasts"].items():
    for n,c in z["bats"].items():
        ck(np.mean([a["high"]-a["low"] for a in c["cells"]]),c["gain"])
print("VERIFY_JSON",json.dumps({"checks":checks,"max_error":maxerr,"independent_bfgs_refits":refits,"max_refit_probability_difference":maxrefit,"max_refit_gradient":maxgrad,"sha256":"005165e8ffbb60a0f1276bd978a49110ae11d6959a890743d746a55734a6bd47"}))
