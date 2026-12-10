import collections, hashlib, io, json, math, pathlib, zipfile
import numpy as np
from scipy.io import loadmat
from scipy.special import expit
from scipy.optimize import minimize
H=lambda b:hashlib.sha256(b).hexdigest()
spec={"Ese":(2800,"6cdb7be40f0075dcf4bfd920711389227163d9f8d9aaf905169f08c1acb0b23c"),"Primus":(2274,"d4c09a4e1a1711a9cd9541c546ba6cc1324d97293f61d1fc789ef410f572aa9b"),"Secundus":(2902,"5ff181baf53503425919e69bfb90cf03e3abb0a40ef57f21cabce77a7b9c7d7c")}
raw={}; audit={}; rounding=0.
with zipfile.ZipFile("recovered/baier.zip") as z:
    assert z.testzip() is None
    nested=z.read("DataS1.zip");assert H(nested)=="c0c99bdd293716be866a24f954535df5109389cfc5aca464d9c8706bf7f3ce18"
    with zipfile.ZipFile(io.BytesIO(nested)) as q:
        assert q.testzip() is None
        for name,(n,sha) in spec.items():
            b=q.read("data_deposit/psychophysical_data/Wagenhaeuser_etal_2020_dr_psychophy_"+name+".mat")
            assert H(b)==sha
            v=loadmat(io.BytesIO(b))["result"];assert v.shape==(8,n+1)
            v=v[:,1:].T
            finite=np.isfinite(v[:,[1,2,3,4,5,7]]).all(axis=1)
            valid_side=np.isin(v[:,4],[1,2])&np.isin(v[:,5],[1,2])
            positive=(v[:,2]>=0)&(v[:,7]>0)
            keep=finite&valid_side&positive
            audit[name]={"raw":n,"nonfinite":int((~finite).sum()),"invalid_side_after_finite":int((finite&~valid_side).sum()),"invalid_geometry_after_side":int((finite&valid_side&~positive).sum()),"valid":int(keep.sum())}
            v=v[keep].copy()
            cols=[1,2,3,7]
            rounding=max(rounding,float(np.max(np.abs(v[:,cols]-np.round(v[:,cols],6)))))
            v[:,cols]=np.round(v[:,cols],6)
            raw[name]=v
            audit[name]["target_counts"]={str(float(k)):int((v[:,7]==k).sum()) for k in np.unique(v[:,7])}
            audit[name]["reference_counts_target025"]={str(float(k)):int(((v[:,1]==k)&(v[:,7]==.25)).sum()) for k in np.unique(v[v[:,7]==.25,1])}
refs=set.intersection(*(set(v[v[:,7]==.25,1]) for v in raw.values()))
out={"audit":audit,"max_rounding_error":rounding,"raw_total":sum(n for n,_ in spec.values())}
if not refs:
    out["stop"]="no common reference at target multiplier .25"
    pathlib.Path("RESULT.json").write_text(json.dumps(out,indent=2));print("RESULT_JSON",json.dumps(out));raise SystemExit(0)
ref=min(refs,key=lambda r:(-min(int(((v[:,1]==r)&(v[:,7]==.25)).sum()) for v in raw.values()),r))
out["reference_delay"]=float(ref)
cells={}
for name,v in raw.items():
    v=v[(v[:,1]==ref)&(v[:,7]==.25)]
    g=collections.defaultdict(lambda:[0,0])
    for x in v:
        key=(float(x[2]),float(x[3]));g[key][0]+=1;g[key][1]+=int(x[4]==x[5])
    cells[name]=dict(g);audit[name]["selected_trials"]=int(len(v));audit[name]["selected_cells"]=len(g)
common=sorted(set.intersection(*(set(k for k,c in g.items() if c[0]>=10) for g in cells.values())))
strengths={a for _,a in common if len({g for g,b in common if b==a})>=3}
first=[(g,a) for g,a in common if a in strengths]
geometries={g for g,_ in first if len({a for b,a in first if b==g})>=3}
primary=[(g,a) for g,a in first if g in geometries]
def desc(ks):
    return {"cells":len(ks),"imd":sorted({g for g,a in ks}),"attenuation":sorted({a for g,a in ks}),"counts":{n:sum(cells[n][k][0] for k in ks) for n in spec}}
out["support"]={"common":desc(common),"primary":desc(primary)}
out["cell_counts_all"]={n:[{"imd":g,"attenuation":a,"trials":c[0],"correct":c[1]} for (g,a),c in sorted(d.items())] for n,d in cells.items()}
print("SUPPORT_JSON",json.dumps({"audit":audit,"reference_delay":float(ref),"support":out["support"]},sort_keys=True))
if len(primary)<12 or len({g for g,a in primary})<3 or len({a for g,a in primary})<3:
    out["stop"]="common matched condition support gate"
    pathlib.Path("RESULT.json").write_text(json.dumps(out,indent=2));print("RESULT_JSON",json.dumps(out,separators=(",",":")));raise SystemExit(0)
def equal_contrast(ks):
    shared=[a for a in sorted({a for g,a in ks}) if any(g<=1.6 and b==a for g,b in ks) and any(g>=3 and b==a for g,b in ks)]
    ans={}
    for n in spec:
        v=[]
        for a in shared:
            low=[cells[n][k][1]/cells[n][k][0] for k in ks if k[1]==a and k[0]<=1.6]
            high=[cells[n][k][1]/cells[n][k][0] for k in ks if k[1]==a and k[0]>=3]
            v.append({"attenuation":a,"low":float(np.mean(low)),"high":float(np.mean(high)),"gain":float(np.mean(high)-np.mean(low))})
        ans[n]={"cells":v,"gain":float(np.mean([x["gain"] for x in v])) if v else None}
    return {"strengths":shared,"bats":ans}
def get_x(ks,model,center,scale):
    a=(np.array([k[1] for k in ks])-center[0])/scale[0]
    g=(np.log1p(np.array([k[0] for k in ks]))-center[1])/scale[1]
    x=[np.ones(len(ks))]
    if model in ("A","AG","AGI"):x.append(a)
    if model in ("G","AG","AGI"):x.append(g)
    if model=="AGI":x.append(a*g)
    return np.column_stack(x)
def fit(X,y,lam):
    pen=np.ones(X.shape[1])*lam;pen[0]=0
    def obj(b):
        e=X@b;p=expit(e)
        return float(np.mean(np.logaddexp(0,e)-y*e)+.5*np.sum(pen*b*b)),X.T@(p-y)/len(y)+pen*b
    b=np.zeros(X.shape[1])
    for _ in range(100):
        loss,g=obj(b)
        if np.max(np.abs(g))<=1e-9:break
        p=expit(X@b)
        h=(X.T*(p*(1-p)))@X/len(y)+np.diag(pen)
        s=np.linalg.solve(h,g)
        step=1.
        while obj(b-step*s)[0]>loss-1e-4*step*float(g@s)+1e-14 and step>1e-10:step*=.5
        b-=step*s
    loss,g=obj(b)
    assert np.max(np.abs(g))<=1e-7, g
    return b,float(np.max(np.abs(g)))
def calc(ks,lam):
    a=np.array([k[1] for k in ks]);g=np.log1p([k[0] for k in ks]);center=[a.mean(),g.mean()];scale=[a.std() or 1,g.std() or 1]
    rows=[]
    for n in spec:
        train=[m for m in spec if m!=n]
        te=np.array([cells[n][k][1]/cells[n][k][0] for k in ks])
        tr=np.concatenate([[cells[m][k][1]/cells[m][k][0] for k in ks] for m in train])
        for model in ["N","A","G","AG","AGI"]:
            X=get_x(ks,model,center,scale);Xtr=np.vstack([X for m in train])
            b,res=fit(Xtr,tr,lam)
            p=expit(X@b);eta=X@b
            ce=np.logaddexp(0,eta)-te*eta
            br=te*(1-p)**2+(1-te)*p**2
            rows.append({"bat":n,"model":model,"coef":b.tolist(),"gradient":res,"ce":float(ce.mean()),"brier":float(br.mean()),"cells":[{"imd":k[0],"attenuation":k[1],"n":cells[n][k][0],"correct":cells[n][k][1],"observed":float(y),"p":float(pr),"ce":float(c),"brier":float(z)} for k,y,pr,c,z in zip(ks,te,p,ce,br)]})
    summary={}
    for model in ["N","A","G","AG","AGI"]:
        d=[r for r in rows if r["model"]==model];summary[model]={"ce":float(np.mean([r["ce"] for r in d])),"brier":float(np.mean([r["brier"] for r in d])),"by_bat":{r["bat"]:{"ce":r["ce"],"brier":r["brier"]} for r in d}}
    return {"summary":summary,"folds":rows}
out["contrasts"]={"primary":equal_contrast(primary),"all_common":equal_contrast(common)}
out["scores"]={scope:{str(lam):calc(ks,lam) for lam in [.01,.1,.001]} for scope,ks in [("primary",primary),("all_common",common)]}
small={"contrasts":out["contrasts"],"scores":{s:{l:v["summary"] for l,v in r.items()} for s,r in out["scores"].items()}}
print("SUMMARY_JSON",json.dumps(small,separators=(",",":")))
pathlib.Path("RESULT.json").write_text(json.dumps(out,indent=2,sort_keys=True))
# Archive all predictions in artifact, plus lossless compressed log payload for verified connected readback
import gzip,base64
b=pathlib.Path("RESULT.json").read_bytes();print("RESULT_HASH",H(b),len(b));print("RESULT_GZIP_BASE64",base64.b64encode(gzip.compress(b,mtime=0)).decode())
