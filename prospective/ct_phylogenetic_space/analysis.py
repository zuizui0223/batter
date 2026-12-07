"""Dated-tree adjustment of GV8; no new biological observations."""
from pathlib import Path
import hashlib,io,json,re,zipfile
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.special import expit
from scipy.linalg import cho_factor,cho_solve
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
OUT=HERE/"results";OUT.mkdir(exist_ok=True)
SOURCE=Path("prior-gv8/prospective/ct_skeletal_source_transfer/GV8_RESULT.json")
GIT_HASH="585e17c6c507892754012fa1eb3ca315dd7e8d40"
ZIP_HASH="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
TREE_HASH="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
INDICES=list(range(25,1000,50))
SETTINGS=["primary","insect","edge0","Rmax","coarse"]
MODELS=["B","L","S","LS","P","PB","PL","PS","PLS"]
G,W=hermgauss(30);W=W/np.sqrt(np.pi)
AUDIT={"fits":0,"max_gradient":0.,"max_replay_error":0.,"max_prediction_variance":0.}
def need(x,m):
    if not x:raise RuntimeError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return s.lower().replace(" ","_")
def gv8():
    raw=SOURCE.read_bytes();need(hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()==GIT_HASH,"GV8 pin")
    obj=json.loads(raw)
    a=pd.DataFrame([x for x in obj["roster"] if x["eligible"]]).reset_index(drop=True)
    need((len(a),a.y.sum(),a.family.nunique(),int(a.coarse.sum()))==(62,14,12,33),"GV8 roster")
    need(a.species.is_unique,"species uniqueness")
    need(np.allclose(a.L,(np.log(a.D3)+np.log(a.D5))/2-np.log(a.R),rtol=0,atol=1e-12),"L replay")
    need(np.allclose(a.S,np.log(a.D3/a.D5),rtol=0,atol=1e-12),"S replay")
    need(np.allclose(a.Lmax,(np.log(a.D3)+np.log(a.D5))/2-np.log(a.Rmax),rtol=0,atol=1e-12),"Rmax replay")
    a["y"]=a.y.astype(int);a["size"]=np.log(a.R);a["sizemax"]=np.log(a.Rmax)
    for i,k in enumerate(["mass","AR","PF"]):a[k]=[x[i] if x is not None else np.nan for x in a.coarse_features]
    return a,obj
def trees(a):
    path=Path("dated.zip");need(sha(path.read_bytes())==ZIP_HASH,"tree release hash")
    with zipfile.ZipFile(path) as z:
        files=[x for x in z.namelist() if Path(x).name=="Complete_phylogeny.nex"]
        need(len(files)==1,"unique tree source");raw=z.read(files[0])
    need(sha(raw)==TREE_HASH,"NEXUS source hash")
    s=raw.decode("utf-8-sig")
    m=re.search(r"\btranslate\s+(.*?);",s,re.I|re.S);need(m is not None,"translation")
    trans={k:norm(v.strip("'\"")) for k,v in (q.strip().split(maxsplit=1) for q in m.group(1).strip().split(","))}
    need(len(set(trans.values()))==len(trans),"translation unique")
    newicks=re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",s,re.M|re.I);need(len(newicks)==1000,"tree count")
    a=a.copy();a["tree_match"]=a.species.isin(trans.values())
    a[["species","family","y","coarse","tree_match"]].to_csv(OUT/"tree_support.csv",index=False)
    matched=a[a.tree_match].reset_index(drop=True);coarse=matched[matched.coarse]
    support={"matched":len(matched),"unmatched":a.loc[~a.tree_match,"species"].tolist(),"families":matched.family.nunique(),"open":int(matched.y.sum()),"clutter":int((1-matched.y).sum()),"coarse":len(coarse),"coarse_families":coarse.family.nunique(),"coarse_open":int(coarse.y.sum()),"coarse_clutter":int((1-coarse.y).sum())}
    print("CT_PHYLO_SUPPORT",json.dumps(support),flush=True)
    need(len(matched)>=50 and matched.family.nunique()>=10 and matched.y.sum()>=10,"primary phylogenetic support stop")
    names=matched.species.tolist();N=len(names);K=[];audit=[]
    for index in INDICES:
        tree=Phylo.read(io.StringIO(newicks[index].strip()+";"),"newick")
        depths=tree.depths();found={}
        for leaf in tree.get_terminals():
            name=trans.get(leaf.name,norm(leaf.name))
            if name in names:
                need(name not in found,"duplicate tip");found[name]=leaf
        need(set(found)==set(names),"missing translated tip")
        leaves=[found[name] for name in names]
        paths=[[tree.root]+tree.get_path(leaf) for leaf in leaves]
        common=set(paths[0])
        for path in paths[1:]:common.intersection_update(path)
        crown=max(common,key=depths.get);base=depths[crown]
        tip=np.array([depths[x] for x in leaves]);H=float(np.median(tip)-base)
        need(H>0 and np.ptp(tip)<=1e-3,"ultrametric support")
        for path in paths:
            for node in path[1:]:need(node.branch_length is not None and np.isfinite(node.branch_length) and node.branch_length>=0,"branch length")
        C=np.eye(N)
        sets=[set(x) for x in paths]
        for i in range(N):
            for j in range(i):
                ancestor=max(sets[i]&sets[j],key=depths.get)
                C[i,j]=C[j,i]=(depths[ancestor]-base)/H
        eig=float(np.linalg.eigvalsh(C).min());need(eig>=-1e-8 and C.min()>=-1e-8 and C.max()<=1+1e-8,"invalid Brownian matrix")
        K.append(C);audit.append({"tree_index":index,"crown_age":H,"tip_depth_spread":float(np.ptp(tip)),"min_eigen":eig})
    K=np.stack(K);np.savez_compressed(OUT/"matched_phylogeny.npz",species=np.asarray(names),indices=INDICES,K=K)
    (OUT/"tree_audit.json").write_text(json.dumps({"support":support,"trees":audit},indent=2)+"\n")
    return matched,K,support
def choose(a,setting):
    if setting=="insect":return a[a.insect=="1"].copy()
    if setting=="edge0":return a[a.edge=="0"].copy()
    if setting=="coarse":return a[a.coarse].copy()
    return a.copy()
def cols(setting,model):
    c=[]
    m=model.removeprefix("P")
    if m:
        c=["sizemax" if setting=="Rmax" else "size"]
        if setting=="coarse":c+=["mass","AR","PF"]
        if "L" in m:c+=["Lmax" if setting=="Rmax" else "L"]
        if "S" in m:c+=["S"]
    return c
def fit(train,test,setting,model,K,tau):
    # Whitened latent Gaussian random effect. Fixed ridge same as GV8.
    useP=model.startswith("P");features=cols(setting,model)
    A=train[features].to_numpy(float);T=test[features].to_numpy(float)
    need(np.isfinite(A).all() and np.isfinite(T).all(),"trait support")
    mu=A.mean(0);sd=A.std(0);sd=np.where(sd>1e-12,sd,1)
    X=np.column_stack([np.ones(len(A)),(A-mu)/sd]);Z=np.column_stack([np.ones(len(T)),(T-mu)/sd])
    d=X.shape[1];n=len(X);y=train.y.to_numpy(float)
    pen=np.r_[0.,np.full(d-1,.1)]
    var=np.zeros(len(test))
    if useP:
        tr=train.index.to_numpy(int);te=test.index.to_numpy(int)
        C=K[np.ix_(tr,tr)]+1e-6*np.eye(n)
        chol=np.linalg.cholesky(C)
        cross=K[np.ix_(te,tr)]
        # Z effect = cross times L^{-T} times whitened u.
        pred_lat=np.linalg.solve(chol,cross.T).T
        X=np.column_stack([X,chol]);Z=np.column_stack([Z,pred_lat])
        pen=np.r_[pen,np.full(n,1/(n*tau))]
        # Conditional residual for novel species; same-species full-fit is diagnostic only.
        var=tau*(K.diagonal()[te]+1e-6-(pred_lat**2).sum(1))
        need(var.min()>=-1e-7,"conditional variance")
        var=np.maximum(var,0.);AUDIT["max_prediction_variance"]=max(AUDIT["max_prediction_variance"],float(var.max()))
    beta=np.zeros(X.shape[1]);beta[0]=np.log((y.mean()+1e-3)/(1-y.mean()+1e-3))
    def fun(b,deriv=False):
        eta=X@b;p=expit(eta)
        val=float(np.mean(np.logaddexp(0,eta)-y*eta)+.5*np.sum(pen*b*b))
        if not deriv:return val
        g=X.T@(p-y)/n+pen*b
        H=X.T@((p*(1-p))[:,None]*X)/n+np.diag(pen)
        return val,g,H
    for it in range(150):
        val,g,H=fun(beta,True)
        if np.max(abs(g))<1e-10:break
        step=np.linalg.solve(H,g);dec=g@step;size=1.
        for _ in range(60):
            q=beta-size*step
            if fun(q)<=val-1e-4*size*dec+1e-14:
                beta=q;break
            size*=.5
        else:raise RuntimeError("Newton line search")
    grad=float(np.max(abs(fun(beta,True)[1])))
    need(grad<1e-7,"gradient convergence")
    AUDIT["fits"]+=1;AUDIT["max_gradient"]=max(AUDIT["max_gradient"],grad)
    eta=Z@beta
    p=expit(eta);m=expit(eta[:,None]+np.sqrt(2*var[:,None])*G)@W
    return p,m,dict(zip(["intercept"]+features,beta[:d]))
def evaluate(a,setting,split,K,tau,models):
    a=choose(a,setting);rows=[];stops=[]
    for fold,g in a.groupby(split):
        tr=a[a[split]!=fold]
        if len(tr)<10 or tr.family.nunique()<3 or min(tr.y.sum(),(1-tr.y).sum())<3:
            stops.append({"setting":setting,"split":split,"fold":fold,"requested":len(g),"train":len(tr)});continue
        need(not(set(tr[split])&set(g[split])),"leak")
        base=g[["species","family","genus","y"]].copy();base["fold"]=fold;base["train_n"]=len(tr)
        for name,v in [("U",.5),("N",(tr.y.sum()+.5)/(len(tr)+1))]:
            z=base.copy();z["model"]=name;z["integration"]="plugin";z["p"]=v;rows.append(z)
        for model in models:
            p,m,_=fit(tr,g,setting,model,K,tau)
            z=base.copy();z["model"]=model;z["integration"]="plugin";z["p"]=p;rows.append(z)
            if model.startswith("P"):
                z=z.copy();z["integration"]="conditional";z["p"]=m;rows.append(z)
    if not rows:return pd.DataFrame(),stops
    q=pd.concat(rows,ignore_index=True);q["setting"]=setting;q["split"]=split;q["tau"]=tau
    p=np.clip(q.p,1e-15,1-1e-15);q["loss"]=-(q.y*np.log(p)+(1-q.y)*np.log1p(-p))
    return q,stops
def stats(g):
    by=g.groupby("family").loss.mean()
    mixed=[]
    for _,z in g.groupby("family"):
        a=z[z.y==1].p.to_numpy();b=z[z.y==0].p.to_numpy()
        if len(a) and len(b):
            d=a[:,None]-b; mixed.append(float(np.mean((d>1e-12)+.5*(abs(d)<=1e-12))))
    return dict(n=len(g),families=len(by),open=int(g.y.sum()),clutter=int((1-g.y).sum()),species_CE=float(g.loss.mean()),family_CE=float(by.mean()),brier=float(np.mean((g.y-g.p)**2)),
                balanced_accuracy=float(np.mean([np.mean((g[g.y==y].p>=.5)==bool(y)) for y in (0,1)])) if g.y.nunique()==2 else np.nan,
                mixed_family_auc=float(np.mean(mixed)) if mixed else np.nan,mixed_families=len(mixed))
def summarize(q):
    key=["tree","setting","split","tau","integration","model"]
    rows=[]
    for keys,g in q.groupby(key):
        row=dict(zip(key,keys));row.update(stats(g));rows.append(row)
    return pd.DataFrame(rows)
def replay(a,obj):
    out=[];err=0
    for setting in SETTINGS:
        q,_=evaluate(a,setting,"family",None,1.,["B","L","S","LS"])
        ref=next(x for x in obj["fullResults"] if x["setting"]==setting and x["split"]=="family")
        for mod,g in q.groupby("model"):
            st=stats(g);r=ref["summary"]["metrics"][mod]
            err=max(err,abs(st["species_CE"]-r["ce"]),abs(st["family_CE"]-r["family_ce"]))
            for row in g.itertuples():
                p=next(x[mod] for x in ref["ledger"] if x["species"]==row.species)
                err=max(err,abs(row.p-p))
            out.append({"setting":setting,"model":mod,**st})
    need(err<1e-6,"GV8 original scores/ledger replay "+str(err));AUDIT["max_replay_error"]=err
    pd.DataFrame(out).to_csv(OUT/"original_replay.csv",index=False)
def compare(q):
    rows=[]
    for keys,g in q.query("integration=='plugin'").groupby(["tree","setting","split","tau"]):
        p=g.pivot(index=["species","family"],columns="model",values="loss");need(p.notna().all().all(),"matched predictions")
        for new,old in [("LS","B"),("S","B"),("PLS","PB"),("PS","PB"),("PLS","P"),("PS","P"),("PLS","N"),("PS","N")]:
            if not {new,old}<=set(p.columns):continue
            d=p[old]-p[new];by=d.groupby(level="family").mean()
            rows.append(dict(zip(["tree","setting","split","tau"],keys))|dict(new=new,old=old,n=len(p),families=len(by),species_gain=float(d.mean()),family_gain=float(by.mean()),family_wins=int((by>1e-12).sum())))
    return pd.DataFrame(rows)
def main():
    a,obj=gv8();replay(a,obj)
    a,ks,support=trees(a);K=ks.mean(0)
    out=[];stops=[];coef=[]
    for setting in SETTINGS:
        z=choose(a,setting)
        if setting=="coarse" and (len(z)<20 or z.family.nunique()<6 or min(z.y.sum(),(1-z.y).sum())<4):
            stops.append({"setting":setting,"reason":"coarse support stop"});continue
        for split in ["family","genus"]:
            for tau in [.25,1.,4.] if split=="family" else [1.]:
                q,ss=evaluate(a,setting,split,K,tau,MODELS)
                q["tree"]="mean";out.append(q);stops+=ss
        for model in ["PB","PLS","PS"]:
            _,_,v=fit(z,z,setting,model,K,1.)
            coef.extend([{"tree":"mean","setting":setting,"model":model,"term":k,"estimate":x} for k,x in v.items()])
        if setting in ["primary","coarse"]:
            for i,C in zip(INDICES,ks):
                q,ss=evaluate(a,setting,"family",C,1.,["P","PB","PLS","PS"])
                q["tree"]=str(i);out.append(q);stops+=ss
                for model in ["PB","PLS","PS"]:
                    _,_,v=fit(z,z,setting,model,C,1.)
                    coef.extend([{"tree":str(i),"setting":setting,"model":model,"term":k,"estimate":x} for k,x in v.items()])
    d=pd.concat(out,ignore_index=True);s=summarize(d);cmp=compare(d);cf=pd.DataFrame(coef)
    d.to_csv(OUT/"held_predictions.csv.gz",index=False,compression="gzip");s.to_csv(OUT/"summary.csv",index=False)
    cmp.to_csv(OUT/"comparisons.csv",index=False);cf.to_csv(OUT/"coefficients.csv",index=False)
    pd.DataFrame(stops).to_csv(OUT/"support_stops.csv",index=False)
    report={"status":"COMPLETE_EXPLORATORY","support":support,**AUDIT}
    (OUT/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print("CT_PHYLO_AUDIT",json.dumps(report),flush=True)
    print("MEAN FAMILY PRIMARY");print(s.query("tree=='mean' and split=='family' and tau==1 and integration=='plugin'").to_string(index=False))
    print("MEAN COMPARISONS");print(cmp.query("tree=='mean' and new in ['PLS','PS'] and old=='PB'").to_string(index=False))
    print("CONDITIONAL SENSITIVITY");print(s.query("tree=='mean' and split=='family' and tau==1 and integration=='conditional' and model in ['P','PB','PLS','PS']").to_string(index=False))
    z=cmp.query("tree!='mean' and old=='PB' and new in ['PLS','PS']")
    print("TREE COMPARISONS");print(z.groupby(["setting","new"]).agg(trees=("tree","size"),species_gain_min=("species_gain","min"),species_gain_max=("species_gain","max"),family_gain_min=("family_gain","min"),family_gain_max=("family_gain","max"),positive_species=("species_gain",lambda x:int((x>0).sum())),positive_family=("family_gain",lambda x:int((x>0).sum()))).to_string())
    print("FULL MAP COEFFICIENTS");print(cf.query("tree=='mean' and term in ['L','S','Lmax']").to_string(index=False))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
