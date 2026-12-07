"""GV8-P: same source labels, dated phylogenetic logistic prediction.
No field allocation fit and no new ecological data.
"""
from pathlib import Path
import hashlib,io,json,re,zipfile
import numpy as np
import pandas as pd
from Bio import Phylo
from scipy.linalg import cholesky,cho_factor,cho_solve,solve_triangular
from scipy.special import expit
from scipy.optimize import minimize
from numpy.polynomial.hermite import hermgauss
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent;OUT=HERE/"results";OUT.mkdir(exist_ok=True)
SOURCE=Path("gv8-source/prospective/ct_skeletal_source_transfer/GV8_RESULT.json")
TREEHASH="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
ZIPHASH="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
BLOB="585e17c6c507892754012fa1eb3ca315dd7e8d40"
INDICES=list(range(25,1000,50))
NODES,W=hermgauss(32);NODES=NODES*np.sqrt(2);W=W/np.sqrt(np.pi)
AUDIT={"fits":0,"max_gradient":0.,"max_replay_error":0.}
def need(x,m):
    if not x:raise RuntimeError(m)
def sha(p):return hashlib.sha256(p).hexdigest()
def blob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def read_source():
    raw=SOURCE.read_bytes();need(blob(raw)==BLOB,"GV8 exact blob")
    j=json.loads(raw);a=pd.DataFrame(j["roster"])
    need(len(a)==82 and a.species.is_unique,"source roster")
    a=a[a.eligible].copy().reset_index(drop=True)
    need((len(a),a.y.sum(),a.family.nunique(),a.coarse.sum())==(62,14,12,33),"eligible source census")
    a["size"]=np.log(a.R);a["size_max"]=np.log(a.Rmax)
    for k,i in [("mass",0),("AR",1),("PF",2)]:a[k]=[x[i] if isinstance(x,list) else np.nan for x in a.coarse_features]
    need(np.isfinite(a[["size","size_max","L","S","Lmax"]]).all().all(),"shape fields")
    return a,j
def source_tree(names):
    raw=Path("dated.zip").read_bytes();need(sha(raw)==ZIPHASH,"release ZIP SHA")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members=[p for p in z.namelist() if Path(p).name=="Complete_phylogeny.nex"];need(len(members)==1,"tree member")
        t=z.read(members[0])
    need(sha(t)==TREEHASH,"tree member SHA")
    s=t.decode("utf-8-sig");m=re.search(r"\btranslate\s+(.*?);",s,re.I|re.S);need(m is not None,"translate")
    trans={k:v.strip("'\"").lower() for k,v in (l.strip().split(maxsplit=1) for l in m.group(1).strip().split(","))}
    need(len(trans)==len(set(trans.values())),"duplicate translated name")
    trees=re.findall(r"^\s*(?:tree|utree)\s+[^=]+=([^;]+);",s,re.M|re.I);need(len(trees)==1000,"tree ensemble")
    admit=[n for n in names if n in set(trans.values())]
    missing=[n for n in names if n not in set(admit)]
    matrices=[];ages=[];audit=[]
    for j in INDICES:
        tr=Phylo.read(io.StringIO(trees[j].strip()+";"),"newick")
        depth=tr.depths();wanted=set(admit);selected={}
        for leaf in tr.get_terminals():
            n=trans.get(leaf.name,leaf.name).lower()
            if n in wanted:
                need(n not in selected,"duplicate selected tip");selected[n]=leaf
        need(set(selected)==wanted,"selected tips missing")
        dep=np.array([depth[selected[n]] for n in admit]);H=float(np.median(dep))
        need(np.ptp(dep)<=1e-3,"ultrametric")
        paths=[[tr.root]+tr.get_path(selected[n]) for n in admit];mp=[set(p) for p in paths]
        shared=np.zeros((len(admit),len(admit)))
        for i in range(len(admit)):
            shared[i,i]=H
            for k in range(i):
                d=max(depth[node] for node in mp[i]&mp[k]);shared[i,k]=shared[k,i]=d
        crown=float(shared.min());age=H-shared;np.fill_diagonal(age,0.)
        K=(shared-crown)/(H-crown);np.fill_diagonal(K,1.)
        eig=float(np.linalg.eigvalsh(K).min());need(eig>1e-10 and np.isfinite(K).all(),"positive definite BM")
        need(np.allclose(K,K.T) and np.allclose(np.diag(K),1),"BM symmetry")
        need(all(c.branch_length is None or np.isfinite(c.branch_length) and c.branch_length>=0 for c in tr.find_clades()),"branch lengths")
        matrices.append(K);ages.append(age);audit.append({"tree_index":j,"crown_age_ma":H-crown,"tip_depth_spread":float(np.ptp(dep)),"min_eigenvalue":eig})
    return admit,missing,np.stack(matrices),np.stack(ages),audit
def feature_names(setting,model):
    names=["size_max" if setting=="Rmax" else "size"]
    if setting=="coarse":names+=["mass","AR","PF"]
    if model=="N":return []
    if model in ["L","LS"]:names+=["Lmax" if setting=="Rmax" else "L"]
    if model in ["S","LS"]:names+=["S"]
    return names
def design(tr,te,cols):
    if cols:
        x=tr[cols].to_numpy(float);z=te[cols].to_numpy(float);mu=x.mean(0);sd=x.std(0)
        need(np.isfinite(x).all() and np.isfinite(z).all(),"fixed features")
        sd=np.where(sd>1e-12,sd,1.)
        return np.column_stack([np.ones(len(tr)),(x-mu)/sd]),np.column_stack([np.ones(len(te)),(z-mu)/sd])
    return np.ones((len(tr),1)),np.ones((len(te),1))
def optimize(X,y,pen):
    # Convex penalized Bernoulli objective, damped Newton.
    b=np.zeros(X.shape[1]);b[0]=0.
    def eval(b):
        eta=X@b;p=expit(eta);val=np.logaddexp(0,eta).sum()-y@eta+.5*pen@(b*b)
        g=X.T@(p-y)+pen*b;H=X.T@((p*(1-p))[:,None]*X)+np.diag(pen)
        return float(val),g,H
    for it in range(100):
        val,g,H=eval(b)
        if np.max(abs(g))<1e-9:break
        d=cho_solve(cho_factor(H),g);s=1.
        for k in range(50):
            x=b-s*d
            if eval(x)[0]<=val-1e-4*s*(g@d)+1e-12:b=x;break
            s*=.5
        else:raise RuntimeError("Newton line search")
    v,g,H=eval(b);grad=float(np.max(abs(g)));need(grad<1e-6,"Newton gradient "+str(grad))
    AUDIT["fits"]+=1;AUDIT["max_gradient"]=max(AUDIT["max_gradient"],grad)
    return b,H
def ridge(tr,te,cols):
    X,Z=design(tr,te,cols);b,_=optimize(X,tr.y.to_numpy(float),np.r_[0.,np.full(X.shape[1]-1,.1*len(tr))])
    return expit(Z@b)
def gp(tr,te,K,cols,sigma):
    X,Z=design(tr,te,cols);n=len(tr);dim=X.shape[1];scale=np.r_[10.,np.full(dim-1,1/np.sqrt(.1*n))]
    A=X*scale;B=Z*scale;res=np.zeros((len(te),len(te)))
    if sigma>0:
        i=tr.tip.to_numpy(int);j=te.tip.to_numpy(int)
        L=cholesky(K[np.ix_(i,i)],lower=True)
        c=solve_triangular(L,K[np.ix_(i,j)],lower=True).T
        A=np.column_stack([A,sigma*L]);B=np.column_stack([B,sigma*c])
        res=sigma*sigma*(K[np.ix_(j,j)]-c@c.T)
    b,H=optimize(A,tr.y.to_numpy(float),np.ones(A.shape[1]))
    C=cho_solve(cho_factor(H),np.eye(len(H)))
    mu=B@b;cov=B@C@B.T+res;cov=(cov+cov.T)/2
    need(np.linalg.eigvalsh(cov).min()>-1e-7,"predictive covariance")
    p=expit(mu[:,None]+np.sqrt(np.maximum(np.diag(cov),0))[:,None]*NODES)@W
    return p,mu,cov,b[:dim]*scale,np.sqrt(np.diag(C)[:dim])*scale
def pairprob(mu,cov,i,j):
    # Conditional orientation integrates the joint Bernoulli probabilities, not plug-in odds.
    c=cov[np.ix_([i,j],[i,j])];eig,U=np.linalg.eigh(c);need(eig.min()>-1e-7,"pair covariance")
    z=np.stack(np.meshgrid(NODES,NODES,indexing="ij"),axis=-1).reshape(-1,2)
    a=expit(mu[[i,j]]+z@(U*np.sqrt(np.maximum(eig,0))).T)
    w=np.outer(W,W).ravel();p10=float(w@(a[:,0]*(1-a[:,1])));p01=float(w@((1-a[:,0])*a[:,1]))
    need(p10+p01>1e-12,"discordance mass")
    return p10/(p10+p01)
def choose(a,setting):
    if setting=="coarse":return a[a.coarse]
    if setting=="insect":return a[a.insect=="1"]
    if setting=="edge0":return a[a.edge=="0"]
    return a
def replay(a,j):
    old=next(x for x in j["fullResults"] if x["setting"]=="primary" and x["split"]=="family")["ledger"];old=pd.DataFrame(old).set_index("species")
    errors=[]
    for f,t in a.groupby("family"):
        tr=a[a.family!=f]
        for model in ["B","LS"]:
            p=ridge(tr,t,feature_names("primary",model))
            errors.append(float(np.max(abs(p-old.loc[t.species,model].to_numpy()))))
    err=max(errors);need(err<1e-6,"GV8 replay "+str(err));AUDIT["max_replay_error"]=err
def evaluate(a,K,setting,split,sigma,tree,models,rows,pairs,coefs,stops,full=False):
    a=choose(a,setting)
    for f,te in a.groupby(split,sort=True):
        tr=a[a[split]!=f];n1=int(tr.y.sum());n0=len(tr)-n1
        if len(tr)<10 or tr.family.nunique()<3 or min(n1,n0)<3:
            stops.append(dict(setting=setting,split=split,sigma=sigma,tree=tree,fold=f,train=len(tr),test=len(te),train_open=n1));continue
        te=te.reset_index(drop=True);pbase={"U":np.full(len(te),.5),"prevalence":np.full(len(te),(n1+.5)/(len(tr)+1))}
        preds={}
        for m in models:
            cols=feature_names(setting,m);v,mu,cov,_,_=gp(tr,te,K,cols,sigma);pbase[m]=v;preds[m]=(mu,cov)
        for m,p in pbase.items():
            y=te.y.to_numpy(float);p=np.clip(p,1e-14,1-1e-14)
            for j,row in enumerate(te.itertuples()):rows.append(dict(setting=setting,split=split,sigma=sigma,tree=tree,fold=f,model=m,species=row.species,family=row.family,y=row.y,p=p[j],loss=-y[j]*np.log(p[j])-(1-y[j])*np.log1p(-p[j])))
        if split=="family":
            for i in np.flatnonzero(te.y.to_numpy()==1):
                for j in np.flatnonzero(te.y.to_numpy()==0):
                    for m in ["U","prevalence"]+models:
                        v=.5 if m not in preds else pairprob(*preds[m],i,j)
                        pairs.append(dict(setting=setting,split=split,sigma=sigma,tree=tree,family=f,model=m,open=te.species.iloc[i],clutter=te.species.iloc[j],p=v,loss=-np.log(max(v,1e-14))))
    if full:
        for m in models:
            cols=feature_names(setting,m);_,_,_,b,se=gp(a,a,K,cols,sigma)
            for term,v,s in zip(["intercept"]+cols,b,se):coefs.append(dict(setting=setting,sigma=sigma,tree=tree,model=m,term=term,estimate=v,sd=s))
def summaries(d,p):
    keys=["setting","split","sigma","tree"];out=[];fam=[]
    for key,g in d.groupby(keys):
        for m,v in g.groupby("model"):
            z=v.groupby("family").loss.mean();y=v.y.to_numpy();pred=v.p.to_numpy()
            r=dict(zip(keys,key));r.update(model=m,species=len(v),families=len(z),open=int(y.sum()),CE=v.loss.mean(),family_CE=z.mean(),balanced_accuracy=.5*((pred[y==1]>=.5).mean()+(pred[y==0]<.5).mean()))
            q=p
            for k,x in zip(keys,key):q=q[q[k]==x]
            q=q[q.model==m]
            if len(q):r.update(pair_CE=q.loss.mean(),pair_family_CE=q.groupby("family").loss.mean().mean(),pair_sign=(q.p>.5).mean()+.5*(q.p==.5).mean(),pair_families=q.family.nunique(),pairs=len(q))
            else:r.update(pair_CE=np.nan,pair_family_CE=np.nan,pair_sign=np.nan,pair_families=0,pairs=0)
            out.append(r)
            fam.extend([{**dict(zip(keys,key)), "model":m,"family":f,"CE":x} for f,x in z.items()])
    return pd.DataFrame(out),pd.DataFrame(fam)
def main():
    a,j=read_source();replay(a,j)
    names,missing,KK,ages,ta=source_tree(a.species.tolist())
    a["tip"]=a.species.map({n:i for i,n in enumerate(names)});a=a[a.tip.notna()].copy();a["tip"]=a.tip.astype(int)
    mixed=int(a.groupby("family").y.nunique().eq(2).sum())
    info={"species":len(a),"open":int(a.y.sum()),"clutter":len(a)-int(a.y.sum()),"families":a.family.nunique(),"mixed_families":mixed,"coarse":int(a.coarse.sum()),"missing":missing,"trees":ta,"zip_sha256":ZIPHASH,"tree_sha256":TREEHASH,"GV8_blob":BLOB}
    print("GV8P_SUPPORT",json.dumps(info),flush=True);a.to_csv(OUT/"roster.csv",index=False)
    np.savez_compressed(OUT/"tree_covariances.npz",names=names,K=KK,ages_ma=ages,indices=INDICES)
    if len(a)<50 or a.family.nunique()<10 or a.y.sum()<10 or mixed<3:
        (OUT/"audit.json").write_text(json.dumps({"status":"SUPPORT_STOP",**info,**AUDIT},indent=2)+"\n");return
    rows=[];pairs=[];coefs=[];stops=[];K=KK.mean(0)
    # Fixed comparison of same roster under original deterministic GV8 ridge.
    replay_matched=[]
    for f,t in a.groupby("family"):
        tr=a[a.family!=f]
        for m in ["B","LS"]:
            p=ridge(tr,t,feature_names("primary",m))
            for row,v in zip(t.itertuples(),p):replay_matched.append(dict(species=row.species,family=f,model=m,y=row.y,p=v,loss=-row.y*np.log(v)-(1-row.y)*np.log1p(-v)))
    pd.DataFrame(replay_matched).to_csv(OUT/"matched_original.csv",index=False)
    for setting in ["primary","coarse","insect","edge0","Rmax"]:
        for sigma in [0.,1.,2.,4.]:
            evaluate(a,K,setting,"family",sigma,"mean",["N","B","L","S","LS"],rows,pairs,coefs,stops,True)
    evaluate(a,K,"primary","genus",2.,"mean",["N","B","L","S","LS"],rows,pairs,coefs,stops)
    for i,k in enumerate(KK):
        evaluate(a,k,"primary","family",2.,str(INDICES[i]),["N","B","LS"],rows,pairs,coefs,stops,True)
    d=pd.DataFrame(rows);p=pd.DataFrame(pairs);s,f=summaries(d,p)
    d.to_csv(OUT/"held_rows.csv",index=False);p.to_csv(OUT/"held_pairs.csv",index=False);s.to_csv(OUT/"summary.csv",index=False);f.to_csv(OUT/"family_scores.csv",index=False);pd.DataFrame(coefs).to_csv(OUT/"coefficients.csv",index=False);pd.DataFrame(stops).to_csv(OUT/"stops.csv",index=False)
    print("GV8P_MEAN_TREE");print(s.query("tree=='mean'").to_string(index=False))
    g=s.query("setting=='primary' and split=='family' and tree!='mean'").pivot(index="tree",columns="model",values=["CE","family_CE","pair_family_CE"])
    print("GV8P_TREE_GAINS");print(pd.DataFrame({"B_LS_species":g[("CE","B")]-g[("CE","LS")],"N_LS_species":g[("CE","N")]-g[("CE","LS")],"B_LS_family":g[("family_CE","B")]-g[("family_CE","LS")],"N_LS_family":g[("family_CE","N")]-g[("family_CE","LS")],"B_LS_pair":g[("pair_family_CE","B")]-g[("pair_family_CE","LS")]}).to_string())
    print("GV8P_FAMILY_PRIMARY");print(f.query("setting=='primary' and split=='family' and sigma==2 and tree=='mean'").pivot(index="family",columns="model",values="CE").to_string())
    print("GV8P_COEFFICIENTS");print(pd.DataFrame(coefs).query("setting=='primary' and tree=='mean' and model=='LS'").to_string(index=False))
    print("GV8P_MATCHED_ORIGINAL");print(pd.DataFrame(replay_matched).groupby("model").loss.mean().to_string())
    report={"status":"COMPLETE_EXPLORATORY",**info,**AUDIT,"held_rows":len(d),"pair_rows":len(p),"stopped_folds":len(stops)}
    (OUT/"audit.json").write_text(json.dumps(report,indent=2)+"\n");print("GV8P_AUDIT",json.dumps({k:v for k,v in report.items() if k!="trees"}),flush=True)
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
